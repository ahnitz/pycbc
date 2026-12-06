"""
IO for the games importance samplers, which produce WEIGHTED draws.

The pycbc convention for a weighted sampler, set by ``dynesty``, is that
the file stores the raw draws together with a ``logwt`` dataset and a
``log_evidence`` attribute, and the RESAMPLING TO EQUAL WEIGHT HAPPENS ON
READ. Every downstream tool goes through ``read_samples``, so plotting and
posterior extraction then work without any of them knowing about weights.

Storing the raw draws is what makes the diagnostics that matter available
after the fact: the effective sample size, the evidence and its error, and
the Pareto tail index of the weights all need the individual weights, and
none of them can be recovered from samples that have already been resampled.
"""

import numpy

from .base_hdf import BaseInferenceFile
from .posterior import read_raw_samples_from_file, write_samples_to_file


class GamesFile(BaseInferenceFile):
    """Weighted draws from the games samplers."""

    name = "games_file"

    def read_raw_samples(self, fields, raw_samples=False, seed=0):
        """
        Draws resampled to equal weight, or the raw weighted draws.

        Parameters
        ----------
        fields : list of str
            Names of the datasets in the file's ``samples`` group to read.
        raw_samples : bool, optional
            Return the weighted draws as stored, without resampling.
        seed : int, optional
            Seed for the resampling, so a plot is reproducible.

        Returns
        -------
        dict : parameter name -> samples.

        """
        samples = read_raw_samples_from_file(self, fields)
        if raw_samples:
            return samples
        logwt = read_raw_samples_from_file(self, ["logwt"])["logwt"]
        # Systematic resampling, as DynestyFile does: one stratified pass
        # rather than independent draws, which removes the extra multinomial
        # variance that plain numpy.random.choice would add on top of the
        # weights' own.
        numpy.random.seed(seed)
        w = numpy.exp(logwt - logwt.max())
        n = len(w)
        pos = (numpy.random.random() + numpy.arange(n)) / n
        cdf = numpy.cumsum(w)
        cdf /= cdf[-1]
        idx = numpy.searchsorted(cdf, pos)
        idx = numpy.clip(idx, 0, n - 1)
        return {p: samples[p][idx] for p in samples}

    def write_samples(self, samples, parameters=None):
        return write_samples_to_file(self, samples, parameters=parameters)

    def write_sampler_metadata(self, sampler):
        sampler.model.write_metadata(self)

    def write_resume_point(self):
        pass

    write_run_start_time = write_run_end_time = write_resume_point


# ---------------- the map's points -----------------------------------------
#
# A games6 map does not store its prior draws. It stores, for every draw in
# the order it was made, the leaf the draw was routed to (`leaf_of`), and how
# to make the draws again: the prior (the `config` attribute), the seed, and
# how many rows each block drew. Block k seeds numpy's global generator with
# seed + start_k and draws its rows with prior_from_config(config).rvs,
# start_k being the number of draws before it; the points are those rows cast
# to float32. Each block's checksum is stored and checked on reading, so
# a change in how pycbc or numpy draws is an error, not a different map.

MAP_FORMAT = 2
UNPLACED = numpy.iinfo(numpy.uint32).max


def map_prior(config):
    """The prior a map's points are drawn from, from its stored config."""
    import io

    from pycbc.distributions.utils import prior_from_config
    from pycbc.types.config import InterpolatingConfigParser

    cp = InterpolatingConfigParser()
    cp.read_file(io.StringIO(config if isinstance(config, str) else config.decode()))
    return prior_from_config(cp)


def draw_map_block(prior, seed, start, size):
    """
    The prior draws of the block that starts at draw `start`.

    pycbc's distributions draw from numpy's global generator, so it is
    seeded for the block and then put back as it was: reading a map must not
    change the caller's random stream.
    """
    state = numpy.random.get_state()
    try:
        numpy.random.seed(seed + start)
        return prior.rvs(size=size)
    finally:
        numpy.random.set_state(state)


def map_block_points(draws, names):
    """A block's draws as the float32 points the map holds."""
    return numpy.column_stack([draws[p] for p in names]).astype(numpy.float32)


def map_block_checksum(points):
    import hashlib

    return hashlib.sha1(numpy.ascontiguousarray(points).tobytes()).hexdigest()


def write_map_points(fp, leaf_of, names, seed, block_draws, checksums):
    """
    Write a map's points as leaf indices.

    Parameters
    ----------
    fp : h5py.File
        The map, open for writing.
    leaf_of : array of int
        The leaf of every draw, in draw order; negative for a draw that was
        not placed.
    names : list of str
        The map's parameters, in the order its points hold them.
    seed : int
        The fill's seed.
    block_draws : list of int
        How many rows each block drew.
    checksums : list of str
        Each block's checksum, from `map_block_checksum`.
    """
    leaf_of = numpy.asarray(leaf_of)
    out = numpy.where(leaf_of < 0, UNPLACED, leaf_of).astype(numpy.uint32)
    fp.create_dataset(
        "leaf_of",
        data=out,
        compression="gzip",
        shuffle=True,
        compression_opts=9,
        chunks=(min(len(out), 1 << 20),),
    )
    fp["block_draws"] = numpy.asarray(block_draws, dtype=numpy.int64)
    fp["block_checksum"] = numpy.array(checksums, dtype="S40")
    fp.attrs["map_format"] = MAP_FORMAT
    fp.attrs["parameters"] = ",".join(names)
    fp.attrs["seed"] = int(seed)
    fp.attrs["point_recipe"] = (
        "block k: numpy.random.seed(seed + start_k); "
        "prior_from_config(config).rvs(block_draws[k]); float32"
    )
    fp.attrs["numpy_version"] = numpy.__version__


def read_map_points(path, leaves):
    """
    The points of the given leaves, regenerated.

    Returns a list with, for each leaf in `leaves`, its points as a
    structured float32 array in draw order. Raises ValueError if a block
    does not regenerate to its stored checksum.
    """
    import h5py

    with h5py.File(path, "r") as f:
        if int(f.attrs.get("map_format", 0)) != MAP_FORMAT:
            raise ValueError(f"{path} is not a format {MAP_FORMAT} map")
        names = f.attrs["parameters"].split(",")
        seed = int(f.attrs["seed"])
        nleaf = len(f["leaf_n_points"])
        block_draws = f["block_draws"][:]
        checksums = f["block_checksum"][:]
        prior = map_prior(f.attrs["config"])
        # where each wanted leaf goes in the output; everything else is -1
        slot = numpy.full(nleaf + 1, -1, dtype=numpy.int64)
        slot[numpy.asarray(leaves, dtype=numpy.int64)] = numpy.arange(len(leaves))
        nuse = len(f["leaf_of"])
        keys, rows = [], []
        start = 0
        for k, ndraw in enumerate(block_draws):
            if start >= nuse:
                break
            pts = map_block_points(draw_map_block(prior, seed, start, ndraw), names)
            if map_block_checksum(pts) != checksums[k].decode():
                raise ValueError(
                    f"block {k} of {path} does not regenerate to its checksum; "
                    "the prior draws differ from the ones the map was built with"
                )
            stop = min(start + ndraw, nuse)
            lo = f["leaf_of"][start:stop].astype(numpy.int64)
            pos = slot[numpy.minimum(lo, nleaf)]
            sel = pos >= 0
            keys.append(pos[sel])
            rows.append(pts[: stop - start][sel])
            start += ndraw
    keys = numpy.concatenate(keys)
    rows = numpy.concatenate(rows)
    order = numpy.argsort(keys, kind="stable")
    keys, rows = keys[order], rows[order]
    bounds = numpy.searchsorted(keys, numpy.arange(len(leaves) + 1))
    dtype = [(p, numpy.float32) for p in names]
    out = []
    for i in range(len(leaves)):
        part = rows[bounds[i] : bounds[i + 1]]
        arr = numpy.zeros(len(part), dtype=dtype)
        for j, p in enumerate(names):
            arr[p] = part[:, j]
        out.append(arr)
    return out
