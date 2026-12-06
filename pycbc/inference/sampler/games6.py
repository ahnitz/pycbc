"""
Importance sampling from a precomputed map of the parameter space,
combined by strata with an adaptive generative proposal.

Draws come from two kinds of proposal:

  pool  precomputed prior points, from the leaves of the map that survive
        a likelihood cut. Efficient but finite.
  gen   a Gaussian mixture fitted to the accumulated samples, each centre
        with its own covariance from its nearest neighbours. Takes over
        from the pool once enough has been accumulated to fit it.

The pool's proposal puts mass on atoms and the mixture has a density, so
they are not combined into one proposal. Each, and each refit of the
mixture, is its own stratum with its own self-normalised estimate, and
the strata are combined as

    I = sum_s beta_s I_s,    sum_s beta_s = 1

with beta proportional to each stratum's ESS, which makes the combined
ESS the sum of theirs. Every sample keeps the weight against the
proposal it was drawn from.

The map is built by ``pycbc_inference_build_map``.
"""

import logging

import h5py
import numpy
import numpy.random
import tqdm
from scipy.spatial import cKDTree
from scipy.special import logsumexp

from pycbc.inference import models
from pycbc.inference.io.games import MAP_FORMAT, map_prior, read_map_points
from pycbc.io import FieldArray

from .dummy import DummySampler

logger = logging.getLogger(__name__)


class OutOfSamplesError(Exception):
    """A leaf of the map has no more points to give."""


def call_likelihood(params):
    """Loglikelihood of the model at `params`, as a pool worker sees it."""
    models._global_instance.update(**params)
    return models._global_instance.loglikelihood


def _ess(logw):
    """Kish effective sample size of log weights."""
    if logw is None or len(logw) == 0:
        return 0.0
    w = numpy.exp(logw - logsumexp(logw))
    return float(1.0 / (w**2).sum())


def _pareto_k(logw):
    """
    Tail index of the largest importance weights, by Hill's estimator.

    Says whether the weights have the finite variance a quoted error needs:

        k < 0.5   finite variance, the error is trustworthy
        0.5 - 0.7 marginal
        k > 0.7   the error understates
        k > 1     infinite mean, the estimate itself is unreliable

    Returns nan with fewer than 50 finite weights.
    """
    w = numpy.sort(numpy.asarray(logw, float))
    w = w[numpy.isfinite(w)]
    n = len(w)
    if n < 50:
        return float("nan")
    m = int(min(n // 5, 3.0 * numpy.sqrt(n)))
    if m < 10:
        return float("nan")
    tail = w[-m:]
    return float(numpy.mean(tail - w[-m - 1]))


def _within_var(logw):
    """Relative variance of the mean weight from one proposal, 1/ESS - 1/N."""
    n, ess = len(logw), _ess(logw)
    return max(1.0 / ess - 1.0 / n, 0.0) if ess > 0 and n else 0.0


def _local_kernels(cz, idx, f, ridge, chunk=512):
    """
    Each centre's kernel from its neighbours `idx`, as (chol, inv).

    The neighbours' covariance scaled by f^2, plus a ridge of the same scale;
    whitened coordinates are dimensionless, so one floor regularises every
    direction equally. A kernel that is still not positive definite gets ten
    times the ridge.
    """
    n, dim = cz.shape
    eye = numpy.eye(dim)
    chol = numpy.empty((n, dim, dim))
    inv = numpy.empty((n, dim, dim))
    for a in range(0, n, chunk):
        b = min(a + chunk, n)
        x = cz[idx[a:b]]
        x = x - x.mean(axis=1, keepdims=True)
        c = numpy.matmul(x.transpose(0, 2, 1), x) / (idx.shape[1] - 1)
        c = c * f**2 + ridge * f**2 * eye
        try:
            L = numpy.linalg.cholesky(c)
        except numpy.linalg.LinAlgError:
            L = numpy.empty_like(c)
            for i, ci in enumerate(c):
                try:
                    L[i] = numpy.linalg.cholesky(ci)
                except numpy.linalg.LinAlgError:
                    L[i] = numpy.linalg.cholesky(ci + 10 * ridge * f**2 * eye)
        chol[a:b] = L
        inv[a:b] = numpy.linalg.inv(numpy.matmul(L, L.transpose(0, 2, 1)))
    return chol, inv


class LocalCovarianceProposal:
    """
    Gaussian mixture with a separate covariance per centre.

    Each centre's kernel covariance is estimated from its `k` nearest
    neighbours, so the kernel follows the local orientation and thickness
    of the posterior rather than a single global shape. With `bounds`, each
    component is truncated to that box and renormalised.

    Centres, kernels and draws all live in globally whitened coordinates,
    where every parameter is O(1); `logpdf` returns the density in the
    original coordinates.
    """

    def __init__(
        self,
        centres,
        rng,
        k=40,
        scale=1.0,
        weights=None,
        ridge=1e-3,
        bounds=None,
        nz=150,
    ):
        self.rng = rng
        self.centres = numpy.atleast_2d(centres)
        self.n, self.dim = self.centres.shape
        if weights is None:
            weights = numpy.full(self.n, 1.0 / self.n)
        self.weights = numpy.asarray(weights, float)
        self.weights /= self.weights.sum()
        self.logw = numpy.log(numpy.maximum(self.weights, 1e-300))

        g = numpy.cov(self.centres.T)
        ev, V = numpy.linalg.eigh(g)
        ev = numpy.maximum(ev, 1e-12 * max(ev.max(), 1e-300))
        self._W = V / numpy.sqrt(ev)  # x -> z
        self._Winv = (V * numpy.sqrt(ev)).T  # z -> x
        self._logdetW = -0.5 * numpy.log(ev).sum()

        self._cz = self.centres @ self._W
        kk = min(max(k, self.dim + 2), self.n)
        _, idx = cKDTree(self._cz).query(self._cz, k=kk)
        f = kk ** (-1.0 / (self.dim + 4)) * scale
        self.chol, self.inv = _local_kernels(self._cz, idx, f, ridge)
        self.lognorm = -0.5 * (
            self.dim * numpy.log(2 * numpy.pi)
            + 2.0 * numpy.log(numpy.diagonal(self.chol, axis1=1, axis2=2)).sum(axis=1)
        )

        # Truncating each component, rather than the mixture as a whole,
        # puts the mass a kernel would lose outside a wall back inside, so
        # the density is not depressed next to it.
        self._lo = self._hi = None
        self.logz = numpy.zeros(self.n)
        if bounds is not None:
            self._lo, self._hi = bounds
            # each component's mass inside the box by Monte Carlo, with
            # independent draws per component so the errors average out
            # over the mixture
            frac = numpy.empty(self.n)
            step = 256
            for a in range(0, self.n, step):
                b = min(a + step, self.n)
                e = self.rng.normal(size=(b - a, nz, self.dim))
                pts = (
                    self._cz[a:b, None, :]
                    + numpy.matmul(e, self.chol[a:b].transpose(0, 2, 1))
                ) @ self._Winv
                frac[a:b] = self._inside(pts).mean(axis=1)
            # The density divides by frac, so its Monte Carlo error biases
            # 1/frac high by (1 - frac) / (nz frac) to first order; adding
            # (1 - frac) / nz removes that term. The floor keeps a component
            # with no draws inside finite.
            frac = numpy.maximum(frac, 1.0 / nz) + (1.0 - frac) / nz
            self.logz = numpy.log(frac)
            logger.debug(
                "kernel truncation: %i of %i components touch a boundary",
                int((frac < 1.0).sum()),
                self.n,
            )

    def _inside(self, x):
        return numpy.all((x >= self._lo) & (x <= self._hi), axis=-1)

    def sample(self, size):
        out = numpy.empty((size, self.dim))
        got = 0
        while got < size:
            idx = self.rng.choice(self.n, size=size, p=self.weights)
            z0 = self.rng.normal(size=(size, self.dim))
            x = (
                self._cz[idx] + numpy.einsum("nij,nj->ni", self.chol[idx], z0)
            ) @ self._Winv
            if self._lo is not None:
                x = x[self._inside(x)]
            take = min(len(x), size - got)
            out[got : got + take] = x[:take]
            got += take
        return out

    def logpdf(self, x, budget=4e6):
        z = x @ self._W
        const = self.lognorm + self.logw - self.logz
        out = numpy.full(len(z), -numpy.inf)
        # components in chunks, so a chunk's (component, point, dim) array
        # stays near `budget` elements
        step = max(1, int(budget // max(len(z) * self.dim, 1)))
        for a in range(0, self.n, step):
            b = min(a + step, self.n)
            d = z[None, :, :] - self._cz[a:b, None, :]
            m = numpy.einsum("cmj,cmj->cm", numpy.matmul(d, self.inv[a:b]), d)
            v = -0.5 * m + const[a:b, None]
            top = v.max(axis=0)
            ok = numpy.isfinite(top)
            part = numpy.full(len(z), -numpy.inf)
            part[ok] = top[ok] + numpy.log(numpy.exp(v[:, ok] - top[ok]).sum(axis=0))
            out = numpy.logaddexp(out, part)
        # change of variables from whitened z back to physical x
        out = out + self._logdetW
        if self._lo is not None:
            out = numpy.where(self._inside(x), out, -numpy.inf)
        return out


class FactorizedProposal:
    """
    A KDE over some parameters, the prior over the rest.

    For directions the likelihood does not constrain, the posterior is the
    prior, and drawing them from it exactly beats approximating a flat
    bounded density with Gaussian kernels.

    `logpdf` is the density of what `sample` draws: the KDE over the
    modelled parameters times the prior over the deferred ones. The prior
    factor cancels in the posterior but not in the evidence. Valid only
    while the deferred parameters are prior-independent of the modelled
    ones.
    """

    def __init__(self, inner, model_idx, defer_idx, prior_draw, dim, defer_logpdf=None):
        self.inner = inner
        self.model_idx = numpy.asarray(model_idx, dtype=int)
        self.defer_idx = numpy.asarray(defer_idx, dtype=int)
        self.prior_draw = prior_draw
        self.defer_logpdf = defer_logpdf
        self.dim = int(dim)
        self.n = inner.n

    def sample(self, size):
        out = numpy.empty((size, self.dim))
        out[:, self.model_idx] = self.inner.sample(size)
        out[:, self.defer_idx] = self.prior_draw(size)
        return out

    def logpdf(self, x):
        lp = self.inner.logpdf(x[:, self.model_idx])
        if self.defer_logpdf is not None:
            lp = lp + self.defer_logpdf(x[:, self.defer_idx])
        return lp


def _prior_pieces(prior, names):
    """
    The pieces of a joint prior that involve only `names`, if together they
    cover all of `names`; None when some piece couples them to other
    parameters, so the prior has no separable marginal over them.
    """
    want = set(names)
    pieces = [d for d in getattr(prior, "distributions", ()) if set(d.params) <= want]
    covered = set().union(*[set(d.params) for d in pieces]) if pieces else set()
    return pieces if covered == want else None


def _pieces_logpdf(pieces, cols):
    """Sum of the log densities of `pieces` at the arrays in `cols`."""
    return sum(
        numpy.asarray(d(**{q: cols[q] for q in d.params}), float) for d in pieces
    )


class GameSampler6(DummySampler):
    """
    Stratified importance sampler over a precomputed parameter map.

    The defaults are the configuration validated on binary neutron star
    P-P tests at O4 sensitivity.

    Parameters
    ----------
    model : Model
        An instance of a model from ``pycbc.inference.models``.
    mapfile : str
        Map file, as written by pycbc_inference_build_map.
    dag_cull : int
        Reach the cut by descending the map's levels and pruning (1), or by
        evaluating every leaf directly (0). See `_cut`.
    loglr_region : float
        Keep the leaves within this loglr of the best one.
    target_likelihood_calls : int
        Likelihood calls per round.
    rounds : int
        Number of rounds.
    gen_min_ess : float
        Accumulated ESS below which the generative proposal is not fitted.
    gen_max_centres : int
        Most mixture centres to take from the accumulated samples.
    gen_bandwidth : float
        Scale on each kernel's covariance. Truncated kernels want more
        inflation than untruncated ones, since renormalising a cut kernel
        concentrates it.
    gen_local_k : int
        Neighbours used to estimate each centre's kernel covariance.
    gen_defer : float
        A parameter whose loading on every informative direction of the
        posterior covariance (in prior units) is below this is eligible to
        be drawn from its prior instead of modelled. Whether an eligible
        parameter is deferred is decided on measured efficiency; see
        `_defer_decide`. 0 disables deferral.
    gen_switch_ess : float
        Accumulated ESS at which the generative proposal takes over from the
        pool without waiting for the pool to exhaust. 0 waits.
    gen_switch_patience : int
        Consecutive rounds the kernel must run below the pool before the
        budget goes back to the pool.
    gen_anneal : int
        Fit the proposal to the tempered target L^tau pi, raising tau to 1
        as the fit converges, rather than to the posterior directly. Only
        engages when the pool hands over fewer than `gen_switch_ess`
        effective points.
    gen_anneal_ess : float
        Fraction of a round's draws that must be effective against the
        current tempered target before tau is raised.
    gen_anneal_step : float
        Fraction of the last round's tempered ESS a step in tau must retain.
    gen_anneal_patience : int
        Rounds at one temperature after which tau is raised regardless of
        efficiency. Must be more than 1, or the efficiency gate never
        decides anything.

    """

    name = "games6"

    # Dynamic range, in nats, that the leaves' representative likelihoods
    # are tempered to for the round-1 draw and the seed proposal, so neither
    # collapses onto the single best leaf.
    SEED_RANGE = 4.0
    # A mapped parameter is tried for deferral only once the kernel has run
    # DEFER_RATIO below the pool for DEFER_PATIENCE rounds without improving,
    # and is kept only if efficiency improves by DEFER_MARGIN.
    DEFER_RATIO = 2.0
    DEFER_PATIENCE = 2
    DEFER_MARGIN = 1.1
    # After the kernel hands the budget back, the next switch waits until the
    # accumulated ESS has grown by this factor.
    SWITCH_BACKOFF = 2.0
    # Where the pool cannot reach the switch ESS at any temperature, the
    # anneal starts at the largest tau whose ESS is within this fraction of
    # the best, rather than at the best, so a flat noisy scan does not put
    # it at tau = 0.
    ANNEAL_INIT_TOL = 0.10

    def __init__(
        self,
        model,
        *args,
        nprocesses=1,
        use_mpi=False,
        mapfile=None,
        dag_cull=1,
        loglr_region=15,
        target_likelihood_calls=2000,
        rounds=30,
        gen_min_ess=100,
        gen_max_centres=20000,
        gen_bandwidth=1.45,
        gen_local_k=160,
        gen_defer=0.2,
        gen_switch_ess=1500,
        gen_switch_patience=2,
        gen_anneal=1,
        gen_anneal_ess=0.20,
        gen_anneal_step=0.2,
        gen_anneal_patience=10,
        **kwargs,
    ):
        super().__init__(model, *args, nprocesses=nprocesses, use_mpi=use_mpi)
        kwargs.pop("name", None)
        if kwargs:
            raise ValueError(f"games6: unknown option(s) {', '.join(sorted(kwargs))}")
        self.mapfile = mapfile
        self.dag_cull = int(dag_cull)
        self.loglr_region = float(loglr_region)
        self.target_likelihood_calls = int(target_likelihood_calls)
        self.rounds = int(rounds)
        self.gen_min_ess = float(gen_min_ess)
        self.gen_max_centres = int(gen_max_centres)
        self.gen_bandwidth = float(gen_bandwidth)
        self.gen_local_k = int(gen_local_k)
        self.gen_defer = float(gen_defer)
        self.gen_switch_ess = float(gen_switch_ess)
        self.gen_switch_patience = int(gen_switch_patience)
        self.gen_anneal = int(gen_anneal)
        self.gen_anneal_ess = float(gen_anneal_ess)
        self.gen_anneal_step = float(gen_anneal_step)
        self.gen_anneal_patience = int(gen_anneal_patience)

        self.names = list(self.model.variable_params)
        self.extra_params = []
        self.extra_reference = {}
        self._prior_mom = None
        # seeded from the global RNG that pycbc_inference --seed sets, so
        # generative draws are reproducible alongside the pool shuffles
        self._rng = numpy.random.default_rng(numpy.random.randint(0, 2**31 - 1))
        self.ncalls = 0
        self._reset_run_state()

    def _reset_run_state(self):
        """Everything a run accumulates or decides as it goes."""
        self.stratum_calls = {}
        self._logz_terms = {}
        self.draw = {}
        # annealing
        self._tau = 1.0
        self._tau_rounds = 0
        self._tau_log = []
        # deferral
        self._deferred = set()
        self._defer_trial = None
        self._defer_eff_before = None
        self._defer_frozen = False
        # per-round efficiencies, and the early switch they drive
        self._pool_eff = None
        self._gen_eff = []
        self._switched = False
        self._switch_at = self.gen_switch_ess
        self._switch_bad = 0

    # ---------------- setup -------------------------------------------------

    def _setup(self):
        with h5py.File(self.mapfile, "r") as mapfile:
            if int(mapfile.attrs.get("map_format", 0)) != MAP_FORMAT:
                raise ValueError(
                    f"games6: {self.mapfile} is not a format {MAP_FORMAT} map; "
                    "build it with pycbc_inference_build_map"
                )
            self.dtype = numpy.dtype(
                [(p, numpy.float32) for p in mapfile.attrs["parameters"].split(",")]
            )
        self.samp_dtype = numpy.dtype([(p, numpy.float64) for p in self.names])
        self._setup_extra_params()
        self._setup_map_prior()
        self._box = self._prior_box()

    def _setup_extra_params(self):
        """
        Parameters the model samples but the map does not carry.

        The pool draws these from their own pieces of the model prior, which
        must not involve any mapped parameter; the density they were drawn
        from enters the pool weight, so the weight is exact whatever the
        rest of the prior does. The generative proposal models them like any
        other.
        """
        self.extra_params = [p for p in self.names if p not in self.dtype.names]
        self._extra_pieces = []
        if not self.extra_params:
            return
        pieces = _prior_pieces(self.model.prior_distribution, self.extra_params)
        if pieces is None:
            raise ValueError(
                f"games6: the prior couples {', '.join(self.extra_params)}, which "
                "the map does not carry, to parameters it does; give them "
                "independent priors, or put them in the map"
            )
        self._extra_pieces = pieces
        # the cut evaluates every node at the same value of these, their
        # prior median, so it compares nodes rather than random draws
        draws = self._draw_extra(20000)
        self.extra_reference = {
            p: float(numpy.median(draws[p])) for p in self.extra_params
        }
        logger.info(
            "map does not carry %s; drawing them from the prior "
            "(cut evaluated at their prior median)",
            ", ".join(self.extra_params),
        )

    def _setup_map_prior(self):
        """
        The prior the map's points were drawn from, and how many.

        Rebuilt from the configuration the map was built with, constraints
        included, so each pool point's weight can carry
        pi_model / (pi_map g_extra) exactly. The model's prior may then be
        anything whose posterior lies within the map.
        """
        with h5py.File(self.mapfile, "r") as f:
            self.map_prior = map_prior(f.attrs["config"])
            self.map_size = int(f.attrs["sample_size"])
        if set(self.map_prior.variable_args) != set(self.dtype.names):
            raise ValueError(
                f"games6: the map's build prior is over "
                f"{sorted(self.map_prior.variable_args)}, its points over "
                f"{sorted(self.dtype.names)}"
            )
        logger.info("map holds %i prior draws", self.map_size)

    def _prior_box(self):
        """Per-parameter prior bounds, infinite where there are none."""
        dists = getattr(self.model.prior_distribution, "distributions", None)
        if dists is None:
            return None
        lo = numpy.full(len(self.names), -numpy.inf)
        hi = numpy.full(len(self.names), numpy.inf)
        for d in dists:
            for k, v in (getattr(d, "bounds", None) or {}).items():
                if k in self.names:
                    i = self.names.index(k)
                    lo[i], hi[i] = float(v[0]), float(v[1])
        return lo, hi

    # ---------------- prior -------------------------------------------------

    def _log_prior(self, x):
        """Model log prior at each row of `x`; -inf outside it."""
        if not len(x):
            return numpy.zeros(0)
        lp = self.model.prior_distribution(
            **{p: x[:, i] for i, p in enumerate(self.names)}
        )
        return numpy.broadcast_to(numpy.asarray(lp, float), (len(x),)).copy()

    def _draw_extra(self, size):
        """Prior draws of the parameters the map does not carry."""
        out = {}
        for d in self._extra_pieces:
            draw = d.rvs(size=size)
            for q in d.params:
                out[q] = draw[q]
        return out

    def _as_samples(self, pts):
        """
        Map-parameter records -> a FieldArray over all sampled parameters,
        with the ones the map does not carry drawn from their prior.
        """
        out = FieldArray(len(pts), dtype=self.samp_dtype)
        for p in self.dtype.names:
            out[p] = pts[p]
        if self.extra_params:
            d = self._draw_extra(len(pts))
            for p in self.extra_params:
                out[p] = d[p]
        return out

    def _pool_log_ratio(self, psamp):
        """
        log of pi_model / (pi_map g_extra) at pool points: the model prior
        against what the points were drawn from. -inf outside the model's
        prior.
        """
        x = numpy.column_stack([psamp[p] for p in self.names])
        cols = {p: numpy.asarray(psamp[p], float) for p in self.dtype.names}
        lr = self._log_prior(x) - numpy.asarray(self.map_prior(**cols), float)
        if self.extra_params:
            ex = {p: numpy.asarray(psamp[p], float) for p in self.extra_params}
            lr = lr - _pieces_logpdf(self._extra_pieces, ex)
        return lr

    def _map_likelihood(self, args):
        return numpy.array(
            list(tqdm.tqdm(self.pool.imap(call_likelihood, args), total=len(args)))
        )

    def _likelihoods(self, psamp, stratum):
        args = [{p: psamp[p][i] for p in self.names} for i in range(len(psamp))]
        self.ncalls += len(args)
        self.stratum_calls[stratum] = self.stratum_calls.get(stratum, 0) + len(args)
        return self._map_likelihood(args)

    # ---------------- the cut -----------------------------------------------

    def _cut(self):
        """
        The leaves of the map that can hold posterior mass.

        Each level of the map is a template bank, coarsest first, and each
        node lists every parent within reach of it. A level is evaluated and
        pruned, and only nodes with at least one surviving parent are
        evaluated next. With `dag_cull` off the descent starts at the
        finest level, so every leaf is evaluated.

        A node survives if it is within `loglr_region` plus an allowance of
        the best node at its own level. The allowance, rho^2 sqrt(1 - M^2)/2
        with M the level's descent radius, is the most the loglr can rise
        from a representative to a point within match M of it. The leaves
        kept at the end are those within `loglr_region` of the best.

        Loads the kept leaves' points into `dmap` and their representative
        loglikelihoods into `leaf_loglr`, and returns how many points each
        holds.
        """
        with h5py.File(self.mapfile, "r") as dag:
            nlev = len([k for k in dag if k.startswith("level_")])
            first = 0 if self.dag_cull else nlev - 1
            thr, params, links = {}, {}, {}
            for d in range(first, nlev):
                g = dag[f"level_{d}"]
                # the radius the builder linked parents within, which bounds
                # how far a node's descendants can lie
                thr[d] = float(g.attrs.get("descent_radius", g.attrs["threshold"]))
                params[d] = {p: g[f"param_{p}"][:] for p in self.dtype.names}
                if d > first:
                    links[d] = (g["parents"][:], g["parent_offset"][:])
        lognl = float(self.model.lognl)
        alive, total, rho2 = None, 0, None
        for d in range(first, nlev):
            n = len(next(iter(params[d].values())))
            if alive is None:
                idx = numpy.arange(n)
            else:
                # a node is reached if any of its parents survived
                par, off = links[d]
                hits = numpy.concatenate(([0], numpy.cumsum(alive[par])))
                idx = numpy.where(hits[off[1:]] > hits[off[:-1]])[0]
            if not len(idx):
                raise RuntimeError(f"dag cut: level {d} reached no nodes")
            args = [
                dict(
                    self.extra_reference,
                    **{p: float(params[d][p][j]) for p in self.dtype.names},
                )
                for j in idx
            ]
            vals = self._map_likelihood(args)
            total += len(idx)
            here = numpy.nanmax(vals)
            # rho^2 needs the loglr, and call_likelihood gives the
            # loglikelihood
            rho2 = max(rho2 or 0.0, 2.0 * (here - lognl))
            allow = rho2 * numpy.sqrt(max(0.0, 1.0 - thr[d] ** 2)) / 2.0
            keep = idx[vals >= here - allow - self.loglr_region]
            logger.info(
                "dag cut: level %i evaluated %i kept %i "
                "(best loglr %.2f, allowance %.1f + region %.1f)",
                d,
                len(idx),
                len(keep),
                here - lognl,
                allow,
                self.loglr_region,
            )
            alive = numpy.zeros(n, dtype=bool)
            alive[keep] = True
        self.meta["setup_ncalls"] = total
        leaves = numpy.full(n, -numpy.inf)
        leaves[idx] = vals
        finite = leaves[numpy.isfinite(leaves)]
        if not len(finite):
            raise RuntimeError(
                "no leaf had a finite likelihood; the map does not cover "
                "this signal, or the model is misconfigured"
            )
        # NaN and -inf both compare False, so they are excluded here
        passed = numpy.where(leaves > finite.max() - self.loglr_region)[0]
        self.dmap = read_map_points(self.mapfile, passed)
        self.leaf_loglr = leaves[passed]
        lengths = numpy.array([len(pts) for pts in self.dmap])
        logger.info(
            "cut: %i likelihoods, kept %i of %i leaves (%i points)",
            total,
            len(passed),
            n,
            int(lengths.sum()),
        )
        return lengths

    def _leaf_temper(self, ll):
        """Divisor that holds the leaves' loglr spread near SEED_RANGE nats."""
        return max(1.0, float(ll.max() - ll.min()) / self.SEED_RANGE)

    def _round1_weights(self, lengths):
        """
        Draw probability for round 1 over the active leaves.

        Leaf size alone is prior volume, so round 1 would spread draws by
        volume and start concentrating them only from round 2. Weighting by
        exp(loglr_rep) * volume reuses the representative likelihoods the cut
        already paid for. This changes the variance of the importance
        weights, not their expectation, since logw carries the draw count.

        The exponent is tempered because exp(loglr_rep) is the likelihood at
        the representative, while a leaf's weight is the likelihood
        integrated over it, and an untempered exponent piles every draw into
        a handful of leaves and drains them at once.
        """
        ll = self.leaf_loglr
        temper = self._leaf_temper(ll)
        w = lengths.astype(float) * numpy.exp((ll - ll.max()) / temper)
        return w / w.sum()

    # ---------------- strata ------------------------------------------------

    def draw_samples_from_bin(self, i, size):
        if i not in self.draw:
            self.draw[i] = numpy.arange(0, len(self.dmap[i]))
        if size > len(self.draw[i]):
            raise OutOfSamplesError
        numpy.random.shuffle(self.draw[i])
        selected = self.draw[i][:size]
        self.draw[i] = self.draw[i][size:]
        return self.dmap[i][selected]

    def pool_round(self, bin_weight, lengths, budget):
        """
        One round of the discrete-pool draw.

        Each leaf is expected to supply budget * bin_weight draws; the counts
        are allocated by systematic sampling, so a leaf gets that number
        rounded up or down, and every leaf with any weight can be drawn. A
        draw from leaf c stands for n_c / (expected count) of its prior
        draws, which keeps every leaf's share unbiased, however small.
        Raises OutOfSamplesError once a leaf cannot supply its draws.

        Returns (psamp, loglr, unnormalised logw, bin_id). `lengths` is how
        many points each leaf holds, which is also its prior mass.
        """
        expect = bin_weight * budget
        edges = numpy.floor(numpy.cumsum(expect) + numpy.random.uniform())
        drawcount = numpy.diff(numpy.concatenate(([0.0], edges))).astype(int)
        remaining = numpy.array(
            [len(self.draw[i]) if i in self.draw else n for i, n in enumerate(lengths)]
        )
        if (drawcount > remaining).any() or not drawcount.sum():
            raise OutOfSamplesError
        psamp = FieldArray(int(drawcount.sum()), dtype=self.samp_dtype)
        bin_id = numpy.repeat(numpy.arange(len(drawcount)), drawcount)
        j = 0
        for i in numpy.nonzero(drawcount)[0]:
            c = drawcount[i]
            psamp[j : j + c] = self._as_samples(self.draw_samples_from_bin(i, c))
            j += c

        # the prior ratio first: draws outside the model's prior carry no
        # weight, and are dropped before paying for the likelihood
        ratio = self._pool_log_ratio(psamp)
        keep = numpy.isfinite(ratio)
        if not keep.any():
            raise OutOfSamplesError
        psamp, bin_id, ratio = psamp[keep], bin_id[keep], ratio[keep]
        loglr = self._likelihoods(psamp, "pool")
        logw = loglr + numpy.log(lengths[bin_id] / expect[bin_id]) + ratio
        # For the evidence, sum(w) over the whole map's prior draws is
        # M_total * Z, so the normalisation is the map's total size rather
        # than anything about this round.
        self._logz_terms.setdefault("pool", []).append((logsumexp(logw), self.map_size))
        return psamp, loglr, logw, bin_id

    def gen_round(self, proposal, budget):
        """
        One round from the generative proposal. Out-of-prior draws are
        dropped before any likelihood call.
        """
        xall = proposal.sample(budget)
        lpall = self._log_prior(xall)
        keep = numpy.isfinite(lpall)
        if not keep.any():
            return None
        x, lpri = xall[keep], lpall[keep]
        logq = proposal.logpdf(x)
        psamp = FieldArray(len(x), dtype=self.samp_dtype)
        for k, p in enumerate(self.names):
            psamp[p] = x[:, k]
        loglr = self._likelihoods(psamp, "gen")
        # the prior cancels in a self-normalised posterior estimate but not
        # in the evidence, so it is carried explicitly
        logw = loglr + lpri - logq
        # Z = E_q[L pi / q], so the denominator is what was drawn, not what
        # survived the prior cut: rejected draws carry zero weight
        good = numpy.isfinite(logw)
        if good.any():
            self._logz_terms.setdefault("gen", []).append(
                (logsumexp(logw[good]), int(budget))
            )
        return psamp, loglr, logw

    @staticmethod
    def _accumulate(st, samp, loglr, logw):
        if st["samp"] is None:
            return {"samp": samp, "loglr": loglr, "logw": logw}
        return {
            "samp": numpy.concatenate([samp, st["samp"]]),
            "loglr": numpy.concatenate([loglr, st["loglr"]]),
            "logw": numpy.concatenate([logw, st["logw"]]),
        }

    # ---------------- driver ------------------------------------------------

    def run(self):
        self._reset_run_state()
        self._setup()
        lengths = self._cut()
        weight = self._round1_weights(lengths)
        strata = {"pool": {"samp": None, "loglr": None, "logw": None}}
        proposal = self._seed_proposal()
        pool_dead = False

        for rnd in range(1, self.rounds + 1):
            # the pool keeps the budget until it exhausts or the early
            # switch hands it to the kernel; see _switch_check
            use_gen = pool_dead or self._switched
            if not use_gen:
                try:
                    self._pool_step(strata, weight, lengths)
                except OutOfSamplesError:
                    logger.info(
                        "pool exhausted at round %i; handing its budget to "
                        "the generative proposal",
                        rnd,
                    )
                    pool_dead = True
                    if proposal is None:
                        proposal = self._fit_proposal(strata)
                    if proposal is None:
                        logger.info("no generative proposal available; stop")
                        break
            if use_gen and proposal is not None:
                self._gen_step(rnd, strata, proposal)

            # The anneal starts at the first fit after the handover: judged
            # against a pool still filling, the start would read it as
            # starved when it is not.
            if self.gen_anneal and use_gen and not self._tau_log:
                self._init_tau(strata["pool"])
            # refit every round; each sample keeps the weight against the
            # proposal it was drawn from
            new = self._fit_proposal(strata)
            if new is not None:
                proposal = new

            ess_p = _ess(strata["pool"]["logw"])
            gkeys = [q for q in strata if q.startswith("gen")]
            gsum = sum(_ess(strata[q]["logw"]) for q in gkeys)
            self._switch_check(ess_p + gsum, proposal, pool_dead)
            logger.info(
                "round %i: ESS pool=%.1f gen[%i rounds]=%.1f total=%.1f ncalls=%i",
                rnd,
                ess_p,
                len(gkeys),
                gsum,
                ess_p + gsum,
                self.ncalls,
            )

        self._finalise(strata)

    def _pool_step(self, strata, weight, lengths):
        """A pool round, folded into the pool stratum and the leaf weights."""
        ps, pl, pw, bid = self.pool_round(
            weight / weight.sum(), lengths, self.target_likelihood_calls
        )
        strata["pool"] = self._accumulate(strata["pool"], ps, pl, pw)
        # this round's own rate, as a generative round's is; the cumulative
        # rate would flatter a pool that is draining
        self._pool_eff = _ess(pw) / max(len(pw), 1)
        # concentrate later rounds on the leaves carrying posterior weight
        numpy.add.at(weight, bid, numpy.exp(pw - logsumexp(pw)))

    def _gen_step(self, rnd, strata, proposal):
        """A generative round, kept as its own stratum."""
        got = self.gen_round(proposal, self.target_likelihood_calls)
        if got is None:
            return
        gs, gl, gw = got
        st = {"samp": gs, "loglr": gl, "logw": gw}
        # one stratum per round, since each round used a different refit
        strata[f"gen:r{rnd}"] = st
        self.stratum_calls[f"gen:r{rnd}"] = len(gw)
        eff = _ess(gw) / max(len(gw), 1)
        self._gen_eff.append(eff)
        # the anneal steps on the efficiency against the tempered target the
        # proposal was fitted to
        if self.gen_anneal and self._tau < 1.0:
            eff_tau = _ess(self._at_tau(st, self._tau)) / max(len(gw), 1)
            self._step_tau(eff_tau, st)
        # the largest normalised weight tells a round dominated by one draw
        # from one that is uniformly poor
        logger.info(
            "round %i generative: ESS %.1f from %i calls (%.2f%%), max weight %.3f",
            rnd,
            _ess(gw),
            len(gw),
            100.0 * eff,
            numpy.exp(gw - logsumexp(gw)).max(),
        )

    def _switch_check(self, ess, proposal, pool_dead):
        """
        Hand the budget to the kernel once the accumulated ESS reaches
        the switch point, and back to the pool if the kernel then runs below
        it for `gen_switch_patience` rounds. A failed switch is retried once
        the ESS has grown by SWITCH_BACKOFF.
        """
        if self.gen_switch_ess <= 0 or pool_dead:
            return
        if not self._switched:
            if ess >= self._switch_at and proposal is not None:
                self._switched = True
                self._switch_bad = 0
                logger.info(
                    "switching to the generative proposal at ESS %.0f (pool "
                    "was running at %.2f%%); the pool is not exhausted",
                    ess,
                    100.0 * (self._pool_eff or 0.0),
                )
            return
        # switched: is it actually beating the pool it displaced?
        if self._pool_eff is None or not self._gen_eff:
            return
        if self._gen_eff[-1] >= self._pool_eff:
            self._switch_bad = 0
            return
        self._switch_bad += 1
        if self._switch_bad >= self.gen_switch_patience:
            self._switched = False
            self._switch_bad = 0
            self._switch_at = ess * self.SWITCH_BACKOFF
            logger.info(
                "the kernel ran below the pool (%.2f%% vs %.2f%%) for %i "
                "rounds; handing back, will retry at ESS %.0f",
                100.0 * self._gen_eff[-1],
                100.0 * self._pool_eff,
                self.gen_switch_patience,
                self._switch_at,
            )

    # ---------------- generative proposal ----------------------------------

    def _seed_proposal(self, max_points=200000):
        """
        Fit a generative proposal to the active leaves, before any
        posterior samples exist.

        A leaf's point count is proportional to its prior volume, so
        weighting each point by its leaf's representative likelihood, which
        the cut already paid for, makes the active leaves an estimate of the
        posterior. It goes through `_fit_proposal` like any other stratum.
        """
        keys = [k for k, pts in enumerate(self.dmap) if len(pts)]
        if not keys:
            return None
        total = sum(len(self.dmap[k]) for k in keys)
        frac = min(1.0, max_points / max(total, 1))
        xs, lw = [], []
        for k in keys:
            pts = self.dmap[k]
            if frac < 1.0:
                take = max(1, int(len(pts) * frac))
                pts = pts[self._rng.choice(len(pts), size=take, replace=False)]
            xs.append(pts)
            lw.append(numpy.full(len(pts), float(self.leaf_loglr[k])))
        samp = numpy.concatenate(xs)
        temper = self._leaf_temper(self.leaf_loglr[keys])
        logw = numpy.concatenate(lw) / temper
        stratum = {"samp": self._as_samples(samp), "loglr": logw, "logw": logw}
        prop = self._fit_proposal({"seed": stratum})
        if prop is not None:
            logger.info(
                "seeded generative proposal from %i active leaves "
                "(%i points, subsampled to %i, temper %.2f)",
                len(keys),
                total,
                len(samp),
                temper,
            )
        return prop

    def _fit_proposal(self, strata):
        """
        Fit the generative proposal to the samples of every stratum, each
        stratum weighted by its own ESS, at the run's current temperature.
        """
        xs, ws = [], []
        for st in strata.values():
            if st["samp"] is None:
                continue
            lw = self._at_tau(st, self._tau) if self.gen_anneal else st["logw"]
            ess = _ess(lw)
            if ess <= 0:
                continue
            xs.append(numpy.column_stack([st["samp"][p] for p in self.names]))
            ws.append(numpy.exp(lw - logsumexp(lw)) * ess)
        if not xs:
            return None
        x = numpy.vstack(xs)
        w = numpy.concatenate(ws)
        if w.sum() <= 0:
            return None
        w = w / w.sum()
        ess = 1.0 / (w**2).sum()
        if ess < self.gen_min_ess:
            return None
        # Centres are drawn by weight without replacement, since duplicate
        # centres make a kernel's covariance degenerate. That needs as many
        # non-zero weights as centres, and at high SNR most weights
        # underflow to zero.
        nz = int(numpy.count_nonzero(w))
        n = min(self.gen_max_centres, len(x), nz)
        if n < 2:
            logger.warning(
                "only %i accumulated draws carry non-zero weight, too few to "
                "fit a proposal",
                nz,
            )
            return None
        if n < len(x):
            order = self._rng.choice(len(x), size=n, replace=False, p=w)
        else:
            order = numpy.arange(len(x))
        centres = x[order]
        cw = w[order]
        defer = self._defer_dimensions(x, w) if self.gen_defer > 0 else []
        model_idx = [i for i in range(len(self.names)) if i not in defer]
        if defer:
            logger.info(
                "deferring %s to the prior this round; modelling %s",
                ", ".join(self.names[i] for i in defer),
                ", ".join(self.names[i] for i in model_idx),
            )
        box = None
        if self._box is not None:
            box = (self._box[0][model_idx], self._box[1][model_idx])
            if not numpy.all(numpy.isfinite(box[0]) & numpy.isfinite(box[1])):
                box = None
        try:
            prop = LocalCovarianceProposal(
                centres[:, model_idx] if defer else centres,
                self._rng,
                k=self.gen_local_k,
                scale=self.gen_bandwidth,
                weights=cw,
                bounds=box,
            )
        except numpy.linalg.LinAlgError:
            logger.info("generative proposal fit failed (singular kernel)")
            return None
        if defer:
            dnames = [self.names[i] for i in defer]

            def _draw(size):
                d = self.model.prior_distribution.rvs(size=size)
                return numpy.column_stack([d[p] for p in dnames])

            prop = FactorizedProposal(
                prop,
                model_idx,
                defer,
                _draw,
                len(self.names),
                defer_logpdf=self._defer_logpdf(dnames),
            )
        logger.info(
            "fitted proposal: k=%i bw=%.2f centres=%i accumulated ESS=%.1f",
            self.gen_local_k,
            self.gen_bandwidth,
            prop.n,
            ess,
        )
        return prop

    def _defer_logpdf(self, dnames):
        """
        Log prior density of the deferred parameters alone. None, with a
        warning, if a piece of the prior couples deferred and modelled ones;
        the posterior is then unaffected but log Z is off by that density.
        """
        pieces = _prior_pieces(self.model.prior_distribution, dnames)
        if pieces is None:
            logger.warning(
                "deferral: the prior over %s does not factorise from the "
                "rest; the posterior is unaffected but log Z will be high "
                "by that density",
                ", ".join(dnames),
            )
            return None

        def _lp(xd):
            return _pieces_logpdf(pieces, {p: xd[:, i] for i, p in enumerate(dnames)})

        return _lp

    # ---------------- deferral ----------------------------------------------

    def _prior_moments(self):
        """
        The prior's mean and standard deviation for each sampled parameter,
        the units `_defer_dimensions` measures information in. Drawn once,
        and enough that the scatter cannot move a borderline eigenvalue
        across the threshold between runs.
        """
        if self._prior_mom is None:
            d = self.model.prior_distribution.rvs(size=200000)
            self._prior_mom = (
                numpy.array([float(numpy.mean(d[p])) for p in self.names]),
                numpy.array([float(numpy.std(d[p])) for p in self.names]),
            )
        return self._prior_mom

    def _defer_dimensions(self, x, w):
        """
        Which parameters may be drawn from the prior, by direction.

        In prior units the eigenvalues of the posterior covariance say how
        much each direction was constrained. A parameter is eligible only if
        it loads on none of the constrained directions; a marginal test
        would not do, since a parameter on a well measured ridge can still
        have a prior-like marginal. This only measures; `_defer_decide`
        chooses.
        """
        mu, psd = self._prior_moments()
        if not numpy.all(numpy.isfinite(psd) & (psd > 0)):
            return []
        try:
            lam, V = numpy.linalg.eigh(numpy.cov(((x - mu) / psd).T, aweights=w))
        except (numpy.linalg.LinAlgError, ValueError):
            return []
        informative = lam < 0.8
        if not informative.any():
            return []
        load = numpy.abs(V[:, informative]).max(axis=1)
        logger.debug(
            "loading on informative directions: %s (eligible below %.2f)",
            " ".join(f"{p}={load[i]:.2f}" for i, p in enumerate(self.names)),
            self.gen_defer,
        )
        return self._defer_decide(load)

    def _defer_decide(self, load):
        """
        Which eligible parameters to defer, decided on measured efficiency
        rather than on the loading alone.

        Parameters the map does not carry, and that load on nothing, are
        deferred at once; the pool already draws them from the prior.
        Mapped parameters are deferred only once the kernel has run well
        below the pool (`_defer_gate`), one at a time, lowest loading first,
        and each is kept only if it pays. A trial that does not pay is
        reverted and ends deferral for the run.
        """
        names = self.names
        auto = {
            i
            for i, p in enumerate(names)
            if p in self.extra_params and load[i] < self.gen_defer
        } - self._deferred
        if auto and len(names) - len(self._deferred) - len(auto) >= 2:
            logger.info(
                "the map does not carry %i parameter(s) that load on no "
                "informative direction; deferring them to the prior",
                len(auto),
            )
            self._deferred |= auto

        # judge the previous trial first
        if self._defer_trial is not None:
            got = self._gen_eff[-1] if self._gen_eff else 0.0
            base = self._defer_eff_before or 0.0
            paid = got > base * self.DEFER_MARGIN
            logger.info(
                "deferring %s %s (%.2f%% -> %.2f%%)",
                names[self._defer_trial],
                "paid off; keeping it"
                if paid
                else "did not pay; reverting and stopping",
                100 * base,
                100 * got,
            )
            if not paid:
                self._deferred.discard(self._defer_trial)
                self._defer_frozen = True
            self._defer_trial = None
            if not paid:
                return sorted(self._deferred)

        if self._defer_frozen or not self._defer_gate():
            return sorted(self._deferred)
        cand = [
            i
            for i in range(len(names))
            if load[i] < self.gen_defer and i not in self._deferred
        ]
        # keep at least two modelled parameters, or the kernel cannot be fit
        if not cand or len(names) - len(self._deferred) - 1 < 2:
            return sorted(self._deferred)
        pick = min(cand, key=lambda i: load[i])
        self._deferred.add(pick)
        self._defer_trial = pick
        self._defer_eff_before = self._gen_eff[-1] if self._gen_eff else 0.0
        logger.info(
            "kernel is %.2f%% against pool %.2f%%; trying deferral of %s "
            "(loading %.2f)",
            100 * self._defer_eff_before,
            100 * (self._pool_eff or 0.0),
            names[pick],
            load[pick],
        )
        return sorted(self._deferred)

    def _defer_gate(self):
        """
        True when the kernel has run DEFER_RATIO below the pool for
        DEFER_PATIENCE rounds without improving. A kernel with few centres
        is poor at first and recovers on its own, which this excludes.
        """
        if self._pool_eff is None:
            return False
        recent = self._gen_eff[-self.DEFER_PATIENCE :]
        if len(recent) < self.DEFER_PATIENCE:
            return False
        if not all(e < self._pool_eff / self.DEFER_RATIO for e in recent):
            return False
        return recent[-1] <= recent[0]

    # ---------------- annealing ---------------------------------------------

    @staticmethod
    def _at_tau(st, tau):
        """
        A stratum's log weights against the tempered target L^tau pi.

        Every stratum stores its tau=1 weight, loglr + log prior - log q, so
        the tempered one is logw - (1 - tau) loglr whatever proposal drew it.
        The stored weights never change: tempering affects only what the
        proposal is fitted to, never the posterior or the evidence.
        """
        logw, loglr = st["logw"], st["loglr"]
        if tau >= 1.0 or loglr is None:
            return logw
        out = numpy.full(len(logw), -numpy.inf)
        ok = numpy.isfinite(logw) & numpy.isfinite(loglr)
        out[ok] = logw[ok] - (1.0 - tau) * loglr[ok]
        return out

    def _init_tau(self, pool):
        """
        Where the anneal starts: the largest tau at which the pool gives
        `gen_switch_ess` effective points, so the first fit is one the kernel
        can sample. If the pool reaches it at tau=1 nothing changes.

        ESS is not monotone in tau, since the pool over-samples
        high-likelihood leaves and its prior-over-proposal ratio alone can
        be more degenerate than the untempered weights, so the curve is
        scanned rather than bisected.
        """
        if pool["samp"] is None:
            return
        target = self.gen_switch_ess if self.gen_switch_ess > 0 else self.gen_min_ess
        if target <= 0 or _ess(pool["logw"]) >= target:
            return
        taus = numpy.linspace(0.0, 1.0, 101)
        esss = numpy.array([_ess(self._at_tau(pool, t)) for t in taus])
        esss[~numpy.isfinite(esss)] = 0.0
        hit = numpy.where(esss >= target)[0]
        near = numpy.where(esss >= (1.0 - self.ANNEAL_INIT_TOL) * esss.max())[0]
        if len(hit):
            t = float(taus[hit.max()])
        elif esss.max() > 0:
            # nothing reaches the target: on a flat scan the argmax is noise,
            # and a start at tau=0 can only be stepped by patience
            t = float(taus[near.max()])
        else:
            t = 0.0
        self._tau = t
        self._tau_log.append(t)
        logger.info(
            "anneal: starting at tau=%.4f, where the pool gives %.1f effective "
            "points of a %.0f target (tau=1 gives %.1f)",
            t,
            _ess(self._at_tau(pool, t)),
            target,
            _ess(pool["logw"]),
        )

    def _step_tau(self, last_eff, last):
        """
        Raise tau once the current temperature is sampled well.

        Steps when the last round reached `gen_anneal_ess` of its draws as
        effective samples against the tempered target, or after
        `gen_anneal_patience` rounds at one temperature. The step goes to the
        largest tau that keeps `gen_anneal_step` of the last round's tempered
        ESS, scanned over log-spaced sizes. A patience step is capped at
        doubling tau, since a poor round gives the retention rule nothing to
        bind on.
        """
        if self._tau >= 1.0:
            return
        self._tau_rounds += 1
        # near tau=0 the target is nearly the prior, which a sum of local
        # kernels fits poorly whatever its shape, so the gate cannot open
        # there and patience has to step instead
        gate = last_eff >= self.gen_anneal_ess
        if not gate and self._tau_rounds < self.gen_anneal_patience:
            return
        nlast = max(len(last["logw"]), 1)
        now = _ess(self._at_tau(last, self._tau))
        if not numpy.isfinite(now) or now <= 0:
            return
        floor = self.gen_anneal_step * now
        cap = None
        if (not gate or now < 0.02 * nlast) and self._tau > 0:
            cap = min(1.0, self._tau * 2.0)
        # log-spaced step sizes: at high SNR the first affordable step is of
        # order 1e-4 in tau
        span = 1.0 - self._tau
        deltas = numpy.unique(
            numpy.concatenate(
                [numpy.geomspace(max(span * 1e-7, 1e-9), span, 80), [span]]
            )
        )
        best = None
        for dt in deltas:
            t = min(1.0, self._tau + dt)
            if cap is not None and t > cap:
                continue
            e = _ess(self._at_tau(last, t))
            if numpy.isfinite(e) and e >= floor:
                best = (t, e)
        if best is None:
            return
        t, e = best
        logger.info(
            "anneal: %s at %.2f%% of draws, so tau %.4f -> %.4f "
            "(last-round T-ESS %.1f -> %.1f of %i draws, floor %.1f%s)",
            "efficiency gate" if gate else "patience",
            100.0 * last_eff,
            self._tau,
            t,
            now,
            e,
            nlast,
            floor,
            "" if cap is None else f", capped at {cap:.4g}",
        )
        self._tau = float(t)
        self._tau_log.append(float(t))
        self._tau_rounds = 0

    # ---------------- results -----------------------------------------------

    def _finalise(self, strata):
        """
        Combine strata with beta proportional to ESS, which is the
        inverse-variance choice and makes the combined ESS additive, and
        store the weighted draws.
        """
        parts = [(k, v) for k, v in strata.items() if v["samp"] is not None]
        esss = numpy.array([_ess(v["logw"]) for _, v in parts])
        total_ess = float(esss.sum())
        beta = (
            esss / esss.sum() if esss.sum() > 0 else numpy.ones(len(parts)) / len(parts)
        )
        for (k, _), e, b in zip(parts, esss, beta, strict=True):
            c = self.stratum_calls.get(k, 0)
            logger.info(
                "stratum %s: ESS=%.1f calls=%i eff=%.2f%% beta=%.3f",
                k,
                e,
                c,
                100.0 * e / c if c else 0.0,
                b,
            )
            self.meta[f"ess_{k}"] = float(e)
            self.meta[f"ncalls_{k}"] = int(c)
        logger.info(
            "combined ESS=%.1f ncalls=%i (setup %i)",
            total_ess,
            self.ncalls,
            self.meta["setup_ncalls"],
        )
        # the extrinsic marginalization's own ESS: when it is small the
        # likelihood itself is noisy, whatever the proposal
        n = getattr(self.model, "vess_n", 0)
        if n:
            mean = self.model.vess_sum / n
            self.meta["vector_ess_mean"] = float(mean)
            self.meta["vector_ess_min"] = float(self.model.vess_min)
            self.meta["vector_ess_max"] = float(self.model.vess_max)
            self.meta["vector_ess_calls"] = int(n)
            logger.info(
                "extrinsic marginalization ESS: mean %.1f, range %.1f-%.1f "
                "over %i calls",
                mean,
                self.model.vess_min,
                self.model.vess_max,
                n,
            )
        self._finalise_evidence(parts)
        if self._tau_log:
            self.meta["anneal_tau_final"] = float(self._tau)
            self.meta["anneal_tau_steps"] = len(self._tau_log)
        self.meta["ncalls"] = self.ncalls
        self.meta["ess"] = total_ess

        # Stored with a logwt dataset, the convention dynesty set; the io
        # class resamples on read. Each stratum's self-normalised weights are
        # scaled by its beta, so the stored weight is beta_s * w_i / sum_s(w).
        outs, ols, ows = [], [], []
        for (_, v), b in zip(parts, beta, strict=True):
            lw = numpy.asarray(v["logw"], float)
            if not len(lw) or b <= 0:
                continue
            outs.append(v["samp"])
            ols.append(numpy.asarray(v["loglr"], float))
            ows.append(lw - logsumexp(lw) + numpy.log(b))
        if not outs:
            raise RuntimeError(
                f"no posterior samples: combined ESS={total_ess:.3g} across "
                f"{len(parts)} strata. The active region is almost certainly far "
                "too large; reduce loglr_region."
            )
        fsamp = numpy.concatenate(outs)
        self._samples = {p: fsamp[p] for p in self.names}
        self._samples["loglikelihood"] = numpy.concatenate(ols)
        self._samples["logwt"] = numpy.concatenate(ows)

        # The pool cannot reach posterior mass outside the map; the kernel
        # can. Where it finds much there, the map does not hold the
        # posterior and the pool stratum is biased by that share.
        w = numpy.exp(self._samples["logwt"] - logsumexp(self._samples["logwt"]))
        lpm = self.map_prior(**{p: fsamp[p] for p in self.dtype.names})
        outside = float(w[~numpy.isfinite(numpy.asarray(lpm, float))].sum())
        self.meta["posterior_outside_map"] = outside
        if outside > 0.01:
            logger.warning(
                "%.1f%% of the posterior lies outside the map's prior; the map "
                "does not cover this posterior and the result is not reliable",
                100 * outside,
            )

    def _finalise_evidence(self, parts):
        """
        log Z from the unnormalised weights each stratum accumulated.

        Importance sampling gives the evidence for free: Z = E_q[L pi / q],
        the unnormalised mean of the weights. The pool's denominator is the
        map's total prior draw count, since summing its weights over every
        point in the map would give M_total * Z; the generative rounds use
        the number of draws they requested.

        Each stratum ('pool', 'gen') is quoted with its within-proposal
        error and the Pareto index of its weights, and with a proposal-scale
        error from its early rounds against its late ones. They are combined
        by inverse variance, leaving out any whose weights have no finite
        mean. The spread across strata is the more honest uncertainty when
        they disagree. The quoted error is the sampler's alone; the model's
        own per-run offset from its marginalization pools is not included.
        """
        zs, stats = {}, {}
        for name, terms in self._logz_terms.items():
            if not all(t[1] for t in terms):
                logger.warning(
                    "evidence: dropping the %s stratum, its normalisation is "
                    "unavailable",
                    name,
                )
                continue
            per = numpy.array([t[0] - numpy.log(float(t[1])) for t in terms])
            rounds = [v for k, v in parts if k.split(":")[0] == name]
            lw = numpy.concatenate([numpy.asarray(v["logw"], float) for v in rounds])
            zs[name] = logsumexp(per) - numpy.log(len(per))
            stats[name] = (
                numpy.sqrt(_within_var(lw)),
                _pareto_k(lw),
                len(lw),
                _ess(lw),
            )
            sig, pk, n, ess = stats[name]
            logger.info(
                "log Z from the %s stratum: %.3f +- %.3f "
                "(ESS %.0f of %i draws, Pareto k %.2f%s)",
                name,
                zs[name],
                sig,
                ess,
                n,
                pk,
                "" if not pk > 0.7 else "; HEAVY TAIL, sigma is a lower bound",
            )
            self.meta[f"logz_{name}"] = float(zs[name])
            self.meta[f"logz_sigma_{name}"] = float(sig)
            self.meta[f"logz_paretok_{name}"] = float(pk)
            split = self._proposal_split(per, rounds)
            if split is not None:
                self.meta[f"logz_split_{name}"] = split
        if not zs:
            logger.info("evidence not available")
            return

        keys = list(zs)
        use = [
            k
            for k in keys
            if numpy.isfinite(stats[k][0]) and stats[k][0] > 0 and not stats[k][1] > 1.0
        ]
        if not use:
            logger.warning(
                "evidence: no stratum has both a finite error and a finite "
                "mean; log Z is an equal-weight average, indicative only"
            )
            use, wts = keys, [1.0] * len(keys)
        else:
            if len(use) < len(keys):
                logger.warning(
                    "evidence: dropping the %s stratum from log Z, its weights "
                    "have no finite mean (Pareto k > 1)",
                    ", ".join(k for k in keys if k not in use),
                )
            wts = [1.0 / stats[k][0] ** 2 for k in use]
        vals = numpy.array([zs[k] for k in use])
        logz = float(numpy.sum(numpy.array(wts) / numpy.sum(wts) * vals))
        # optimistic, since the strata are not independent (the kernel is
        # fitted to the pool's samples); logz_spread is the cross-check
        comb = float(1.0 / numpy.sqrt(numpy.sum(wts)))
        splits = [
            self.meta[f"logz_split_{k}"] for k in keys if f"logz_split_{k}" in self.meta
        ]
        prop = max(splits) if splits else 0.0
        total = float(numpy.sqrt(comb**2 + prop**2))
        allz = numpy.array(list(zs.values()))
        spread = float(allz.max() - allz.min()) if len(allz) > 1 else float("nan")
        self.meta.update(
            logz=logz,
            logz_sigma=comb,
            logz_sigma_total=total,
            logz_sigma_proposal=float(prop),
            logz_nstrata=len(vals),
            logz_spread=spread,
        )
        logger.info(
            "log Z = %.3f +- %.3f  [within-proposal %.4f, proposal %.4f%s]; "
            "spread across %i strata %.3f",
            logz,
            total,
            comb,
            prop,
            " UNRESOLVED, treat the total as a floor" if prop <= 0 else "",
            len(allz),
            spread,
        )
        if len(allz) > 1 and spread > 3 * comb:
            logger.warning(
                "evidence: the strata disagree by %.3f, well beyond the %.3f "
                "statistical error; trust the spread, not the error bar",
                spread,
                comb,
            )

    @staticmethod
    def _proposal_split(per, rounds):
        """
        Proposal-scale error of one stratum, early rounds against late.

        Every round is an independent estimate of Z under a different refit.
        Adjacent refits share most of their samples, so round-to-round
        scatter understates the spread; the first half of the rounds against
        the second shares much less. Each half is unbiased, so a difference
        beyond the two within-half errors is proposal variability. Rough,
        with one degree of freedom. None with fewer than four rounds.
        """
        if len(per) < 4 or len(rounds) != len(per):
            return None
        w = 1.0 / numpy.array(
            [max(_within_var(numpy.asarray(v["logw"], float)), 1e-12) for v in rounds]
        )
        half = len(per) // 2
        za = (w[:half] * per[:half]).sum() / w[:half].sum()
        zb = (w[half:] * per[half:]).sum() / w[half:].sum()
        va, vb = 1.0 / w[:half].sum(), 1.0 / w[half:].sum()
        return float(numpy.sqrt(max((za - zb) ** 2 - (va + vb), 0.0)))

    @property
    def io(self):
        from pycbc.inference.io.games import GamesFile

        return GamesFile

    def finalize(self):
        """
        Write the draws, then the evidence the io class needs to weight
        them. `log_evidence` is where every reader looks for it.
        """
        super().finalize()
        # the model's stats for the stored draws, including any parameters
        # it drew inline, from its cache
        self.write_cached_stats()
        if "logz" in self.meta:
            with self.io(self.checkpoint_file, "a") as fp:
                fp.write_logevidence(self.meta["logz"], self.meta["logz_sigma_total"])
