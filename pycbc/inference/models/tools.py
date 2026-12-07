"""Common utility functions for calculation of likelihoods"""

import logging
from distutils.util import strtobool

import numpy
import numpy.random
import tqdm
from scipy import ndimage
from scipy.interpolate import interp1d
from scipy.special import i0e, logsumexp

from pycbc.constants import C_SI
from pycbc.detector import Detector
from pycbc.distributions import JointDistribution
from pycbc.types import TimeSeries

from .marg_fast import make_distance_marg_quadrature

logger = logging.getLogger(__name__)

logger = logging.getLogger(__name__)

# Earth radius in seconds
EARTH_RADIUS = 0.031

# Metres per second, for the analytic delay -> sky inversion


def str_to_tuple(sval, ftype):
    """Convenience parsing to convert str to tuple"""
    if sval is None:
        return ()
    return tuple(ftype(x.strip(" ")) for x in sval.split(","))


def str_to_bool(sval):
    """Ensure value is a bool if it can be converted"""
    if isinstance(sval, str):
        return strtobool(sval)
    return sval


# How far either side of the peak the fine grid runs, in widths, and how many
# points it puts inside one width. The bound is deliberately loose: the width
# is exact only while the weight is quadratic in dref/d, and the coarse grid
# underneath it carries anything that falls outside.
DISTANCE_WIDTHS = 8
DISTANCE_PER_WIDTH = 12


def draw_sample(loglr, size=None, rng=None):
    """
    Draw a random index from a 1-d vector with loglr weights

    A generator may be given so drawing does not consume the global random
    state, which would move every sampler's trajectory.
    """
    rng = numpy.random if rng is None else rng
    x = rng.uniform(size=size) if size else rng.uniform()
    loglr = loglr - loglr.max()
    cdf = numpy.exp(loglr).cumsum()
    cdf /= cdf[-1]
    return numpy.searchsorted(cdf, x)


# Adaptive vector marginalization. The proposal is a piecewise-constant
# reweighting of the prior over bins of equal prior mass, so the prior density
# itself is never needed and any bounded 1-d prior works unchanged.

# Bins the counts are kept in. The proposal is drawn on a coarsening of this
# grid, chosen per parameter from what the samples support, so this is only a
# ceiling on resolution and a memory cost.
ADAPT_MAX_BINS = 4096

# The resolution the proposal is drawn at is chosen by cross-validation, which
# has nothing to tune: resolving structure that is not there is not free, since
# it lets sampling noise move the proposal away from the prior for no gain, and
# that is what makes a flat parameter prefer few cells and a peaked one many.

# Each cell keeps at least this share of its prior weight, which bounds the
# importance ratio at 1 / ADAPT_FLOOR. Without it a badly fitted proposal could
# produce an arbitrarily large weight.
ADAPT_FLOOR = 0.1

# Calls' worth of samples the proposal is allowed to accumulate. Calls enter
# weighted by their effective sample size, since a call made from a poor
# proposal carries far less information than one made from a good one, and
# weighting them equally lets the early calls dominate for the whole run. The
# cap bounds how far back the proposal remembers, so it can still follow a
# conditional that moves as the other parameters do.
ADAPT_ESS_CALLS = 10


def _patterns(dets, nhat):
    """
    Antenna patterns and delays for every detector at once.

    The direction-dependent terms in antenna_pattern_from_direction are the
    same for all detectors, and the per-detector part is a fixed combination
    of them, so they are formed once here instead of three times. The delays
    are one matrix product for the same reason. Arithmetic order is kept as
    the per-detector version has it, so the results are identical.
    """
    x, y, sin_dec = nhat[0], nhat[1], nhat[2]
    xx, yy = x * x, y * y
    cos_dec_sq = numpy.maximum(xx + yy, 1e-300)
    cos_2gha = (xx - yy) / cos_dec_sq
    sin_2gha = -2.0 * x * y / cos_dec_sq
    sd_sq = sin_dec * sin_dec

    fplus, fcross, delay = {}, {}, {}
    for ifo, det in dets.items():
        resp = numpy.asarray(det.response)
        mean = 0.5 * (resp[0, 0] + resp[1, 1])
        diff = 0.5 * (resp[0, 0] - resp[1, 1])
        rxy, rxz = resp[0, 1], resp[0, 2]
        ryz, rzz = resp[1, 2], resp[2, 2]
        # the two bracketed terms differ only in the sign of this pair, so
        # they are formed once and combined in place. The order of the
        # arithmetic is the order the per-detector version has it in, which
        # is what keeps the values identical rather than merely close.
        dc = diff * cos_2gha
        rs = rxy * sin_2gha
        acc = mean - dc
        acc += rs
        sub = mean + dc
        sub -= rs
        sub *= sd_sq
        sub += rzz * cos_dec_sq
        sub -= 2.0 * sin_dec * (ryz * y + rxz * x)
        acc -= sub
        fplus[ifo] = acc
        fcross[ifo] = 2.0 * (
            sin_dec * (diff * sin_2gha + rxy * cos_2gha) - (ryz * x - rxz * y)
        )
        delay[ifo] = -numpy.asarray(det.location).dot(nhat) / C_SI
    return fplus, fcross, delay


class DistMarg:
    """Help class to add bookkeeping for likelihood marginalization"""

    def setup_marginalization(
        self,
        variable_params,
        marginalize_phase=False,
        marginalize_distance=False,
        marginalize_distance_param="distance",
        marginalize_distance_samples=int(1e4),
        marginalize_distance_interpolator=False,
        marginalize_distance_quadrature=None,
        marginalize_distance_snr_range=None,
        marginalize_distance_density=None,
        marginalize_vector_params=None,
        marginalize_vector_samples=1e3,
        marginalize_vector_adaptive=None,
        marginalize_sky_initial_samples=1e6,
        monitor_vector_ess=False,
        marginalize_sky_analytic=False,
        marginalize_reconstruct=None,
        marginalize_extrinsic_rqmc=False,
        extrinsic_rqmc_samples=64,
        extrinsic_rqmc_tc_nodes=10,
        extrinsic_rqmc_defensive=0.06,
        extrinsic_rqmc_seed=None,
        **kwargs,
    ):
        """
        Setup the model for use with distance marginalization

        This function sets up precalculations for distance / phase
        marginalization. For distance margininalization it modifies the
        model to internally remove distance as a parameter.

        Parameters
        ----------
        variable_params: list of strings
            The set of variable parameters
        marginalize_phase: bool, False
            Do analytic marginalization (appopriate only for 22 mode waveforms)
        marginalize_distance: bool, False
            Marginalize over distance
        marginalize_distance_param: str
            Name of the parameter that is used to determine the distance.
            This might be 'distance' or a parameter which can be converted
            to distance by a provided univariate transformation.
        marginalize_distance_interpolator: bool or str
            Use interpolating grid (``True``) or GL (``False`` / ``"composite_gl"``).
        marginalize_distance_quadrature: bool or None
            Force composite Gauss-Legendre distance quadrature path.
        marginalize_distance_snr_range: tuple of floats, (1, 50)
            The SNR range for the interpolating function to be defined in.
            If a sampler goes outside this range, the logl will be returned
            as -numpy.inf.
        marginalize_distance_density: tuple of intes, (1000, 1000)
            The dimensions of the interpolation grid over (sh, hh).
        marginalize_sky_analytic: bool
            Draw (tc, ra, dec) by inverting the inter-detector delays in closed
            form instead of looking them up in the pregenerated map. The
            physical region is the exact ellipse the delays allow, so a drawn
            delay tuple cannot fail to correspond to a sky position, and the
            prior/proposal ratio is analytic rather than approximate. The
            draw is isotropic and reweighted to the ra and dec priors, so a
            sky prior much narrower than the whole sky wastes most draws.
            Falls back to the map, with a warning, if it cannot produce a
            usable draw.
        marginalize_reconstruct: str, None
            Draw the marginalized parameters while the likelihood is being
            marginalized instead of re-evaluating it afterwards. Names the
            level to demarginalize to: 'vector', 'distance' or 'phase', each
            including the ones above it. Default None draws nothing inline.
        marginalize_vector_adaptive: str or list of str, None
            Names of marginalized vector parameters whose samples should be
            drawn from a proposal that follows the likelihood, and redrawn
            each call, instead of from one fixed draw of the prior. The
            estimate is of the same marginal likelihood; the samples are
            importance weighted. Parameters that have a dedicated handler
            (tc, and ra/dec when the sky draw is active) are not eligible.

        Returns
        -------
        variable_params: list of strings
            Set of variable params (missing distance-related parameter).
        kwags: dict
            The keyword arguments to the model initialization, may be modified
            from the original set by this function.

        """
        # marginalized parameters are removed from this, so work on a copy
        # rather than on the caller's list
        variable_params = list(variable_params)

        def pop_prior(param):
            variable_params.remove(param)
            st = kwargs.get("sampling_transforms")
            if st is not None and param in st.sampling_params:
                st.sampling_params.remove(param)
            old_prior = kwargs.get("prior")
            if old_prior is None:
                return None

            dists = [d for d in old_prior.distributions if param not in d.params]
            dprior = next(d for d in old_prior.distributions if param in d.params)
            prior = JointDistribution(variable_params, *dists, **old_prior.kwargs)
            kwargs["prior"] = prior
            return dprior

        self.reconstruct_phase = False
        self.reconstruct_distance = False
        self.reconstruct_vector = False
        self.precalc_antenna_factors = False

        # the effective sample size of the most recent vector
        # marginalization, filled in by marginalize_loglr; nan until then
        self.vector_ess = numpy.nan
        # ... and a running summary over the whole run, because the
        # per-call value was being computed and thrown away. A starved
        # extrinsic marginalization injects variance straight into the
        # importance weights, so this is the quantity that says whether a
        # run's efficiency is capped by the sky integral rather than by the
        # intrinsic proposal. Kept as accumulators, not a list, so a 60k
        # call run costs nothing to instrument.
        self.vess_n = 0
        self.vess_sum = 0.0
        self.vess_min = numpy.inf
        self.vess_max = 0.0
        # each level is conditional on the point the one before it drew, so
        # asking for a level asks for the ones above it too
        levels = ["vector", "distance", "phase"]
        self.reconstruct_inline = (
            levels[: levels.index(marginalize_reconstruct) + 1]
            if marginalize_reconstruct
            else []
        )
        # drawing happens every likelihood call, so it gets its own generator
        # rather than moving the sampler's random state
        self.marginalize_rng = (
            numpy.random.default_rng() if self.reconstruct_inline else None
        )

        # Handle any requested parameter vector / brute force marginalizations
        self.marginalize_vector_params = {}
        self.marginalized_vector_priors = {}
        self.vsamples = int(marginalize_vector_samples)

        # PCG64 rather than the legacy global state: it is faster per
        # draw, and seeding it from that state leaves numpy.random.seed
        # pinning a run as before
        self._choice_rng = numpy.random.default_rng(numpy.random.randint(0, 2**63))

        self.marginalize_sky_initial_samples = int(
            float(marginalize_sky_initial_samples)
        )
        self.marginalize_sky_analytic = str_to_bool(marginalize_sky_analytic)
        self._sky_detectors = None
        self._sky_geom = None
        self._sky_slice = {}

        self.marginalize_extrinsic_rqmc = str_to_bool(marginalize_extrinsic_rqmc)
        seed_rq = None if extrinsic_rqmc_seed is None else int(extrinsic_rqmc_seed)
        self.extrinsic_rqmc_opts = {
            "n_rqmc": int(extrinsic_rqmc_samples),
            "n_tc": int(extrinsic_rqmc_tc_nodes),
            "defensive_frac": float(extrinsic_rqmc_defensive),
            "seed": seed_rq,
        }
        self.marginalized_extrinsic_priors, self._rqmc_marg_params = {}, []
        if self.marginalize_extrinsic_rqmc:
            ext_ps = ["tc", "ra", "dec", "polarization", "inclination", "coa_phase"]
            if not str_to_bool(marginalize_distance):
                ext_ps.append("distance")
            for p in ext_ps:
                if p in variable_params:
                    self._rqmc_marg_params.append(p)
                    self.marginalized_extrinsic_priors[p] = pop_prior(p)

        for param in str_to_tuple(marginalize_vector_params, str):
            logger.info(
                "Marginalizing over %s, %s points from prior", param, self.vsamples
            )
            self.marginalized_vector_priors[param] = pop_prior(param)

        # polarization_samples kwarg has been deprecated
        if "polarization_samples" in kwargs:
            raise ValueError(
                "polarization_samples is no longer supported. "
                "Use `marginalize_vector_params` instead."
            )

        self._setup_adaptive(marginalize_vector_adaptive)
        self.reset_vector_params()

        self.monitor_vector_ess = str_to_bool(monitor_vector_ess)

        self.marginalize_phase = str_to_bool(marginalize_phase)

        self.distance_marginalization = False
        self.distance_interpolator = None

        marginalize_distance = str_to_bool(marginalize_distance)
        self.marginalize_distance = marginalize_distance
        if not marginalize_distance:
            return variable_params, kwargs

        if isinstance(marginalize_distance_snr_range, str):
            marginalize_distance_snr_range = str_to_tuple(
                marginalize_distance_snr_range, float
            )

        if isinstance(marginalize_distance_density, str):
            marginalize_distance_density = str_to_tuple(
                marginalize_distance_density, int
            )

        logger.info("Marginalizing over distance")

        # Take distance out of the variable params since we'll handle it
        # manually now
        dprior = pop_prior(marginalize_distance_param)

        if len(dprior.params) != 1 or not hasattr(dprior, "bounds"):
            raise ValueError(
                "Distance Marginalization requires a univariate and bounded prior"
            )

        # Set up distance prior vector and samples

        # (1) prior is using distance
        if dprior.params[0] == "distance":
            logger.info(
                "Prior is directly on distance, setting up %s grid weights",
                marginalize_distance_samples,
            )
            dmin, dmax = dprior.bounds["distance"]
            dist_locs = numpy.linspace(dmin, dmax, int(marginalize_distance_samples))
            dist_weights = [dprior.pdf(distance=loc) for loc in dist_locs]
            dist_weights = numpy.array(dist_weights)

        # (2) prior is univariate and can be converted to distance
        elif marginalize_distance_param != "distance":
            waveform_transforms = kwargs["waveform_transforms"]
            pname = dprior.params[0]
            logger.info("Settings up transform,  prior is in terms of %s", pname)
            wtrans = [d for d in waveform_transforms if "distance" not in d.outputs]
            if len(wtrans) == 0:
                wtrans = None
            kwargs["waveform_transforms"] = wtrans
            dtrans = next(d for d in waveform_transforms if "distance" in d.outputs)
            v = dprior.rvs(int(1e8))
            d = dtrans.transform({pname: v[pname]})["distance"]
            d.sort()
            cdf = numpy.arange(1, len(d) + 1) / len(d)
            i = interp1d(d, cdf)
            dmin, dmax = d.min(), d.max()
            logger.info("Distance range %s-%s", dmin, dmax)
            x = numpy.linspace(dmin, dmax, int(marginalize_distance_samples) + 1)
            xl, xr = x[:-1], x[1:]
            dist_locs = 0.5 * (xr + xl)
            dist_weights = i(xr) - i(xl)
        else:
            raise ValueError("No prior seems to determine the distance")

        dist_weights /= dist_weights.sum()
        dist_ref = 0.5 * (dmax + dmin)
        self.dist_ref = dist_ref
        self.dist_locs = dist_locs
        self.dist_bounds = (float(dmin), float(dmax))
        self.dist_prior = dprior if dprior.params[0] == "distance" else None
        # the draw reads the prior as a density, so it can weight points the
        # setup grid does not have
        self.dist_density = dist_weights / (dist_locs[1] - dist_locs[0])
        self.dist_coarse = numpy.linspace(dist_locs[0], dist_locs[-1], 100)
        self.distance_marginalization = dist_ref / dist_locs, dist_weights
        self.distance_interpolator = None

        im = marginalize_distance_interpolator
        im_s = im.strip().lower() if isinstance(im, str) else None
        if im_s in ("composite_gl", "gl", "quadrature"):
            use_interpolator, use_quadrature = False, True
        else:
            use_interpolator = bool(str_to_bool(im))
            use_quadrature = (
                not use_interpolator
                if marginalize_distance_quadrature is None
                else bool(str_to_bool(marginalize_distance_quadrature))
            )
        if use_interpolator:
            setup_args = {}
            if marginalize_distance_snr_range:
                setup_args["snr_range"] = marginalize_distance_snr_range
            if marginalize_distance_density:
                setup_args["density"] = marginalize_distance_density
            i = setup_distance_marg_interpolant(
                self.distance_marginalization,
                phase=self.marginalize_phase,
                **setup_args,
            )
            self.distance_interpolator = i
        elif use_quadrature:
            logger.info("Using zero-setup composite Gauss-Legendre distance quadrature")
            kq = {"dist_prior": self.dist_prior, "dist_locs": self.dist_locs}
            kq |= {"dist_density": self.dist_density, "phase": self.marginalize_phase}
            self.distance_interpolator = make_distance_marg_quadrature(
                dref=dist_ref, dmin=float(dmin), dmax=float(dmax), **kq
            )

        kwargs["static_params"]["distance"] = dist_ref

        # Save marginalized parameters' name into one place,
        # coa_phase will be a static param if been marginalized
        if marginalize_distance:
            self.marginalized_params_name = [
                *list(self.marginalize_vector_params.keys()),
                marginalize_distance_param,
            ]

        return variable_params, kwargs

    @property
    def tc_ref_frame(self):
        """The frame in which tc is sampled ('geocentric' or a detector)"""
        static = getattr(self, "static_params", None) or {}
        return static.get("tc_ref_frame", "geocentric")

    def geocentric_tc(self, tc, ra, dec):
        """Convert tc from the frame it is sampled in to geocentric time"""
        refframe = self.tc_ref_frame
        if refframe == "geocentric":
            return tc
        refdet = getattr(self, "_tc_ref_det", None)
        if refdet is None or refdet.name != refframe:
            refdet = self._tc_ref_det = Detector(refframe)
        return tc - refdet.time_delay_from_earth_center(ra, dec, tc)

    @property
    def tc_window_padding(self):
        """
        Maximum time offset between the tc reference frame and any
        detector, used to pad the tc prior when searching SNR time series
        """
        if self.tc_ref_frame == "geocentric":
            return EARTH_RADIUS
        # From one detector to another can be up to an Earth diameter
        return 2.0 * EARTH_RADIUS

    def reset_vector_params(self):
        """Redraw vector params from their priors"""
        for param in self.marginalized_vector_priors:
            vprior = self.marginalized_vector_priors[param]
            values = vprior.rvs(self.vsamples)[param]
            self.marginalize_vector_params[param] = values

    def _setup_adaptive(self, params):
        """
        Set up the proposals for adaptively drawn vector parameters
        """
        self.marginalize_vector_adaptive = {}
        # current_params is a property that models read more than once per
        # call, so the draw is tied to the identity of the parameter dict and
        # reused within it. Redrawing per read would decouple the samples the
        # waveform used from the bins the record attributes them to.
        self._adapt_token = None
        self._adapt_logw = None
        if params is None:
            return

        marged = set(self.marginalized_vector_priors)

        # These are drawn from the data by a dedicated handler, which would
        # overwrite anything done here (see snr_draw).
        handled = set()
        if "tc" in marged:
            handled.add("tc")
            if {"ra", "dec"}.issubset(marged):
                handled |= {"ra", "dec"}

        for param in str_to_tuple(params, str):
            if param not in marged:
                raise ValueError(
                    "Cannot adapt {}, it is not being marginalized over. "
                    "Marginalized parameters are {}".format(
                        param, ", ".join(sorted(marged)) or "none"
                    )
                )
            if param in handled:
                raise ValueError(
                    f"Cannot adapt {param}, it already has a handler that draws "
                    "it from the data"
                )
            prior = self.marginalized_vector_priors[param]
            try:
                prior.cdfinv(**{param: numpy.array([0.5])})
            except Exception as e:
                raise ValueError(
                    f"Cannot adapt {param}, its prior does not provide a usable "
                    f"cdfinv ({e})"
                ) from e

            # Bins are equal-probability intervals of the prior, so bin i is
            # exactly the quantile range [i, i+1) / nbin and the prior density
            # is never needed. Counts are kept on the finest grid and the
            # proposal is drawn on a coarsening of it.
            logger.info("Adapting the %s draw to the likelihood", param)
            self.marginalize_vector_adaptive[param] = {
                "nbin": 2,
                "bin": None,
                "acc": None,
                "wsum": 0.0,
            }

    def _adapting(self):
        """
        Whether the adaptive draw applies to this call
        """
        if not self.marginalize_vector_adaptive:
            return False
        # The precalculated points are drawn once for the whole run and
        # replayed, so there is no per-call proposal to adapt.
        if hasattr(self, "premarg"):
            return False
        # Reconstruction re-runs the likelihood to draw a stored sample; the
        # samples must stay as they were.
        return not (
            self.reconstruct_vector
            or self.reconstruct_distance
            or self.reconstruct_phase
        )

    def _adapt_pmf(self, a):
        """
        The proposal, resolved as finely as the counts justify

        The resolution is chosen by leave-one-out cross validation of the
        histogram, so a parameter whose likelihood is flat stays on a coarse
        grid instead of chasing its own sampling noise, and a peaked one is
        resolved as far as its samples reach. Choosing it by whether the
        structure is statistically significant does not work: the coarse
        splits of a periodic parameter are exactly even, which stops a
        top-down search before it reaches the scale that carries the
        structure.
        """
        if a["acc"] is None or a["wsum"] <= 1:
            a["nbin"] = 2
            return numpy.full(2, 0.5)

        # and fall back to the prior if the accumulator is unusable, rather
        # than dividing by a zero or a nan and failing in the draw
        asum = a["acc"].sum()
        if (
            not numpy.isfinite(asum)
            or asum <= 0
            or not numpy.all(numpy.isfinite(a["acc"]))
        ):
            a["nbin"] = 2
            return numpy.full(2, 0.5)

        # counts in units of effective samples, which is what sets the noise
        counts = a["acc"] / a["acc"].sum() * a["wsum"]
        weight = a["wsum"]

        best, nbin = None, 2
        while nbin <= ADAPT_MAX_BINS:
            mass = counts.reshape(nbin, -1).sum(axis=1)
            mass = mass / mass.sum()
            score = nbin * (2.0 - (weight + 1.0) * (mass**2).sum()) / (weight - 1.0)
            if best is None or score < best[1]:
                best = (nbin, score)
            nbin *= 2

        nbin = best[0]
        pmf = counts.reshape(nbin, -1).sum(axis=1)
        pmf = pmf / pmf.sum()
        a["nbin"] = nbin
        return (1 - ADAPT_FLOOR) * pmf + ADAPT_FLOOR / nbin

    def _adapt_draw(self, params):
        """
        Draw the adaptive parameters from the proposal built by the
        previous call, and set the matching importance weights.

        The proposal reweights the prior by r, constant within each bin and
        averaging to one over the prior, so a sample mean of loglr / r is
        still an estimate of the same marginal likelihood.
        """
        for param, a in self.marginalize_vector_adaptive.items():
            pmf = self._adapt_pmf(a)
            nbin = len(pmf)
            drawn = numpy.random.choice(nbin, size=self.vsamples, p=pmf)
            u = (drawn + numpy.random.uniform(size=self.vsamples)) / nbin

            v = self.marginalized_vector_priors[param].cdfinv(**{param: u})
            if isinstance(v, dict):
                v = v[param]
            self.marginalize_vector_params[param] = v
            params[param] = v

            # record against the finest grid, so the resolution can change
            # between calls without invalidating what came before
            a["bin"] = numpy.minimum(
                (u * ADAPT_MAX_BINS).astype(int), ADAPT_MAX_BINS - 1
            )
            self.marginalize_vector_weights = (
                self.marginalize_vector_weights - numpy.log(pmf[drawn] * nbin)
            )

    def _adapt_apply(self, params):
        """
        Draw once for this set of parameters, then reuse it
        """
        if self._adapt_token is not params:
            self._adapt_draw(params)
            self._adapt_token = params
            self._adapt_logw = self.marginalize_vector_weights
        else:
            for param in self.marginalize_vector_adaptive:
                params[param] = self.marginalize_vector_params[param]
            self.marginalize_vector_weights = self._adapt_logw

    def _adapt_record(self, vloglr):
        """
        Fold this call's result into the proposal for the next one

        A sample counts for as much as it contributed to the marginal
        likelihood, so points that scored well are the ones the next draw
        concentrates on.
        """
        logw = self.marginalize_vector_weights + vloglr
        # A call whose whole vector underflows leaves every logw at -inf, so
        # logsumexp is -inf too and the subtraction is nan. That happens when
        # the distance marginalization returns zero for the entire vector,
        # which marginalize_distance_snr_range does by design. Folding the
        # nan in poisons the accumulator for good and the NEXT draw dies in
        # numpy.random.choice, far from the cause. A call that produced no
        # usable weight should contribute nothing instead.
        total = logsumexp(logw)
        if not numpy.isfinite(total):
            return
        w = numpy.exp(logw - total)
        if not numpy.all(numpy.isfinite(w)):
            return

        for a in self.marginalize_vector_adaptive.values():
            if a["bin"] is None:
                continue
            success = numpy.bincount(a["bin"], weights=w, minlength=ADAPT_MAX_BINS)
            ess = 1.0 / (w**2).sum()
            cap = ADAPT_ESS_CALLS * self.vsamples
            acc, wsum = a["acc"], a["wsum"]
            if acc is None:
                acc, wsum = success * ess, ess
            else:
                if wsum + ess > cap:
                    scale = max(cap - ess, 0.0) / wsum
                    acc, wsum = acc * scale, wsum * scale
                acc, wsum = acc + success * ess, wsum + ess
            a["acc"], a["wsum"] = acc, wsum

    def marginalize_loglr(
        self, sh_total, hh_total, skip_vector=False, return_peak=False
    ):
        """
        Return the marginal likelihood

        Parameters
        ----------
        sh_total: float or ndarray
            The total <s|h> inner product summed over detectors
        hh_total: float or ndarray
            The total <h|h> inner product summed over detectors
        skip_vector: bool, False
            If true, and input is a vector, do not marginalize over that
            vector, instead return the likelihood values as a vector.

        """
        interpolator = self.distance_interpolator
        return_complex = False
        distance = self.distance_marginalization

        if self.reconstruct_vector:
            skip_vector = True

        if self.reconstruct_distance:
            interpolator = None
            distance = False
            skip_vector = True
            return_complex = True

        if self.reconstruct_phase:
            interpolator = None
            distance = False
            skip_vector = True
            return_complex = True

        # The per-sample vector is what the effective sample size, the
        # inline draw and the adaptive proposal are all built from, so ask
        # for it once and hand it to each. The peak and reconstruction paths
        # do not marginalize a vector here, so adaptation records on the
        # ordinary path only; that is every call the sampler makes.
        want_vector = not (return_peak or return_complex or skip_vector)
        out = marginalize_likelihood(
            sh_total,
            hh_total,
            logw=self.marginalize_vector_weights,
            phase=self.marginalize_phase,
            interpolator=interpolator,
            distance=distance,
            skip_vector=skip_vector,
            return_complex=return_complex,
            return_peak=return_peak,
            return_vector=want_vector,
            monitor_ess=self.monitor_vector_ess,
        )
        if not want_vector:
            return out
        out, vector = out
        self._record_vector_ess(vector)
        if self._adapting() and not numpy.isscalar(sh_total):
            # shapes the proposal the NEXT call draws from
            self._adapt_record(vector)
        if self.reconstruct_inline:
            # Unlike upstream, the samples are not split between the
            # likelihood and the draw, so the returned loglr is the same
            # whether or not the draw is made.
            self.draw_inline(sh_total, hh_total, vector)
        return out

    def _record_vector_ess(self, vector):
        """
        Effective sample size of the extrinsic marginalization, kept as
        running accumulators over the run.

        (sum w)^2 / sum w^2 with w the combined weights. Low against the
        number drawn means the marginal rests on a handful of them, which is
        the quantity that says whether a run is capped by the sky integral
        rather than by its intrinsic proposal.
        """
        lw = vector + self.marginalize_vector_weights
        if not numpy.ndim(lw) or not numpy.size(lw):
            return
        lwmax = lw.max()
        if not numpy.isfinite(lwmax):
            self.vector_ess = numpy.nan
            return
        w = numpy.exp(lw - lwmax)
        v = float(w.sum() ** 2.0 / numpy.vdot(w, w))
        self._update_vess_stats(v)

    def _update_vess_stats(self, v):
        self.vector_ess = v
        if numpy.isfinite(v):
            self.vess_n += 1
            self.vess_sum += v
            self.vess_min = min(self.vess_min, v)
            self.vess_max = max(self.vess_max, v)

    def premarg_draw(self):
        """Choose random samples from prechosen set"""
        # Update the current proposed times and the marginalization values
        logw = self.premarg["logw_partial"]
        if self.vsamples == len(logw):
            choice = slice(None, None)
        else:
            choice = self._choice_rng.choice(
                len(logw), size=self.vsamples, replace=False
            )

        for k in self.snr_params:
            self.marginalize_vector_params[k] = self.premarg[k][choice]

        self._current_params.update(self.marginalize_vector_params)
        self.sample_idx = self.premarg["sample_idx"][choice]

        # Update the importance weights for each vector sample. They are
        # not renormalized to sum to one: that would make the integral over
        # the marginalized parameters an average over them instead.
        self.marginalize_vector_weights = self.marginalize_vector_weights + logw[choice]
        return self.marginalize_vector_params

    def snr_draw(self, wfs=None, snrs=None, size=None):
        """
        Improve the monte-carlo vector marginalization using the SNR time
        series of each detector
        """
        try:
            p = self.current_params
            set_scalar = numpy.isscalar(p["tc"])
        except (AttributeError, KeyError, TypeError, ValueError):
            set_scalar = False

        if not set_scalar:
            if hasattr(self, "premarg"):
                return self.premarg_draw()

            if snrs is None:
                snrs = self.get_snr(wfs)
            if "tc" in self.marginalized_vector_priors and not (
                "ra" in self.marginalized_vector_priors
                or "dec" in self.marginalized_vector_priors
            ):
                return self.draw_times(snrs, size=size)
            if (
                "tc" in self.marginalized_vector_priors
                and "ra" in self.marginalized_vector_priors
                and "dec" in self.marginalized_vector_priors
            ):
                return self.draw_sky_times(snrs, size=size)
        else:
            # OK, we couldn't do anything with the requested monte-carlo
            # marginalizations. The stored factors and the indices that
            # select from them describe a draw that no longer applies, and
            # they are invalidated together so that neither can be used
            # without the other.
            self.precalc_antenna_factors = None
            self.sample_idx = None
            return None
        return None

    def draw_times(self, snrs, size=None):
        """
        Draw times consistent with the incoherent network SNR

        Parameters
        ----------
        snrs: dist of TimeSeries

        """
        if not hasattr(self, "tinfo"):
            # determine the rough time offsets for this sky location
            tcprior = self.marginalized_vector_priors["tc"]
            tcmin, tcmax = tcprior.bounds["tc"]
            tcave = (tcmax + tcmin) / 2.0
            ifos = list(snrs.keys())
            if hasattr(self, "keep_ifos"):
                ifos = self.keep_ifos
            d = {ifo: Detector(ifo, reference_time=tcave) for ifo in ifos}
            self.tinfo = tcmin, tcmax, tcave, ifos, d
            self.snr_params = ["tc"]

        tcmin, tcmax, tcave, ifos, d = self.tinfo
        vsamples = size if size is not None else self.vsamples

        # Determine the weights for the valid time range
        ra = self._current_params["ra"]
        dec = self._current_params["dec"]

        # Determine the common valid time range
        iref = ifos[0]
        dref = d[iref]
        # time delay from the frame tc is sampled in to the reference ifo
        dt = dref.arrival_time(tcave, ra, dec, self.tc_ref_frame) - tcave

        starts = []
        ends = []

        delt = snrs[iref].delta_t
        tmin = tcmin + dt - delt
        tmax = tcmax + dt + delt
        if hasattr(self, "tstart"):
            tmin = self.tstart[iref]
            tmax = self.tend[iref]

        # Make sure we draw from times within prior and that have enough
        # SNR calculated to do later interpolation
        starts.append(max(tmin, snrs[iref].start_time + delt))
        ends.append(min(tmax, snrs[iref].end_time - delt * 2))

        idels = {}
        for ifo in ifos[1:]:
            dti = d[ifo].time_delay_from_detector(dref, ra, dec, tcave)
            idel = round(dti / snrs[iref].delta_t) * snrs[iref].delta_t
            idels[ifo] = idel

            starts.append(snrs[ifo].start_time - idel)
            ends.append(snrs[ifo].end_time - idel)
        start = max(starts)
        end = min(ends)
        if end <= start:
            return None

        # get the weights
        snr = snrs[iref].time_slice(start, end, mode="nearest")
        logweight = snr.squared_norm().numpy()
        for ifo in ifos[1:]:
            idel = idels[ifo]
            snrv = snrs[ifo].time_slice(
                snr.start_time + idel, snr.end_time + idel, mode="nearest"
            )
            logweight += snrv.squared_norm().numpy()
        logweight /= 2.0
        logweight -= logsumexp(logweight)  # Normalize to PDF

        # Draw proportional to the incoherent likelihood
        # Draw first which time sample
        tci = draw_sample(logweight, size=vsamples)
        # Second draw a subsample size offset so that all times are covered
        tct = numpy.random.uniform(-snr.delta_t / 2.0, snr.delta_t / 2.0, size=vsamples)
        tc = tct + tci * snr.delta_t + float(snr.start_time) - dt

        # Update the current proposed times and the marginalization values.
        # The times were drawn from the incoherent likelihood rather than
        # from the prior, so each carries the ratio of the two. logweight
        # is a probability per time sample, so the sample spacing turns it
        # into a density that the prior can be divided by. Assumes a
        # uniform prior on tc, as the draws themselves do.
        logw = -logweight[tci] + numpy.log(snr.delta_t / (tcmax - tcmin))
        # times the search had to leave out carry no prior weight
        logw[(tc < tcmin) | (tc > tcmax)] = -numpy.inf
        self.marginalize_vector_params["tc"] = tc
        self.marginalize_vector_params["logw_partial"] = logw

        if self._current_params is not None:
            # Update the importance weights for each vector sample
            self._current_params.update(self.marginalize_vector_params)
            self.marginalize_vector_weights += logw

        return self.marginalize_vector_params

    @staticmethod
    def _draw_in_cells(logw, lo, hi, rng):
        """
        Draw one cell per sample from ``[lo, hi)`` of a shared law.

        Every sample has its own bounds, because the window each one may
        draw in follows from where the previous detector was drawn. The
        cumulative sum is over the whole series and is formed once; a
        sample's own normalisation is then the difference of two of its
        entries.

        Returns the cells and the log probability of drawing each within
        its own window, or ``-inf`` where the window holds no cell. The
        cell returned for such a sample is arbitrary; every caller drops
        it on the ``-inf``.
        """
        lmax = logw.max()
        cum = numpy.concatenate(([0.0], numpy.cumsum(numpy.exp(logw - lmax))))
        # empty windows are rejected below; point them at the whole series
        # so the arithmetic stays finite until then
        empty = hi <= lo
        lo = numpy.where(empty, 0, lo)
        hi = numpy.where(empty, len(logw), hi)
        # cum[lo] is a gather over every sample; take it once
        base_cum = cum[lo]
        norm = cum[hi] - base_cum
        target = base_cum + rng.random(len(lo)) * norm
        # searchsorted walks the tree once per query, so its cost is set by
        # how the queries jump around the array. Sorting them first and
        # putting the answers back costs less than the locality it buys:
        # measured 0.44 ms against 0.81 ms for 15000 queries. The result is
        # the same permutation of the same values.
        order = numpy.argsort(target)
        found = numpy.searchsorted(cum, target[order])
        raw = numpy.empty_like(found)
        raw[order] = found
        idx = numpy.clip(raw - 1, 0, len(logw) - 1)
        mass = (logw[idx] - lmax) - numpy.log(norm)
        return idx, numpy.where(empty, -numpy.inf, mass)

    @staticmethod
    def _weighted_draw(weights, shape, rng):
        """
        Draw indices ``propto weights``, with replacement.

        How many draws each cell wins is exactly a multinomial, so the
        counts can be drawn in one call and expanded, which costs the
        length of the series plus the number of draws and searches for
        nothing. The expansion comes out ordered by cell, and the caller
        pairs each draw with a different sample, so it is shuffled back
        into an independent order.
        """
        size = int(numpy.prod(shape))
        counts = rng.multinomial(size, weights / weights.sum())
        idx = numpy.repeat(numpy.arange(len(weights)), counts)
        rng.shuffle(idx)
        return idx.reshape(shape)

    @staticmethod
    def _ellipse_slice(smat, dt12):
        """
        The dt13 the physical sky allows, once dt12 is fixed.

        The physical region is the ellipse ``dt^T S dt <= 1``. Fixing dt12
        cuts a segment from it whose ends are the roots of a quadratic in
        dt13. Returns the segment's centre and half width, and which
        samples have no segment because their dt12 is already outside.
        """
        quad = smat[1, 1]
        lin = 2.0 * smat[0, 1] * dt12
        disc = lin * lin - 4.0 * quad * (smat[0, 0] * dt12 * dt12 - 1.0)
        root = numpy.sqrt(numpy.maximum(disc, 0.0))
        return -lin / (2.0 * quad), root / (2.0 * quad), disc <= 0.0

    def _draw_second_delay(self, third, smat, epoch, t_off, dt12):
        """
        Draw dt13 on the ellipse slice the first delay allows.

        On that slice the exact isotropic sky prior is the ARCSINE law,
        and substituting ``dt13 = mid + half*sin(theta)`` makes it uniform
        in theta. That cancels the ``1/s`` Jacobian singularity
        at the ends of the slice, where the source lies in the detector
        plane and the two timing cones go tangent. A proposal uniform in
        dt13 instead has log-divergent weight variance and is worse than
        the map this replaces.

        The third detector's own SNR then tilts the draw, exactly as the
        second detector's does: the slice is a window of arrival times, a
        cell is drawn from the series inside it, and dt13 is placed within
        that cell by the arcsine. The window is the cells that OVERLAP the
        slice rather than those centred in it, because the arcsine density
        diverges at the ends and the two edge cells carry a fifth of the
        mass.

        The weight is then ``W P_j / sh_j`` for the drawn cell j, where W
        is the window's own share of the series. That is exact for the
        cell drawn, not an estimate, so nothing here has a sample count to
        choose.
        """
        mid, half, invalid = self._ellipse_slice(smat, dt12)
        # a sample whose slice has no width is already invalid; this only
        # keeps the divisions below finite until it is dropped
        half = numpy.maximum(half, 1e-300)

        snr, logl = third
        base, delta = float(snr.start_time - epoch), float(snr.delta_t)
        ncell = len(logl)
        # the slice, as a window of this detector's arrival times
        lo = numpy.clip(
            numpy.floor((t_off - mid - half - base) / delta), 0, ncell
        ).astype(int)
        hi = numpy.clip(
            numpy.ceil((t_off - mid + half - base) / delta) + 1, 0, ncell
        ).astype(int)
        cell, logq = self._draw_in_cells(logl, lo, hi, self._choice_rng)

        # where the drawn cell sits on the slice, and half a cell, both in
        # units of the half width, which is what the arcsine takes
        centre = (t_off - (base + cell * delta) - mid) / half
        step = delta / (2.0 * half)
        edge_lo = numpy.arcsin(numpy.clip(centre - step, -1.0, 1.0))
        edge_hi = numpy.arcsin(numpy.clip(centre + step, -1.0, 1.0))
        # arcsine is monotone and the step is positive, so hi >= lo always
        span = edge_hi - edge_lo
        mass = span / numpy.pi
        invalid |= ~(mass > 0) | ~numpy.isfinite(logq)
        safe = numpy.maximum(mass, 1e-300)

        theta = edge_lo + self._choice_rng.random(len(dt12)) * span
        dt13 = mid + half * numpy.sin(theta)
        # q = (sh_j / W) p(dt13) / P_j  =>  p/q = W P_j / sh_j
        dens = logq - numpy.log(safe)
        return dt13, dens, invalid

    def analytic_sky_draw(self, snrs, ifos, vsamples):
        """
        Draw (tc, ra, dec) by inverting the inter-detector delays exactly.

        An alternative to the pregenerated delay-to-sky map. Each delay is one
        linear constraint on the unit source direction,

            nhat . d_ij = -c * dt_ij       d_ij = r_i - r_j

        so ``min(ndet - 1, 2)`` delays, plus one azimuth when there is only a
        single delay, determine the sky. The physical region is exactly the
        ellipse ``dt^T S dt <= 1``, so a drawn delay tuple cannot fail to
        correspond to a sky position, and the Jacobian is analytic, so the
        prior/proposal ratio is closed form rather than approximate.

        The isotropic sky prior in delay space is exactly uniform in the first
        delay and arcsine in the second, and drawing them that way makes every
        geometric factor collapse to the constant ``-log(2 t12max)``. The
        residual weight is then only the SNR tilt on the drawn times, and the
        ratio of the ra and dec priors to the isotropic one.

        Returns True on success. On failure the caller falls back to the map,
        which is reported so that a run cannot silently change estimator.
        """
        tcmin, tcmax = self.marginalized_vector_priors["tc"].bounds["tc"]
        tcmin, tcmax = float(tcmin), float(tcmax)
        if self._sky_detectors is None:
            # the only part of this worth keeping between calls: Detector
            # scans the LAL table and builds an astropy EarthLocation, about
            # a millisecond for three of them, against microseconds for
            # everything else here
            self._sky_detectors = {
                i: Detector(i, reference_time=0.5 * (tcmin + tcmax)) for i in self.data
            }
            # tc is sampled at the geocentre or in a detector's frame
            self._sky_refloc = numpy.zeros(3)
            if self.tc_ref_frame != "geocentric":
                self._sky_refloc = numpy.asarray(Detector(self.tc_ref_frame).location)
        dets = self._sky_detectors
        if self._sky_geom is None:
            # Fixed by the detector set and the tc prior, so they are built
            # once rather than on every evaluation. `byorder` holds the parts
            # that also depend on which detector anchors the draw, keyed by
            # that order so a change of order rebuilds rather than reuses.
            self._sky_geom = {
                "loc": {i: numpy.asarray(d.location) for i, d in dets.items()},
                "refloc": self._sky_refloc / C_SI,
                "gmst": next(iter(dets.values())).gmst_estimate(0.5 * (tcmin + tcmax)),
                "byorder": {},
            }
        loc = self._sky_geom["loc"]
        refloc = self._sky_geom["refloc"]
        gmst = self._sky_geom["gmst"]

        # each detector's SNR series, cut to the times the draw may use
        series = {}
        pad = self.tc_window_padding
        for ifo in ifos:
            snr = snrs[ifo]
            lo_t, hi_t = tcmin - pad, tcmax + pad
            if hasattr(self, "tstart"):
                lo_t, hi_t = self.tstart[ifo], self.tend[ifo]
            # the window is fixed by the analysis times, so the indices it
            # picks are too: found once with time_slice, then applied
            # directly. isclose inside time_slice costs more than the slice.
            key = (ifo, len(snr), float(snr.start_time))
            cut = self._sky_slice.get(key)
            if cut is None:
                sl = snr.time_slice(
                    max(lo_t, snr.start_time + snr.delta_t),
                    min(hi_t, snr.end_time - snr.delta_t * 2),
                    mode="nearest",
                )
                cut = (
                    round((float(sl.start_time) - float(snr.start_time)) / snr.delta_t),
                    len(sl),
                )
                self._sky_slice[key] = cut
            i0, nkeep = cut
            snr = TimeSeries(
                snr.data[i0 : i0 + nkeep],
                delta_t=snr.delta_t,
                epoch=snr.start_time + i0 * snr.delta_t,
            )
            series[ifo] = (snr, snr.squared_norm().numpy() / 2.0)

        order = sorted(ifos, key=lambda i: -series[i][1].max())
        ndet = len(order)
        log_tcspan = numpy.log(tcmax - tcmin)

        snr0, logl0 = series[order[0]]
        delta0 = float(snr0.delta_t)
        l0max = logl0.max()
        shifted0 = numpy.exp(logl0 - l0max)
        i0 = self._weighted_draw(shifted0, vsamples, self._choice_rng)
        # times below are offsets from this epoch; differences of absolute
        # GPS times only resolve to 2.4e-7 s, which moves about 0.1% of
        # samples into the neighbouring cell
        epoch = snr0.start_time
        epoch_t = float(epoch)
        t_off = i0 * delta0 + self._choice_rng.uniform(
            -delta0 / 2.0, delta0 / 2.0, vsamples
        )
        dens = (logl0[i0] - l0max) - numpy.log(shifted0.sum()) - numpy.log(delta0)
        invalid = numpy.zeros(vsamples, dtype=bool)

        if ndet == 1:
            # no delay to invert, so the sky comes from the prior and only
            # the arrival time carries anything
            ra = self.marginalized_vector_priors["ra"].rvs(size=vsamples)["ra"]
            dec = self.marginalized_vector_priors["dec"].rvs(size=vsamples)["dec"]
            lon = ra - gmst
            nhat = numpy.array(
                [
                    numpy.cos(dec) * numpy.cos(lon),
                    numpy.cos(dec) * numpy.sin(lon),
                    numpy.sin(dec),
                ]
            )
            logw = -log_tcspan - dens
        else:
            # each delay is one linear constraint on the direction; the
            # pseudo-inverse of the baselines turns a delay pair back into
            # the component of the direction they fix
            geom = self._sky_geom["byorder"].get(tuple(order[:3]))
            if geom is None:
                baselines = [loc[order[0]] - loc[i] for i in order[1:3]]
                mpinv = numpy.linalg.pinv(numpy.vstack(baselines))
                geom = {
                    "baselines": baselines,
                    "mpinv": mpinv,
                    "t12max": dets[order[0]].light_travel_time_to_detector(
                        dets[order[1]]
                    ),
                }
                if ndet == 2:
                    dhat = baselines[0] / numpy.linalg.norm(baselines[0])
                    uvec = numpy.cross(dhat, [0.0, 0.0, 1.0])
                    uvec = uvec / numpy.linalg.norm(uvec)
                    geom.update(dhat=dhat, uvec=uvec, vvec=numpy.cross(dhat, uvec))
                else:
                    normal = numpy.cross(*baselines)
                    geom.update(
                        e3=normal / numpy.linalg.norm(normal),
                        smat=C_SI**2.0 * (mpinv.T @ mpinv),
                        loc0=loc[order[0]] / C_SI - refloc,
                    )
                self._sky_geom["byorder"][tuple(order[:3])] = geom
            baselines = geom["baselines"]
            mpinv = geom["mpinv"]
            t12max = geom["t12max"]

            snr1, logl1 = series[order[1]]
            base1 = float(snr1.start_time - epoch)
            delta1 = float(snr1.delta_t)
            # the second detector's arrival lies within one light crossing
            # of the first, intersected with the series we have: under peak
            # locking the region is narrower than the crossing, so this
            # clip is the usual case rather than an edge one. A cell is in
            # the window if it overlaps it at all, as in the third
            # detector below: a drawn cell is jittered across its width, so
            # excluding one that straddles an end would leave the times in
            # the overlap undrawable rather than merely unlikely.
            lo1 = numpy.clip(
                numpy.floor((t_off - t12max - base1) / delta1), 0, len(logl1)
            ).astype(int)
            hi1 = numpy.clip(
                numpy.ceil((t_off + t12max - base1) / delta1) + 1, 0, len(logl1)
            ).astype(int)
            i1, mass1 = self._draw_in_cells(logl1, lo1, hi1, self._choice_rng)
            t_two = (
                base1
                + i1 * delta1
                + self._choice_rng.uniform(-delta1 / 2.0, delta1 / 2.0, vsamples)
            )
            dens1 = mass1 - numpy.log(delta1)
            dens += dens1
            dt12 = t_off - t_two
            invalid |= ~numpy.isfinite(dens1) | (numpy.abs(dt12) > t12max)

            branch_corr = 0.0
            if ndet == 2:
                # One delay leaves the azimuth about the baseline free.
                # The Jacobian is constant there, so sweeping it uniformly
                # is exactly isotropic and needs no correction.
                dhat, uvec, vvec = geom["dhat"], geom["uvec"], geom["vvec"]
                # dt12 can exceed the crossing on a sample already marked
                # invalid, so the cosine is clipped; the sine is then real
                # without a guard of its own, since c*c rounds to at most
                # one for every double in [-1, 1]
                cos_t = numpy.clip(-dt12 / t12max, -1.0, 1.0)
                sin_t = numpy.sqrt(1.0 - cos_t * cos_t)
                az = self._choice_rng.uniform(0, 2 * numpy.pi, vsamples)
                nhat = cos_t * dhat[:, None] + sin_t * (
                    numpy.cos(az) * uvec[:, None] + numpy.sin(az) * vvec[:, None]
                )
            else:
                e3 = geom["e3"]
                dt13, dens2, bad2 = self._draw_second_delay(
                    series[order[2]], geom["smat"], epoch, t_off, dt12
                )
                dens += dens2
                invalid |= bad2
                # vstack allocates and fills a second time; filling one
                # buffer is 1.4x faster for the same result
                _d = numpy.empty((2, len(dt12)))
                _d[0] = dt12
                _d[1] = dt13
                _d *= -C_SI
                npar = mpinv @ _d
                perp = numpy.sqrt(numpy.clip(1.0 - (npar * npar).sum(0), 0.0, None))
                # The delays fix the direction only up to a reflection in
                # the detector plane. Both roots are physical but put the
                # coalescence at times differing by twice the reference
                # detector's offset from that plane, so for some geometries
                # one of them is outside the tc prior for every sample.
                # Testing a root is one dot product, so rather than draw
                # blind and reject, draw only among the roots that survive
                # and scale the weight by how many did: with both kept the
                # expectation is (w+ + w-)/2 either way.
                # where each root puts the coalescence, still as an offset
                # from the epoch: the bounds move to offsets rather than
                # the times moving to GPS, which would cost the 2.4e-7 s
                loc0 = geom["loc0"]
                centre = t_off + loc0 @ npar
                swing = perp * (loc0 @ e3)
                # the two roots tested without stacking them: the stack
                # and the pair of (2, n) masks it forces are the only
                # reason those arrays exist
                _lo_b, _hi_b = tcmin - epoch_t, tcmax - epoch_t
                _up_t = centre + swing
                _dn_t = centre - swing
                ok_up = (_up_t >= _lo_b) & (_up_t <= _hi_b)
                ok_dn = (_dn_t >= _lo_b) & (_dn_t <= _hi_b)
                both = ok_up & ok_dn
                invalid |= ~(ok_up | ok_dn)
                # with both roots in the prior take either; with one, take
                # it, and the half below no longer cancels the pair
                up = numpy.where(both, self._choice_rng.random(vsamples) < 0.5, ok_up)
                nhat = e3[:, None] * numpy.where(up, perp, -perp)
                nhat += npar
                branch_corr = numpy.where(both, 0.0, -numpy.log(2.0))
            logw = -log_tcspan - numpy.log(2.0 * t12max) - dens + branch_corr

        dec = numpy.arcsin(numpy.clip(nhat[2], -1.0, 1.0))
        # arctan2 lands in (-pi, pi] and gmst is reduced, so the sum is in
        # (-pi, 3pi) and two conditional shifts wrap it. numpy.mod is 5.8x
        # slower for the same values.
        ra = numpy.arctan2(nhat[1], nhat[0]) + (gmst % (2 * numpy.pi))
        ra[ra < 0.0] += 2 * numpy.pi
        ra[ra >= 2 * numpy.pi] -= 2 * numpy.pi
        if ndet > 1:
            # the delays were drawn for an isotropic sky, of density
            # cos(dec) / 4pi in (ra, dec); reweight to the prior
            sky = self.marginalized_vector_priors
            logw = (
                logw
                + sky["ra"].logpdf(ra=ra)
                + sky["dec"].logpdf(dec=dec)
                - numpy.log(numpy.cos(dec) / (4 * numpy.pi))
            )

        fplus, fcross, delay = _patterns(dets, nhat)
        # tc has to be absolute; the test against the prior does not, and
        # in offsets it agrees exactly with the one the roots were chosen
        # by rather than to the 2.4e-7 s a double resolves near 1.19e9
        tc_off = t_off - delay[order[0]] - refloc @ nhat
        outside = (tc_off < tcmin - epoch_t) | (tc_off > tcmax - epoch_t)
        tc = epoch_t + tc_off
        logw = numpy.where(invalid | outside, -numpy.inf, logw)
        if not numpy.isfinite(logw).any():
            return False

        self.snr_params = ["tc", "ra", "dec"]
        self.sample_idx = numpy.arange(vsamples)
        self.precalc_antenna_factors = fplus, fcross, delay
        self.marginalize_vector_params["tc"] = tc
        self.marginalize_vector_params["dec"] = dec
        self.marginalize_vector_params["ra"] = ra
        self.marginalize_vector_params["logw_partial"] = logw
        if self._current_params is not None:
            self._current_params.update(self.marginalize_vector_params)
            self.marginalize_vector_weights += logw
        return True

    def draw_sky_times(self, snrs, size=None, ifos=None):
        """
        Draw ra, dec, and tc together using SNR timeseries to determine
        monte-carlo weights.
        """
        # First setup
        # precalculate dense sky grid and make dict and or array of the results
        if ifos is None:
            ifos = list(snrs.keys())
            if hasattr(self, "keep_ifos"):
                ifos = self.keep_ifos
        ikey = "".join(ifos)

        vsamples = size if size is not None else self.vsamples

        ndraw = vsamples
        if self.marginalize_sky_analytic and len(ifos) > 0:
            # alternative path: invert the delays instead of looking them up.
            # Falls through to the map below if it cannot produce a usable
            # draw, and says so, so a run cannot silently change estimator.
            if self.analytic_sky_draw(snrs, ifos, vsamples):
                return self.marginalize_vector_params
            if not getattr(self, "_analytic_fellback", False):
                self._analytic_fellback = True
                logger.warning(
                    "analytic sky draw produced no usable samples; "
                    "falling back to the pregenerated map"
                )

        # No good SNR peaks, go with prior draw
        if len(ifos) == 0:
            self.marginalize_vector_params["logw_partial"] = numpy.zeros(vsamples)
            return None

        def make_init():
            self.snr_params = ["tc", "ra", "dec"]
            size = self.marginalize_sky_initial_samples
            logger.info("drawing samples: %s", size)
            ra = self.marginalized_vector_priors["ra"].rvs(size=size)["ra"]
            dec = self.marginalized_vector_priors["dec"].rvs(size=size)["dec"]
            tcmin, tcmax = self.marginalized_vector_priors["tc"].bounds["tc"]
            tcave = (tcmax + tcmin) / 2.0
            d = {ifo: Detector(ifo, reference_time=tcave) for ifo in self.data}

            # What data structure to hold times? Dict of offset -> list?
            logger.info("sorting into time delay dict")
            dts = []
            for i in range(len(ifos) - 1):
                dt = d[ifos[0]].time_delay_from_detector(d[ifos[i + 1]], ra, dec, tcave)
                dt = numpy.rint(dt / snrs[ifos[0]].delta_t)
                dts.append(dt)

            fp, fc, dtc = {}, {}, {}
            for ifo in self.data:
                fp[ifo], fc[ifo], dtc[ifo] = d[ifo].antenna_pattern_and_delay(
                    ra, dec, 0.0, tcave
                )

            # time delay from geocenter to the frame tc is sampled in
            refframe = self.tc_ref_frame
            if refframe == "geocentric":
                dtref = numpy.zeros(len(ra))
            else:
                dtref = Detector(refframe, reference_time=tcave)
                dtref = dtref.time_delay_from_earth_center(ra, dec, tcave)

            dmap = {}
            for i, t in enumerate(tqdm.tqdm(zip(*dts, strict=True))):
                if t not in dmap:
                    dmap[t] = []
                dmap[t].append(i)

            if len(ifos) == 1:
                dmap[()] = numpy.arange(0, size, 1).astype(int)

            # Sky prior by bin
            bin_prior = {t: len(dmap[t]) / size for t in dmap}

            return dmap, tcmin, tcmax, fp, fc, ra, dec, dtc, dtref, bin_prior

        if not hasattr(self, "tinfo"):
            self.tinfo = {}

        if ikey not in self.tinfo:
            logger.info("pregenerating sky pointings")
            self.tinfo[ikey] = make_init()

        (dmap, tcmin, tcmax, fp, fc, ra, dec, dtc, dtref, bin_prior) = self.tinfo[ikey]

        # draw times from each snr time series
        # Is it worth doing this if some detector has low SNR?
        sref = None
        iref = None
        idx = []
        dx = []
        mcweight = None
        peak = {}
        for ifo in ifos:
            snr = snrs[ifo]
            pad = self.tc_window_padding
            tmin, tmax = tcmin - pad, tcmax + pad
            if hasattr(self, "tstart"):
                tmin = self.tstart[ifo]
                tmax = self.tend[ifo]

            start = max(tmin, snr.start_time + snr.delta_t)
            end = min(tmax, snr.end_time - snr.delta_t * 2)
            snr = snr.time_slice(start, end, mode="nearest")

            w = snr.squared_norm().numpy() / 2.0
            i = draw_sample(w, size=ndraw)
            peak[ifo] = w.max()
            # the times were drawn from this detector's series in
            # proportion to its likelihood, so normalizing over that
            # series is what turns it into the probability they were
            # drawn with. Normalizing over the drawn times instead would
            # make it a probability of one in however many were drawn,
            # and the answer would grow with the number of them.
            w -= logsumexp(w)

            if sref is not None:
                mcweight += w[i]
                delt = float(snr.start_time - sref.start_time)
                i += round(delt / sref.delta_t)
                dx.append(iref - i)
            else:
                sref = snr
                iref = i
                mcweight = w[i]

            idx.append(i)

        # check if delay is in dict, if not, throw out
        rand = numpy.random.uniform(0, 1, size=ndraw)
        ti = []
        ix = []
        wi = []
        for i in range(vsamples):
            t = tuple(x[i] for x in dx)
            if t in dmap:
                randi = int(rand[i] * (len(dmap[t])))
                ix.append(dmap[t][randi])
                wi.append(bin_prior[t])
                ti.append(i)

        # If we had really poor efficiency at finding a point, a detector
        # without a clear peak has spread its times over the whole window, so
        # few delays match any sky point. Draw from the other detectors; the
        # likelihood still uses all of them. One detector always finds points.
        if len(ix) < 0.05 * vsamples and len(ifos) > 1:
            quietest = min(ifos, key=peak.get)
            louder = [ifo for ifo in ifos if ifo != quietest]
            return self.draw_sky_times(snrs, size=size, ifos=louder)
        if len(ix) < 0.05 * vsamples:
            self.marginalize_vector_params["logw_partial"] = numpy.zeros(vsamples)
            return None

        # fill back to fixed size with repeat samples
        # sample order is random, so this should be OK statistically
        ix = numpy.resize(numpy.array(ix, dtype=int), vsamples)
        self.sample_idx = ix
        self.precalc_antenna_factors = fp, fc, dtc
        resize_factor = len(ti) / ndraw

        ra = ra[ix]
        dec = dec[ix]
        dtc = {ifo: dtc[ifo][ix] for ifo in dtc}
        dtref = dtref[ix]

        ti = numpy.resize(numpy.array(ti, dtype=int), vsamples)
        wi = numpy.resize(numpy.array(wi), vsamples)

        # Second draw a subsample size offset so that all times are covered
        tct = numpy.random.uniform(-snr.delta_t / 2.0, snr.delta_t / 2.0, size=len(ti))

        # convert from the reference ifo's time to the frame tc is sampled in
        tc = (
            tct + iref[ti] * snr.delta_t + float(sref.start_time) - dtc[ifos[0]] + dtref
        )

        # Update the current proposed times and the marginalization values.
        # The points were drawn from the incoherent likelihood rather than
        # from the prior, so each carries the ratio of the two. One tuple
        # of time samples gives one (tc, ra, dec): the reference detector
        # fixes tc and the delays between the detectors fix the sky bin.
        # So mcweight is a probability per time sample per sky bin, and
        # the sample spacing and the bin's share of the sky prior turn it
        # into a density that the tc prior can be divided by. Assumes a
        # uniform prior on tc, as the draws themselves do. Filling back up
        # to vsamples above makes what follows an average over the draws
        # that landed in a populated bin rather than a sum over all of
        # them, so resize_factor puts back the ones left out.
        logw_sky = (
            -mcweight[ti]
            + numpy.log(wi)
            + numpy.log(sref.delta_t / (tcmax - tcmin))
            + numpy.log(resize_factor)
        )
        # times the search had to leave out carry no prior weight
        logw_sky[(tc < tcmin) | (tc > tcmax)] = -numpy.inf

        self.marginalize_vector_params["tc"] = tc
        self.marginalize_vector_params["ra"] = ra
        self.marginalize_vector_params["dec"] = dec

        self.marginalize_vector_params["logw_partial"] = logw_sky

        if self._current_params is not None:
            # Update the importance weights for each vector sample
            self._current_params.update(self.marginalize_vector_params)
            self.marginalize_vector_weights += logw_sky

        return self.marginalize_vector_params

    def get_precalc_antenna_factors(self, ifo):
        """Get the antenna factors for marginalized samples if they exist"""
        ix = self.sample_idx
        fp, fc, dtc = self.precalc_antenna_factors
        return fp[ifo][ix], fc[ifo][ix], dtc[ifo][ix]

    def setup_peak_lock(
        self,
        sample_rate=4096,
        snrs=None,
        peak_lock_snr=None,
        peak_lock_ratio=1e4,
        peak_lock_region=4,
        peak_lock_search_samples=None,
        peak_lock_search_decimate=8,
        **kwargs,
    ):
        """
        Determine where to constrain marginalization based on
        the observed reference SNR peaks.

        Parameters
        ----------
        sample_rate : float
            The SNR sample rate
        snrs : Dict of SNR time series
            Either provide this or the model needs a function
            to get the reference SNRs.
        marginalize_sky_analytic: bool
            Draw (tc, ra, dec) by inverting the inter-detector delays in closed
            form instead of looking them up in the pregenerated map. The
            physical region is the exact ellipse the delays allow, so a drawn
            delay tuple cannot fail to correspond to a sky position, and the
            prior/proposal ratio is analytic rather than approximate.
            Falls back to the map, with a warning, if it cannot produce a
            usable draw.
        peak_lock_snr: float
            The minimum SNR to bother restricting from the prior range
        peak_lock_ratio: float
            The likelihood ratio (not log) relative to the peak to
            act as a threshold bounding region.
        peak_lock_region: int
            Number of samples to inclue beyond the strict region
            determined by the relative likelihood
        peak_lock_search_samples: int
            How far to search for the peak before each likelihood, in
            samples, centered on the region locked here. The region is then
            moved to wherever the peak turned out to be. It has to cover the
            furthest the peak can move; a warning is logged if the search
            ends at the edge. Off if not given.
        peak_lock_search_decimate: int
            Stride of that search, in samples. It only has to place the
            peak inside the region, so it must be no wider than one.

        """
        self.peak_lock_search_samples = (
            None if peak_lock_search_samples is None else int(peak_lock_search_samples)
        )
        self.peak_lock_search_decimate = int(peak_lock_search_decimate)
        self.peak_lock_sample_rate = float(sample_rate)

        # a model whose reference series is fixed has no peak to follow and
        # provides no coarse_series to look for one with
        if self.peak_lock_search_samples and not hasattr(self, "coarse_series"):
            logger.warning(
                "%s cannot search for the peak, so peak_lock_search_samples is ignored",
                type(self).__name__,
            )
            self.peak_lock_search_samples = None

        if "tc" not in self.marginalized_vector_priors:
            return

        tcmin, tcmax = self.marginalized_vector_priors["tc"].bounds["tc"]
        pad = self.tc_window_padding
        tstart = tcmin - pad
        tmax = tcmax - tcmin + pad * 2.0
        num_samples = int(tmax * sample_rate)
        self.tstart = dict.fromkeys(self.data, tstart)
        self.num_samples = dict.fromkeys(self.data, num_samples)
        self.peak_lock_peak = {}
        self.peak_lock_peak_snr = {}

        if snrs is None:
            if not hasattr(self, "ref_snr"):
                raise ValueError("Model didn't have a reference SNR!")
            snrs = self.ref_snr

        # Restrict the time range for constructing SNR time series
        # to identifiable peaks
        if peak_lock_snr is not None:
            peak_lock_snr = float(peak_lock_snr)
            peak_lock_ratio = float(peak_lock_ratio)
            peak_lock_region = int(peak_lock_region)

            for ifo in snrs:
                s = max(tstart, snrs[ifo].start_time)
                e = min(tstart + tmax, snrs[ifo].end_time)
                z = snrs[ifo].time_slice(s, e, mode="nearest")
                peak_snr, imax = z.abs_max_loc()
                times = z.sample_times
                peak_time = times[imax]

                logger.info(
                    "%s: Max Ref SNR Peak of %s at %s", ifo, peak_snr, peak_time
                )
                self.peak_lock_peak[ifo] = float(peak_time)
                self.peak_lock_peak_snr[ifo] = float(peak_snr)

                if peak_snr > peak_lock_snr:
                    target = peak_snr**2.0 / 2.0 - numpy.log(peak_lock_ratio)
                    target = (target * 2.0) ** 0.5

                    region = numpy.where(abs(z) > target)[0]
                    ts = times[region[0]] - peak_lock_region / sample_rate
                    te = times[region[-1]] + peak_lock_region / sample_rate
                    self.tstart[ifo] = ts
                    self.num_samples[ifo] = int((te - ts) * sample_rate)

            # Check times are commensurate with each other
            for ifo in snrs:
                ts = self.tstart[ifo]
                te = ts + self.num_samples[ifo] / sample_rate
                locked = ts, te

                for ifo2 in snrs:
                    if ifo == ifo2:
                        continue
                    ts2 = self.tstart[ifo2]
                    te2 = ts2 + self.num_samples[ifo2] / sample_rate
                    det = Detector(ifo)
                    dt = Detector(ifo2).light_travel_time_to_detector(det)

                    ts = max(ts, ts2 - dt)
                    te = min(te, te2 + dt)

                # an empty intersection is a negative number of samples,
                # which the kernel reports as an unexplained ValueError
                if te <= ts:
                    ts, te = locked
                    logger.warning(
                        "%s: the locked regions have no time in common; "
                        "keeping %s-%s. Widen them with peak_lock_ratio or "
                        "peak_lock_region, or check the reference "
                        "parameters",
                        ifo,
                        ts,
                        te,
                    )

                self.tstart[ifo] = ts
                self.num_samples[ifo] = int((te - ts) * sample_rate) + 1
                logger.info(
                    "%s: use region %s-%s, %s points",
                    ifo,
                    ts,
                    te,
                    self.num_samples[ifo],
                )

        self.tend = self.tstart.copy()
        for ifo in snrs:
            self.tend[ifo] += self.num_samples[ifo] / sample_rate
        self.peak_lock_start = self.tstart.copy()

    def follow_peak(self, wfs):
        """
        Move the locked region to wherever the peak is now

        The region is locked once, around a reference waveform, and the peak
        it was locked on moves with the parameters. A coarse pass over a
        wider range says where it went.

        The offset is measured from the region as locked, not from wherever
        the last call left it, so the region is a function of the current
        parameters alone. It is found in one detector and applied to all of
        them, which keeps the delays between them as they were locked.

        Does nothing when the marginalization points were precalculated,
        since those were drawn over the locked region.
        """
        if not getattr(self, "peak_lock_search_samples", None):
            return
        # the points were drawn over the region as locked; moving away from
        # them would lose them silently
        if hasattr(self, "premarg"):
            return
        if not hasattr(self, "peak_lock_start"):
            return

        # keep_ifos is not set until draw_ifos, which runs after the
        # reference series is built
        seen = [
            i
            for i in (getattr(self, "keep_ifos", None) or list(wfs))
            if i in self.peak_lock_peak
        ]
        if not seen:
            return
        # the loudest, whose peak is the least uncertain in time
        ifo = max(seen, key=self.peak_lock_peak_snr.get)

        rate = self.peak_lock_sample_rate
        locked = self.peak_lock_peak[ifo]
        delta_t = self.peak_lock_search_decimate / rate
        num = int(self.peak_lock_search_samples / self.peak_lock_search_decimate)
        start = locked - self.peak_lock_search_samples / rate / 2.0
        series = abs(numpy.array(self.coarse_series(ifo, wfs, start, delta_t, num)))

        # the peak rarely sits on a coarse sample, and its neighbours say
        # where between them it does
        i = int(numpy.argmax(series))
        if 0 < i < len(series) - 1:
            a, b, c = series[i - 1], series[i], series[i + 1]
            curve = a - 2.0 * b + c
            if curve < 0:
                i += numpy.clip(0.5 * (a - c) / curve, -0.5, 0.5)
        elif not getattr(self, "peak_lock_edge_warned", False):
            # the edge is still the best guess, so the region goes there
            logger.warning(
                "%s: the peak search ended at the edge of its "
                "window, so the peak may be beyond it; widen "
                "peak_lock_search_samples",
                ifo,
            )
            self.peak_lock_edge_warned = True

        # rounded to a whole sample of the region's own grid: a fractional
        # offset samples the series at shifted phases, which costs more than
        # placing the region more precisely gains
        shift = round((start + i * delta_t - locked) * rate) / rate

        for name in self.peak_lock_start:
            self.tstart[name] = self.peak_lock_start[name] + shift
            self.tend[name] = self.tstart[name] + self.num_samples[name] / rate

    def draw_ifos(
        self,
        snrs,
        peak_snr_threshold=3.0,
        log=True,
        precalculate_marginalization_points=False,
        **kwargs,
    ):
        """
        Helper utility to determine which ifos we should use based on the
        reference SNR time series.

        `peak_snr_threshold` is compared against the peak of the matched
        filter SNR series and only chooses the detectors that drive the
        extrinsic proposal, not the likelihood. It defaults to 3.0 because
        dropping a detector can leave no time delay to draw the sky from,
        which costs far more efficiency at low SNR than keeping a noisy one.
        """
        if "tc" not in self.marginalized_vector_priors:
            return None

        peak_snr_threshold = float(peak_snr_threshold)

        tcmin, tcmax = self.marginalized_vector_priors["tc"].bounds["tc"]
        ifos = list(snrs.keys())
        keep_ifos = []
        psnrs = []
        for ifo in ifos:
            snr = snrs[ifo]
            start = max(tcmin - self.tc_window_padding, snr.start_time)
            end = min(tcmax + self.tc_window_padding, snr.end_time)
            snr = snr.time_slice(start, end, mode="nearest")
            psnr = abs(snr).max()
            if psnr > peak_snr_threshold:
                keep_ifos.append(ifo)
            psnrs.append(psnr)

        if log:
            logger.info(
                "Ifos used for SNR based draws: %s, snrs: %s, peak_snr_threshold=%s",
                keep_ifos,
                psnrs,
                peak_snr_threshold,
            )

        self.keep_ifos = keep_ifos

        if precalculate_marginalization_points:
            num_points = int(float(precalculate_marginalization_points))
            self.premarg = self.snr_draw(size=num_points, snrs=snrs).copy()
            self.premarg["sample_idx"] = self.sample_idx
            self.premarg["antenna_factors"] = self.precalc_antenna_factors

        return keep_ifos

    @property
    def current_params(self):
        """
        The current parameters

        If a parameter has been vector marginalized, the likelihood should
        expect an array for the given parameter. This allows transparent
        vectorization for many models.
        """
        params = self._current_params
        for k in self.marginalize_vector_params:
            if k not in params:
                params[k] = self.marginalize_vector_params[k]
        # The weights themselves are reset in update(), not here: a draw's
        # weights have to survive the parameters being read again.
        if self._adapting():
            self._adapt_apply(params)
        return params

    def update(self, **params):
        """
        Move to a new point, and forget the weights that went with the
        last one.

        The weights start out equal and the draws add to them. Resetting
        here rather than whenever the parameters are read means a draw's
        weights survive being asked for the parameters afterwards, which
        is what the likelihoods do.
        """
        super().update(**params)
        self.marginalize_vector_weights = -numpy.log(self.vsamples)
        self._last_rqmc_cache = None

    @property
    def reconstruct_stats(self):
        """The parameters being drawn inline, in the order the levels run."""
        levels = getattr(self, "reconstruct_inline", [])
        names = []
        rqmc = getattr(self, "marginalize_extrinsic_rqmc", False)
        if "vector" in levels:
            names += list(self.marginalize_vector_params)
            if rqmc:
                ps = ("tc", "ra", "dec", "polarization", "inclination")
                names += [p for p in ps if p in {*self._rqmc_marg_params} - {*names}]
        if "distance" in levels and (
            self.distance_marginalization
            or (
                getattr(self, "marginalize_extrinsic_rqmc", False)
                and "distance" in self._rqmc_marg_params
            )
        ):
            names.append("distance")
        if "phase" in levels and (self.marginalize_phase or rqmc):
            names.append("coa_phase")
        return names

    @property
    def _extra_stats(self):
        """Adds whatever is being drawn inline to the model's own stats."""
        extra = super()._extra_stats + self.reconstruct_stats
        if getattr(self, "marginalize_extrinsic_rqmc", False) and "vess" not in extra:
            extra = [*extra, "vess"]
        return extra

    def draw_inline(self, sh_total, hh_total, vector):
        """
        Draw the marginalized parameters from the vectors the
        marginalization has just built, rather than by evaluating the
        likelihood again.

        The levels run in the order `reconstruct` does them, each conditioned
        on the point the level above drew. Conditioning is indexing here: the
        drawn vector point selects one entry of the inner products, and the
        drawn distance rescales them. `vector` is the unmarginalized loglr at
        each vector point.
        """
        rec = {}
        sh, hh = sh_total, hh_total
        levels = self.reconstruct_inline
        if "vector" in levels and self.marginalize_vector_params:
            drawn, _, xl = self.draw_vector(vector)
            rec.update(drawn)
            if numpy.ndim(sh):
                sh, hh = sh[xl], hh[xl]

        if "distance" in levels and self.distance_marginalization:
            drawn, _, _ = self.draw_distance(sh, -0.5 * hh)
            rec.update(drawn)
            rescale = self.dist_ref / drawn["distance"]
            sh, hh = sh * rescale, hh * rescale**2.0

        if "phase" in levels and self.marginalize_phase:
            drawn, _, _ = self.draw_phase(sh, -0.5 * hh)
            rec.update(drawn)

        # recorded like any other stat, so whatever the sampler keeps for a
        # point carries its drawn parameters with it. The marginalized
        # loglikelihood is left alone; it is what the sampler is sampling.
        for name in self.reconstruct_stats:
            setattr(self._current_stats, name, rec[name])

    def draw_vector(self, loglr):
        """
        Draw one of the vector marginalization points, given the
        unmarginalized loglr at each. Returns the parameters there, the loglr
        there, and the index, which the next level conditions on.
        """
        xl = draw_sample(
            loglr + self.marginalize_vector_weights, rng=self.marginalize_rng
        )
        rec = {k: v[xl] for k, v in self.marginalize_vector_params.items()}
        return rec, loglr[xl], xl

    def draw_distance(self, sh, mhh, rng=None):
        """
        Draw a distance, given the inner products at the reference
        distance (`mhh` being minus one half of the second). Returns as
        `draw_vector` does.

        Marginalizing integrates over a grid spanning the prior; the draw only
        needs to resolve where the weight actually is. Those are separate
        requirements, and the second one is met here without a fine grid
        everywhere: the weight is quadratic in dref / d, so its peak and width
        follow from the inner products, and points are put there directly
        rather than searched for. A coarse grid underneath carries the tails
        and anything the width misses.
        """
        hh = -2.0 * mhh
        dref = self.dist_ref
        # with the phase marginalized the weight follows the modulus
        amp = abs(sh) if self.marginalize_phase else sh.real

        locs = self.dist_coarse
        if amp > 0 and hh > 0:
            rpeak = amp / hh
            dpeak = dref / rpeak
            # a width in dref / d carried over to a width in d
            width = dref / (numpy.sqrt(hh) * rpeak**2)
            lo = max(self.dist_locs[0], dpeak - DISTANCE_WIDTHS * width)
            hi = min(self.dist_locs[-1], dpeak + DISTANCE_WIDTHS * width)
            if hi > lo:
                n = int(numpy.clip(DISTANCE_PER_WIDTH * (hi - lo) / width, 16, 4096))
                locs = numpy.union1d(locs, numpy.linspace(lo, hi, n))

        r = dref / locs
        x = amp * r
        loglr = x - 0.5 * hh * r**2
        if self.marginalize_phase:
            loglr = loglr + numpy.log(i0e(x))

        # cells meet halfway between their points, so a point sits inside the
        # weight it carries however uneven the spacing is
        edges = numpy.empty(len(locs) + 1)
        edges[1:-1] = 0.5 * (locs[1:] + locs[:-1])
        edges[0] = 1.5 * locs[0] - 0.5 * locs[1]
        edges[-1] = 1.5 * locs[-1] - 0.5 * locs[-2]
        mass = (
            numpy.exp(loglr - loglr.max())
            * numpy.interp(locs, self.dist_locs, self.dist_density)
            * numpy.diff(edges)
        )

        rng = rng or self.marginalize_rng or numpy.random
        cdf = mass.cumsum()
        xl = int(numpy.searchsorted(cdf, rng.uniform() * cdf[-1]))
        xl = min(xl, len(locs) - 1)
        distance = edges[xl] + rng.uniform() * (edges[xl + 1] - edges[xl])
        return {"distance": distance}, float(numpy.interp(distance, locs, loglr)), xl

    def draw_phase(self, sh, hh, rng=None):
        """
        Draw a coalescence phase, given the inner products before phase
        marginalization (`hh` being minus one half of it). Returns as
        `draw_vector` does, without an index, as nothing is indexed.

        The phase enters as exp(-2i phase), so the weight is
        |sh| cos(2 phase - arg sh), which is a von Mises in twice the phase.
        That is drawn from directly rather than off a grid: the draw is then
        the exact one, and a grid fine enough to hide its own spacing is not
        needed. This uses the same dominant-mode assumption that phase
        marginalization itself does.
        """
        rng = rng or self.marginalize_rng or numpy.random
        # only twice the phase is determined, leaving two modes a half turn
        # apart, so pick between them
        angle = rng.vonmises(numpy.angle(sh), abs(sh))
        phase = (0.5 * angle) % numpy.pi
        if rng.uniform() < 0.5:
            phase += numpy.pi
        return ({"coa_phase": phase}, (numpy.exp(-2.0j * phase) * sh).real + hh, None)

    def reconstruct(self, rec=None, seed=None, set_loglr=None):
        """
        Reconstruct the distance or vectored marginalized parameter
        of this class.
        """
        if seed is not None:
            numpy.random.seed(seed)
            if self.marginalize_rng is not None:
                self.marginalize_rng = numpy.random.default_rng(seed)

        if rec is None:
            rec = {}

        if set_loglr is None:

            def get_loglr():
                p = self.current_params.copy()
                p.update(rec)
                self.update(**p)
                return self.loglr
        else:
            get_loglr = set_loglr

        if self.marginalize_vector_params:
            logger.debug("Reconstruct vector")
            self.reconstruct_vector = True
            self.reset_vector_params()
            drawn, loglr, _ = self.draw_vector(get_loglr())
            rec.update(drawn)
            self.reconstruct_vector = False

        if self.distance_marginalization:
            logger.debug("Reconstruct distance")
            # call likelihood to get vector output
            self.reconstruct_distance = True
            drawn, loglr, _ = self.draw_distance(*get_loglr())
            rec.update(drawn)
            self.reconstruct_distance = False

        if self.marginalize_phase:
            logger.debug("Reconstruct phase")
            self.reconstruct_phase = True
            drawn, loglr, _ = self.draw_phase(*get_loglr())
            rec.update(drawn)
            self.reconstruct_phase = False

        rec["loglr"] = loglr
        rec["loglikelihood"] = self.lognl + rec["loglr"]
        return rec


def _distance_marg_table(shs, hhs, distance, phase, chunk=8):
    """
    The distance marginalized likelihood on a grid of sh and hh.

    Element by element the same as ``marginalize_likelihood(sh, hh,
    distance=distance, phase=phase)``, but the parts that depend only on sh
    and the distance samples, the phase marginalization above all, are
    worked out once per row rather than once per point.
    """
    dist_rescale, dist_weights = distance
    logw = numpy.log(dist_weights)
    r2 = dist_rescale**2.0
    out = numpy.empty((len(shs), len(hhs)))
    for i, sh in enumerate(tqdm.tqdm(shs)):
        a = (abs(sh) if phase else numpy.real(sh)) * dist_rescale
        if phase:
            a = numpy.log(i0e(a)) + a
        # a few rows of hh at a time keep the temporaries in cache
        for c in range(0, len(hhs), chunk):
            y = (a - 0.5 * (hhs[c : c + chunk, None] * r2)) + logw
            m = y.max(axis=1)
            ok = numpy.isfinite(m)
            res = numpy.empty(len(y))
            res[ok] = m[ok] + numpy.log(numpy.exp(y[ok] - m[ok, None]).sum(axis=1))
            res[~ok] = [float(logsumexp(row)) for row in y[~ok]]
            out[i, c : c + len(y)] = res
    return out


def setup_distance_marg_interpolant(
    dist_marg, phase=False, snr_range=(1, 50), density=(1000, 1000)
):
    """
    Create the interpolant for distance marginalization

    Parameters
    ----------
    dist_marg: tuple of two arrays
        The (dist_loc, dist_weight) tuple which defines the grid
        for integrating over distance
    snr_range: tuple of (float, float)
        Tuple of min, max SNR that the interpolant is expected to work
        for.
    density: tuple of (float, float)
        The number of samples in either dimension of the 2d interpolant

    Returns
    -------
    interp: function
        Function which returns the precalculated likelihood for a given
        inner product sh/hh.

    """
    dist_rescale, _ = dist_marg
    logger.info("Interpolator valid for SNRs in %s", snr_range)
    logger.info("Interpolator using grid %s", density)
    # approximate maximum shr and hhr values, assuming the true SNR is
    # within the indicated range (and neglecting noise fluctuations)
    snr_min, snr_max = snr_range
    smax = dist_rescale.max()
    smin = dist_rescale.min()
    shr_max = snr_max**2.0 / smin
    hhr_max = snr_max**2.0 / smin / smin

    shr_min = snr_min**2.0 / smax
    hhr_min = snr_min**2.0 / smax / smax

    # The table is uniform in log(sh) and log(hh), so where a point falls in
    # it is arithmetic. The spline is fixed by assuming the table carries on
    # flat past its edge, an error that falls by a factor of ~4 per cell
    # inwards, so the table extends this many cells beyond the range.
    pad = 8

    def axis(vmin, vmax, num):
        step = numpy.log(vmax / vmin) / (num - 1)
        return numpy.log(vmin) + step * numpy.arange(-pad, num + pad), step

    log_shr, dlog_shr = axis(shr_min, shr_max, density[0])
    log_hhr, dlog_hhr = axis(hhr_min, hhr_max, density[1])
    logger.info("Setup up likelihood interpolator")
    lvals = _distance_marg_table(
        numpy.exp(log_shr), numpy.exp(log_hhr), dist_marg, phase
    )
    coeffs = ndimage.spline_filter(lvals, order=3, mode="nearest")

    # said once, the first time it happens
    warned = [False]

    def warn_out_of_range():
        warned[0] = True
        logger.warning(
            "A likelihood evaluation asked for a signal to noise ratio "
            "outside marginalize_distance_snr_range %s; beyond it the "
            "distance marginalized likelihood is set to zero, which biases "
            "the result. Widen the range.",
            snr_range,
        )

    # Out-of-range queries are set to -inf below. Clamping them to the table
    # edge instead was considered and NOT adopted: zeroing the likelihood makes
    # such samples unrecoverable, and when a large fraction of the extrinsic
    # draws fall below the SNR floor the estimate is left resting on a handful
    # of survivors. The edge value would OVERSTATE a genuinely sub-floor point
    # while staying negligible against in-range samples, so revisit this if the
    # out-of-range warning below fires on a large fraction of draws.

    def interp_wrapper(x, y, bounds_check=True):
        k = None
        # a zero-dimensional array is a single point but is not a float
        scalar = numpy.ndim(x) == 0
        if bounds_check:
            if scalar:
                if x > shr_max or x < shr_min or y > hhr_max or y < hhr_min:
                    if not warned[0]:
                        warn_out_of_range()
                    return -numpy.inf
            else:
                k = (x > shr_max) | (x < shr_min)
                k = k | (y > hhr_max) | (y < hhr_min)
                # short circuits, so this costs nothing once said
                if not warned[0] and k.any():
                    warn_out_of_range()

        # clipped before the log: sh can be negative without phase
        # marginalization, and the mask does not overwrite a nan
        index = numpy.empty((2, numpy.size(x)))
        index[0] = (numpy.log(numpy.clip(x, shr_min, shr_max)) - log_shr[0]) / dlog_shr
        index[1] = (numpy.log(numpy.clip(y, hhr_min, hhr_max)) - log_hhr[0]) / dlog_hhr
        v = ndimage.map_coordinates(
            coeffs, index, order=3, mode="nearest", prefilter=False
        )
        if k is not None:
            v[k] = -numpy.inf
        # marginalize_likelihood tells a point from a vector by asking for
        # a float; a length-one array goes through the weight instead
        if scalar:
            return float(v[0])
        return v

    return interp_wrapper


def _logsumexp_weighted(x, logw):
    """
    log sum_i exp(x_i) w_i, with the weights given as their logarithm.

    The same value as ``logsumexp(x, b=exp(logw))`` and 13x cheaper, because
    it adds the log weights instead of exponentiating them and reducing
    against them. It also survives weights that ``exp`` sends to zero, which
    the b form returns nan for; the sky draw marks rejected samples with a
    log weight of -inf, so that case is reachable.
    """
    y = x + logw
    m = y.max()
    if not numpy.isfinite(m):
        # every sample rejected, or an infinite likelihood; leave those to
        # the general routine rather than guessing here
        return float(logsumexp(y))
    return float(m + numpy.log(numpy.exp(y - m).sum()))


def marginalize_likelihood(
    sh,
    hh,
    logw=None,
    phase=False,
    distance=False,
    skip_vector=False,
    interpolator=None,
    return_peak=False,
    return_complex=False,
    monitor_ess=False,
    return_vector=False,
):
    """
    Return the marginalized likelihood.

    Apply various marginalizations to the data, including phase, distance,
    and brute-force vector marginalizations. Several options relate
    to how the distance marginalization is approximated and others allow for
    special return products to aid in parameter reconstruction.

    Parameters
    ----------
    sh: complex float or numpy.ndarray
        The data-template inner product
    hh: complex float or numpy.ndarray
        The template-template inner product
    logw:
        log weighting factors if vector marginalization is used, if not
        given, each sample is assumed to be equally weighted
    phase: bool, False
        Enable phase marginalization. Only use if orbital phase can be related
        to just a single overall phase (e.g. not true for waveform with
        sub-dominant modes)
    skip_vector: bool, False
        Don't apply marginalization of vector component of input (i.e. leave
        as vector).
    interpolator: function, None
        If provided, internal calculation is skipped in favor of a
        precalculated interpolating function which takes in sh/hh
        and returns the likelihood.
    return_peak: bool, False
        Return the peak likelihood and index if using passing an array as
        input in addition to the marginalized over the array likelihood.
    return_complex: bool, False
        Return the sh / hh data products before applying phase marginalization.
        This option is intended to aid in reconstucting phase marginalization
        and is unlikely to be useful for other purposes.
    return_vector: bool, False
        Also return the unmarginalized loglr at each point. That is the
        distribution reconstruction draws from, so returning it saves
        evaluating the likelihood again to get it back.

    Returns
    -------
    loglr: float
        The marginalized loglikehood ratio

    """
    if distance and not interpolator and not numpy.isscalar(sh):
        raise ValueError(
            "Cannot do vector marginalization and distance at the same time"
        )

    if logw is None:
        logw = 0 if isinstance(hh, float) else -numpy.log(len(sh))

    if return_complex:
        pass
    elif phase:
        sh = abs(sh)
    else:
        sh = sh.real

    if interpolator:
        # pre-calculated result for this function
        vloglr = interpolator(sh, hh)

        if skip_vector:
            return vloglr
    else:
        # explicit calculation
        if distance:
            # brute force distance path
            dist_rescale, dist_weights = distance
            sh = sh * dist_rescale
            hh = hh * dist_rescale**2.0
            logw = numpy.log(dist_weights)

        if return_complex:
            return sh, -0.5 * hh

        # Apply the phase marginalization
        if phase:
            sh = numpy.log(i0e(sh)) + sh

        # Calculate loglikelihood ratio
        vloglr = sh - 0.5 * hh

    if return_peak:
        maxv = vloglr.argmax()
        maxl = vloglr[maxv]

    vector = vloglr

    # Do brute-force marginalization if loglr is a vector
    if isinstance(vloglr, float):
        vloglr = float(vloglr)
    elif not skip_vector:
        if monitor_ess:
            # how many of the drawn points carry the answer: low against
            # the number drawn means it rests on a handful of them
            lw = vloglr + logw
            w = numpy.exp(lw - lw.max())
            logger.info(
                "vector marginalization: %.0f effective of %d",
                w.sum() ** 2.0 / numpy.vdot(w, w),
                len(w),
            )
        vloglr = _logsumexp_weighted(vloglr, logw)

    if return_peak:
        return vloglr, maxv, maxl
    if return_vector:
        return vloglr, vector
    return vloglr
