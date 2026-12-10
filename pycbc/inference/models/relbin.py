# Copyright (C) 2020  Daniel Finstad
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation; either version 3 of the License, or (at your
# option) any later version.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
# Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.


#
# =============================================================================
#
#                                   Preamble
#
# =============================================================================
#
"""
This module provides model classes and functions for implementing
a relative binning likelihood for parameter estimation.
"""

import itertools
import logging
import math
import time
from dataclasses import make_dataclass

import numpy  # noqa: ICN001
from scipy.interpolate import interp1d
from scipy.linalg import qr as scipy_qr

from pycbc.detector import Detector
from pycbc.types import Array, TimeSeries
from pycbc.waveform import (
    FailedWaveformError,
    fd_det_sequence,
    get_fd_det_waveform_sequence,
    get_fd_waveform_sequence,
    smooth_fd_mode_sequence_approximants,
)
from pycbc.waveform.waveform_modes import (
    get_fd_waveform_mode_sequence,
    get_smooth_mode_carriers,
)

from .gaussian_noise import BaseGaussianNoise, catch_waveform_error
from .relbin_cpu import (
    harmonics_q_c,
    likelihood_parts,
    likelihood_parts_det,
    likelihood_parts_det_multi,
    likelihood_parts_multi,
    likelihood_parts_multi_v,
    likelihood_parts_v,
    likelihood_parts_v_pol,
    likelihood_parts_v_pol_time,
    likelihood_parts_v_time,
    likelihood_parts_vector,
    likelihood_parts_vectorp,
    likelihood_parts_vectort,
    snr_predictor,
    snr_predictor_dom,
    summary_time_grid_c,
    z_lagrange6_c,
)
from .tools import DistMarg, str_to_bool

logger = logging.getLogger(__name__)

# Beyond about this many samples across the peak the scatter of the time
# marginalization stops falling with the sample rate: it levels off at a
# floor set by how many times are drawn rather than by how finely the grid
# resolves them. Measured across binary neutron star, neutron star black
# hole and binary black hole signals; the level of that floor varied by a
# factor of fifty and so is not predicted here, only warned about.
FLOOR_RESOLVED = 20.0


def setup_bins(
    f_full,
    f_lo,
    f_hi,
    chi=1.0,
    eps=0.1,
    gammas=None,
    max_bin_df=None,
):
    """
    Construct frequency bins for use in a relative likelihood
    model. For details, see [Barak, Dai & Venumadhav 2018].

    Parameters
    ----------
    f_full : array
        The full resolution array of frequencies being used in the analysis.
    f_lo : float
        The starting frequency used in matched filtering. This will be the
        left edge of the first frequency bin.
    f_hi : float
        The ending frequency used in matched filtering. This will be the right
        edge of the last frequency bin.
    chi : float, optional
        Tunable parameter, see [Barak, Dai & Venumadhav 2018]
    eps : float, optional
        Tunable parameter, see [Barak, Dai & Venumadhav 2018]. Lower values
        result in larger number of bins.
    gammas : array, optional
        Frequency powerlaw indices to be used in computing bins.

    Returns
    -------
    nbin : int
        Number of bins.
    fbin : numpy.array of floats
        Bin edge frequencies.
    fbin_ind : numpy.array of ints
        Indices of bin edges in full frequency array.

    """
    f = numpy.linspace(f_lo, f_hi, 10000)
    # f^ga power law index
    ga = (
        gammas
        if gammas is not None
        else numpy.array([-5.0 / 3, -2.0 / 3, 1.0, 5.0 / 3, 7.0 / 3])
    )
    logger.info("Using powerlaw indices: %s", ga)
    dalp = chi * 2.0 * numpy.pi / numpy.absolute((f_lo**ga) - (f_hi**ga))
    dphi = numpy.sum(
        numpy.array(
            [numpy.sign(g) * d * (f**g) for g, d in zip(ga, dalp, strict=True)]
        ),
        axis=0,
    )
    dphi_diff = dphi - dphi[0]
    # now construct frequency bins
    nbin = int(dphi_diff[-1] / eps)
    dphi2f = interp1d(dphi_diff, f, kind="slinear", bounds_error=False, fill_value=0.0)
    dphi_grid = numpy.linspace(dphi_diff[0], dphi_diff[-1], nbin + 1)
    # frequency grid points
    fbin = dphi2f(dphi_grid)
    # indices of frequency grid points in the FFT array
    fbin_ind = numpy.searchsorted(f_full, fbin)
    for idx_fbin, idx_f_full in enumerate(fbin_ind):
        if idx_f_full == 0:
            curr_idx = 0
        elif idx_f_full == len(f_full):
            curr_idx = len(f_full) - 1
        else:
            abs1 = abs(f_full[idx_f_full] - fbin[idx_fbin])
            abs2 = abs(f_full[idx_f_full - 1] - fbin[idx_fbin])
            curr_idx = idx_f_full - 1 if abs1 > abs2 else idx_f_full
        fbin_ind[idx_fbin] = curr_idx
    fbin_ind = numpy.unique(fbin_ind)
    if not max_bin_df or float(max_bin_df) <= 0:
        return fbin_ind
    out, md = [int(fbin_ind[0])], float(max_bin_df)
    for i0, i1 in itertools.pairwise(map(int, fbin_ind)):
        if (df_w := float(f_full[i1] - f_full[i0])) > md and (i1 - i0) > 1:
            pts = numpy.linspace(i0, i1, math.ceil(df_w / md) + 1, dtype=int)
            out.extend(int(v) for v in pts[1:] if int(v) > out[-1])
        elif i1 > out[-1]:
            out.append(i1)
    return numpy.asarray(out, dtype=numpy.int64)


_IMS_FS = ("jmodes", "r_edges", "r0", "r1", "m_stack", "is_aligned_single_stream")
IntrinsicModeState = make_dataclass("IntrinsicModeState", _IMS_FS)


def _ylm_m2_terms(el, em):
    f, k = math.factorial, (2 * el + 1) / (4 * math.pi)
    pref = math.sqrt(k * f(el + em) * f(el - em) * f(el + 2) * f(el - 2))
    rs = range(max(0, 2 - em), min(el + 2, el - em) + 1)
    den = lambda r: f(el + 2 - r) * f(r) * f(r + em - 2) * f(el - em - r)  # noqa: E731
    c = lambda r: pref * ((-1) ** (r + em - 2)) / den(r)  # noqa: E731
    return tuple((c(r), 2 * el + 2 - em - 2 * r, 2 * r + em - 2) for r in rs)


def _ylm_m2_mat(modes):
    ts = [_ylm_m2_terms(el, em) for el, em in modes]
    ps = sorted({(a, b) for t in ts for _, a, b in t})
    C = numpy.zeros((len(ps), len(modes)), numpy.complex128)
    idx = {p: i for i, p in enumerate(ps)}
    for j, t in enumerate(ts):
        for c, a, b in t:
            C[idx[(a, b)], j] += c
    return numpy.array([a for a, _ in ps]), numpy.array([b for _, b in ps]), C


def _ylm_m2_eval(mat, th):
    aa, ba, C = mat
    mp = max(int(aa.max()), int(ba.max())) if len(aa) else 0
    sh, ch = numpy.sin(0.5 * th), numpy.cos(0.5 * th)
    sh, ch = numpy.sin(0.5 * th), numpy.cos(0.5 * th)
    sp, cp = numpy.ones((2, mp + 1, len(th)), float)
    for k in range(mp):
        sp[k + 1], cp[k + 1] = sp[k] * sh, cp[k] * ch
    return (cp[aa] * sp[ba]).T @ C


class Relative(DistMarg, BaseGaussianNoise):
    r"""
    Model that assumes the likelihood in a region around the peak
    is slowly varying such that a linear approximation can be made, and
    likelihoods can be calculated at a coarser frequency resolution. For
    more details on the implementation, see https://arxiv.org/abs/1806.08792.

    This model requires the use of a fiducial waveform whose parameters are
    near the peak of the likelihood. The fiducial waveform and all template
    waveforms used in likelihood calculation are currently generated using
    the SPAtmplt approximant.

    For more details on initialization parameters and definition of terms, see
    :py:class:`BaseGaussianNoise`.

    Parameters
    ----------
    variable_params : (tuple of) string(s)
        A tuple of parameter names that will be varied.
    data : dict
        A dictionary of data, in which the keys are the detector names and the
        values are the data (assumed to be unwhitened). All data must have the
        same frequency resolution.
    low_frequency_cutoff : dict
        A dictionary of starting frequencies, in which the keys are the
        detector names and the values are the starting frequencies for the
        respective detectors to be used for computing inner products.
    figucial_params : dict
        A dictionary of waveform parameters to be used for generating the
        fiducial waveform. Keys must be parameter names in the form
        'PARAM_ref' where PARAM is a recognized extrinsic parameter or
        an intrinsic parameter compatible with the chosen approximant.
    gammas : array of floats, optional
        Frequency powerlaw indices to be used in computing frequency bins.
    epsilon : float, optional
        Tuning parameter used in calculating the frequency bins. Lower values
        will result in higher resolution and more bins.
    earth_rotation: boolean, optional
        Default is False. If True, then vary the fp/fc polarization values
        as a function of frequency bin, using a predetermined PN approximation
        for the time offsets.
    \**kwargs :
        All other keyword arguments are passed to
        :py:class:`BaseGaussianNoise`.

    """

    name = "relative"

    def __init__(
        self,
        variable_params,
        data,
        low_frequency_cutoff,
        fiducial_params=None,
        gammas=None,
        epsilon=None,
        earth_rotation=False,
        earth_rotation_mode=2,
        marginalize_phase=None,
        mode_decomposition=False,
        **kwargs,
    ):
        md = {
            "max_bin_df": None,
            "prec_version": None,
            "prune_modes": True,
            "prune_snr": 50.0,
        }
        md |= {
            "prune_tol_nats": 1e-4,
            "split_coprec": True,
            "dt_g": 5e-4,
            "tc_center": None,
        }
        md |= {"tc_half_width": 0.15, "reference_distance": 1.0}
        mcfg = {k: kwargs.pop(k, v) for k, v in md.items()}
        use_rqmc = bool(str_to_bool(kwargs.get("marginalize_extrinsic_rqmc", False)))
        if isinstance(mode_decomposition, str) and mode_decomposition.lower() == "auto":
            sp = kwargs.get("static_params") or {}
            app = sp.get("approximant") or (fiducial_params or {}).get("approximant")
            apps = smooth_fd_mode_sequence_approximants()
            self.mode_decomposition = use_rqmc or (app in apps)
        else:
            self.mode_decomposition = bool(str_to_bool(mode_decomposition)) or use_rqmc
        mp_arg = marginalize_phase
        explicit_mp = None if mp_arg is None else bool(str_to_bool(mp_arg))
        mp_init = (not self.mode_decomposition) if explicit_mp is None else explicit_mp
        vp, kw = self.setup_marginalization(
            variable_params, marginalize_phase=mp_init, **kwargs
        )
        super().__init__(vp, data, low_frequency_cutoff, **kw)
        self.still_needs_det_response = (
            self.static_params.get("approximant") in fd_det_sequence
        )
        self.f, self.df, self.end_time, self.det = {}, {}, {}, {}
        self.h00, self.h00_sparse = {}, {}
        self.fedges, self.edges, self.sdat = {}, {}, {}
        self.ta, self.antenna_time = {}, {}
        self.return_sh_hh, self.extrinsic_marg = False, None
        self.fid_params = dict(self.static_params, **(fiducial_params or {}))
        for k in list(self.static_params):
            if self.fid_params.get(k) == "REPLACE":
                self.fid_params.pop(k, None)
        md = self.mode_decomposition
        eps_val = None if epsilon is None else float(epsilon)
        if md:
            self._setup_mode_relbin(eps_val, explicit_mp, mcfg)
        else:
            self.shifted, self.flimits = {}, {}
            self.setup_fiducial()
            self.setup_bin_layout(
                0.5 if eps_val is None else eps_val,
                gammas,
                earth_rotation,
                int(earth_rotation_mode),
            )

    def setup_fiducial(self):
        """
        Generate the fiducial waveform and the data to compare against it.

        Redone when the fiducial parameters change. The bins are laid out
        from what this leaves behind, so they have to be laid out again
        after it.
        """
        for ifo in self.data:
            # store data and frequencies
            d0 = self.data[ifo]
            self.f[ifo] = d0.sample_frequencies.numpy()
            self.df[ifo] = d0.delta_f
            self.end_time[ifo] = float(d0.end_time)

            # generate fiducial waveform
            f_lo = self.kmin[ifo] * self.df[ifo]
            f_hi = self.kmax[ifo] * self.df[ifo]
            logger.info(
                "%s: Generating fiducial waveform from %s to %s Hz",
                ifo,
                f_lo,
                f_hi,
            )

            # prune low frequency samples to avoid waveform errors
            fpoints = Array(self.f[ifo].astype(numpy.float64))
            fpoints = fpoints[self.kmin[ifo] : self.kmax[ifo] + 1]

            if self.still_needs_det_response:
                wave = get_fd_det_waveform_sequence(
                    ifos=ifo, sample_points=fpoints, **self.fid_params
                )
                curr_wav = wave[ifo]
                self.ta[ifo] = 0.0
            else:
                fid_hp, fid_hc = get_fd_waveform_sequence(
                    sample_points=fpoints, **self.fid_params
                )
                # Apply detector response if not handled by
                # the waveform generator. The detector is referenced at the
                # event time, as the sky draws are.
                fid_tc = self.geocentric_tc(
                    self.fid_params["tc"],
                    self.fid_params["ra"],
                    self.fid_params["dec"],
                )
                self.det[ifo] = Detector(ifo, reference_time=fid_tc)
                fp, fc, dt = self.det[ifo].antenna_pattern_and_delay(
                    self.fid_params["ra"],
                    self.fid_params["dec"],
                    self.fid_params["polarization"],
                    fid_tc,
                )
                self.ta[ifo] = fid_tc + dt
                curr_wav = fid_hp * fp + fid_hc * fc

            # check for zeros at low and high frequencies
            # make sure only nonzero samples are included in bins
            numzeros_lo = list(curr_wav != 0j).index(True)
            if numzeros_lo > 0:
                new_kmin = self.kmin[ifo] + numzeros_lo
                f_lo = new_kmin * self.df[ifo]
                logger.info(
                    "WARNING! Fiducial waveform starts above "
                    "low-frequency-cutoff, initial bin frequency "
                    "will be %s Hz",
                    f_lo,
                )
            numzeros_hi = list(curr_wav[::-1] != 0j).index(True)
            if numzeros_hi > 0:
                new_kmax = self.kmax[ifo] - numzeros_hi
                f_hi = new_kmax * self.df[ifo]
                logger.info(
                    "WARNING! Fiducial waveform terminates below "
                    "high-frequency-cutoff, final bin frequency "
                    "will be %s Hz",
                    f_hi,
                )

            self.ta[ifo] -= self.end_time[ifo]
            curr_wav.resize(len(self.f[ifo]))
            curr_wav = numpy.roll(curr_wav, self.kmin[ifo])

            # We'll apply this to the data, in lieu of the ref waveform
            # This makes it easier to compare target signal to reference later
            tshift = numpy.exp(-2.0j * numpy.pi * self.f[ifo] * self.ta[ifo])
            self.h00[ifo] = numpy.array(curr_wav)  # * tshift
            self.shifted[ifo] = self.data[ifo] * numpy.conjugate(tshift)
            self.flimits[ifo] = (f_lo, f_hi)

    def setup_bin_layout(self, epsilon, gammas, earth_rotation, earth_rotation_mode):
        """
        Place the frequency bins and compute the summary data for them.

        Everything this needs is left behind by
        :py:meth:`setup_fiducial`, so it can be redone on its own to
        change the resolution without generating the fiducial waveform
        again.
        """
        for ifo in self.data:
            f_lo, f_hi = self.flimits[ifo]

            logger.info("Computing frequency bins")
            fbin_ind = setup_bins(
                f_full=self.f[ifo],
                f_lo=f_lo,
                f_hi=f_hi,
                gammas=gammas,
                eps=float(epsilon),
            )
            logger.info("Using %s bins for this model", len(fbin_ind))

            self.fedges[ifo] = self.f[ifo][fbin_ind]
            self.edges[ifo] = fbin_ind
            self.init_from_frequencies(self.shifted[ifo], self.h00, fbin_ind, ifo)
            self.antenna_time[ifo] = self.setup_antenna(
                earth_rotation, earth_rotation_mode, self.fedges[ifo]
            )
        self.combine_layout()

    def init_from_frequencies(self, data, h00, fbin_ind, ifo):
        bins = numpy.array(
            [(fbin_ind[i], fbin_ind[i + 1]) for i in range(len(fbin_ind) - 1)]
        )

        # store low res copy of fiducial waveform
        self.h00_sparse[ifo] = h00[ifo].copy().take(fbin_ind)

        # compute summary data
        logger.info(
            "Calculating summary data at frequency resolution %s Hz",
            self.df[ifo],
        )

        a0, a1 = self.summary_product(data, h00[ifo], bins, ifo)
        b0, b1 = self.summary_product(h00[ifo], h00[ifo], bins, ifo)
        self.sdat[ifo] = {"a0": a0, "a1": a1, "b0": abs(b0), "b1": abs(b1)}

    def combine_layout(self):
        # determine the unique ifo layouts
        self.edge_unique = []
        self.ifo_map = {}
        for ifo in self.fedges:
            if len(self.edge_unique) == 0:
                self.ifo_map[ifo] = 0
                self.edge_unique.append(Array(self.fedges[ifo]))
            else:
                for i, edge in enumerate(self.edge_unique):
                    if numpy.array_equal(edge, self.fedges[ifo]):
                        self.ifo_map[ifo] = i
                        break
                else:
                    self.ifo_map[ifo] = len(self.edge_unique)
                    self.edge_unique.append(Array(self.fedges[ifo]))
        logger.info("%s unique ifo layouts", len(self.edge_unique))

    def setup_antenna(self, earth_rotation, mode, fedges):
        # Calculate the times to evaluate fp/fc
        self.earth_rotation = earth_rotation
        # the fiducial tc is in the frame tc is sampled in
        fid_tc = self.fid_params["tc"]
        if self.tc_ref_frame != "geocentric":
            fid_tc = self.geocentric_tc(
                fid_tc, self.fid_params["ra"], self.fid_params["dec"]
            )
        if earth_rotation is not False:
            logger.info("Enabling frequency-dependent earth rotation")
            from pycbc.waveform.spa_tmplt import spa_length_in_time

            times = spa_length_in_time(
                phase_order=-1,
                mass1=self.fid_params["mass1"],
                mass2=self.fid_params["mass2"],
                f_lower=numpy.array(fedges) / mode * 2.0,
            )
            atimes = fid_tc - times
            self.lik = likelihood_parts_v
            self.mlik = likelihood_parts_multi_v
        else:
            atimes = fid_tc
            if self.still_needs_det_response:
                self.lik = likelihood_parts_det
                self.mlik = likelihood_parts_det_multi
            else:
                self.lik = likelihood_parts
                self.mlik = likelihood_parts_multi
        return atimes

    @property
    def likelihood_function(self):
        self.lformat = None
        if self.marginalize_vector_params:
            p = self.current_params

            vmarg = {
                k for k in self.marginalize_vector_params if not numpy.isscalar(p[k])
            }

            if self.earth_rotation:
                if {"tc", "polarization"}.issubset(vmarg):
                    self.lformat = "earth_time_pol"
                    return likelihood_parts_v_pol_time
                if {"polarization"}.issubset(vmarg):
                    self.lformat = "earth_pol"
                    return likelihood_parts_v_pol
                if {"tc"}.issubset(vmarg):
                    self.lformat = "earth_time"
                    return likelihood_parts_v_time
            elif {"ra", "dec", "tc"}.issubset(vmarg) or {"tc", "polarization"}.issubset(
                vmarg
            ):
                return likelihood_parts_vector
            elif {"tc"}.issubset(vmarg):
                return likelihood_parts_vectort
            elif {"polarization"}.issubset(vmarg):
                return likelihood_parts_vectorp

        return self.lik

    def summary_product(self, h1, h2, bins, ifo):
        """Calculate the summary values for the inner product <h1|h2>"""
        # calculate coefficients
        h12 = numpy.conjugate(h1) * h2 / self.psds[ifo]

        # constant terms
        a0 = numpy.array([4.0 * self.df[ifo] * h12[lo:hi].sum() for lo, hi in bins])

        # linear terms
        a1 = numpy.array(
            [
                4.0
                / (hi - lo)
                * (h12[lo:hi] * (self.f[ifo][lo:hi] - self.f[ifo][lo])).sum()
                for lo, hi in bins
            ]
        )

        return a0, a1

    def get_waveforms(self, params):
        """Get the waveform polarizations for each ifo"""
        if self.still_needs_det_response:
            wfs = {}
            for ifo in self.data:
                wfs.update(
                    get_fd_det_waveform_sequence(
                        ifos=ifo, sample_points=self.fedges[ifo], **params
                    )
                )
                if self.recalibration:
                    wfs[ifo] = self.recalibration[ifo].map_to_adjust(
                        wfs[ifo], frequencies=self.fedges[ifo], **params
                    )
            return wfs

        wfs = []
        for edge in self.edge_unique:
            hp, hc = get_fd_waveform_sequence(sample_points=edge, **params)
            hp = hp.numpy()
            hc = hc.numpy()
            wfs.append((hp, hc))
        wf_ret = {ifo: wfs[self.ifo_map[ifo]] for ifo in self.data}

        if self.recalibration:
            # the correction differs by detector, so it cannot be shared
            # between detectors the way the waveform itself is; both
            # polarizations go through together, on one correction
            wf_ret = {
                ifo: self.recalibration[ifo].map_to_adjust(
                    pols, frequencies=self.fedges[ifo], **params
                )
                for ifo, pols in wf_ret.items()
            }

        self.wf_ret = wf_ret
        return wf_ret

    @property
    def multi_signal_support(self):
        """
        The list of classes that this model supports in a multi-signal
        likelihood
        """
        # Check if this model *can* be included in a multi-signal model.
        # All marginalizations must currently be disabled to work!
        if (
            self.marginalize_vector_params
            or self.marginalize_distance
            or self.marginalize_phase
        ):
            logger.info(
                "Cannot use single template model inside of"
                "multi_signal if marginalizations are enabled"
            )
        return [type(self)]

    def calculate_hihjs(self, models):
        """Pre-calculate the hihj inner products on a grid"""
        self.hihj = {}
        for m1, m2 in itertools.combinations(models, 2):
            self.hihj[(m1, m2)] = {}
            for ifo in self.data:
                h1 = m1.h00[ifo]
                h2 = m2.h00[ifo]

                # Combine the grids. The two models may have been set up
                # with different numbers of bins, so these have to be
                # concatenated rather than stacked.
                edge = numpy.unique(numpy.concatenate([m1.edges[ifo], m2.edges[ifo]]))

                # Only the band both models analyze can contribute, and
                # neither reference waveform may be zero, as the ratio of
                # signal to reference is what is interpolated.
                edge = edge[
                    (edge >= max(m1.edges[ifo][0], m2.edges[ifo][0]))
                    & (edge <= min(m1.edges[ifo][-1], m2.edges[ifo][-1]))
                ]
                keep = numpy.where((h1[edge] != 0) & (h2[edge] != 0))[0]
                edge = edge[keep]
                fedge = m1.f[ifo][edge]

                # Each model stores its reference waveform without the time
                # shift it applies to its own copy of the data instead, so
                # the shifts have to be put back before the two references
                # are combined; only the difference between them survives.
                # The kernels below pair this summary data with r1 conj(r2),
                # the ratios of each signal to its own reference, so what is
                # summed here is <h2|h1> rather than <h1|h2>: the references
                # go in the opposite order. Only the real part is used, and
                # the two agree there.
                s1 = numpy.exp(-2.0j * numpy.pi * m1.f[ifo] * m1.ta[ifo])
                s2 = numpy.exp(-2.0j * numpy.pi * m2.f[ifo] * m2.ta[ifo])

                bins = numpy.array(
                    [(edge[i], edge[i + 1]) for i in range(len(edge) - 1)]
                )
                a0, a1 = self.summary_product(h2 * s2, h1 * s1, bins, ifo)
                self.hihj[(m1, m2)][ifo] = a0, a1, fedge

    def project_wf_parts(self, parts, ifo, fedge):
        """
        Re-express the current waveform pieces on other frequencies

        The waveform itself oscillates far too quickly to be interpolated,
        but its ratio to the reference waveform does not; that smoothness is
        the assumption relative binning is built on. So it is the ratio that
        is moved onto the requested frequencies here, and the reference
        waveform is replaced by ones. The likelihood kernels divide by the
        reference waveform, so they recover the same ratio either way.
        """
        freqs = self.fedges[ifo]
        if numpy.array_equal(freqs, fedge):
            return parts

        def onto(x):
            if numpy.ndim(x) == 0:
                return x
            if numpy.iscomplexobj(x):
                return numpy.interp(fedge, freqs, numpy.real(x)) + 1.0j * numpy.interp(
                    fedge, freqs, numpy.imag(x)
                )
            return numpy.interp(fedge, freqs, x)

        ones = numpy.ones(len(fedge), dtype=numpy.complex128)
        if self.still_needs_det_response:
            dtc, channel, h00 = parts
            return onto(dtc), onto(channel / h00), ones

        fp, fc, dtc, hp, hc, h00 = parts
        return (onto(fp), onto(fc), onto(dtc), onto(hp / h00), onto(hc / h00), ones)

    def multi_loglikelihood(self, models):
        """Calculate a multi-model (signal) likelihood"""
        models = [self, *models]
        loglr = 0
        # handle sum[<d|h_i> - 0.5 <h_i|h_i>]
        for m in models:
            loglr += m.loglr

        if not hasattr(self, "hihj"):
            self.calculate_hihjs(models)

        if self.still_needs_det_response:
            for m1, m2 in itertools.combinations(models, 2):
                for det in self.data:
                    a0, a1, fedge = self.hihj[(m1, m2)][det]

                    dtc, channel, h00 = m1.project_wf_parts(
                        m1._current_wf_parts[det], det, fedge
                    )
                    dtc2, channel2, h002 = m2.project_wf_parts(
                        m2._current_wf_parts[det], det, fedge
                    )

                    c1c2 = self.mlik(
                        fedge, dtc, channel, h00, dtc2, channel2, h002, a0, a1
                    )
                    loglr += -c1c2.real  # This is -0.5 * re(<h1|h2> + <h2|h1>)
        else:
            # finally add in the lognl term from this model
            for m1, m2 in itertools.combinations(models, 2):
                for det in self.data:
                    a0, a1, fedge = self.hihj[(m1, m2)][det]

                    fp, fc, dtc, hp, hc, h00 = m1.project_wf_parts(
                        m1._current_wf_parts[det], det, fedge
                    )
                    fp2, fc2, dtc2, hp2, hc2, h002 = m2.project_wf_parts(
                        m2._current_wf_parts[det], det, fedge
                    )

                    h1h2 = self.mlik(
                        fedge,
                        fp,
                        fc,
                        dtc,
                        hp,
                        hc,
                        h00,
                        fp2,
                        fc2,
                        dtc2,
                        hp2,
                        hc2,
                        h002,
                        a0,
                        a1,
                    )
                    loglr += -h1h2.real  # This is -0.5 * re(<h1|h2> + <h2|h1>)
        return loglr + self.lognl

    @catch_waveform_error
    def _loglr(self):
        r"""
        Computes the log likelihood ratio,
        or inner product <s|h> and <h|h> if `self.return_sh_hh` is True.

        .. math::

            \log \mathcal{L}(\Theta) = \sum_i
                \left<h_i(\Theta)|d_i\right> -
                \frac{1}{2}\left<h_i(\Theta)|h_i(\Theta)\right>,

        at the current parameter values :math:`\Theta`.

        Returns
        -------
        float
            The value of the log likelihood ratio.
        or
        tuple
            The inner product (<s|h>, <h|h>).

        """
        # get model params
        p = self.current_params
        if self.mode_decomposition:
            return self._loglr_mode_relbin(p)

        wfs = self.get_waveforms(p)
        lik = self.likelihood_function
        norm = 0.0
        filt = 0j
        self._current_wf_parts = {}
        pol_phase = numpy.exp(-2.0j * p["polarization"])

        for ifo in self.data:
            freqs = self.fedges[ifo]
            sdat = self.sdat[ifo]
            h00 = self.h00_sparse[ifo]
            end_time = self.end_time[ifo]
            times = self.antenna_time[ifo]

            # project waveform to detector frame if waveform does not deal
            # with detector response. Otherwise, skip detector response.

            if self.still_needs_det_response:
                dtc = 0.0

                channel = wfs[ifo].numpy()
                filter_i, norm_i = lik(
                    freqs,
                    dtc,
                    channel,
                    h00,
                    sdat["a0"],
                    sdat["a1"],
                    sdat["b0"],
                    sdat["b1"],
                )
                self._current_wf_parts[ifo] = (dtc, channel, h00)
            else:
                hp, hc = wfs[ifo]
                det = self.det[ifo]
                fp, fc, dt = det.antenna_pattern_and_delay(
                    p["ra"], p["dec"], 0.0, times
                )
                tc = self.geocentric_tc(p["tc"], p["ra"], p["dec"])
                dtc = tc + dt - end_time - self.ta[ifo]

                if self.lformat == "earth_pol":
                    filter_i, norm_i = lik(
                        freqs,
                        fp,
                        fc,
                        dtc,
                        pol_phase,
                        hp,
                        hc,
                        h00,
                        sdat["a0"],
                        sdat["a1"],
                        sdat["b0"],
                        sdat["b1"],
                    )
                else:
                    f = (fp + 1.0j * fc) * pol_phase
                    fp = f.real.copy()
                    fc = f.imag.copy()
                    filter_i, norm_i = lik(
                        freqs,
                        fp,
                        fc,
                        dtc,
                        hp,
                        hc,
                        h00,
                        sdat["a0"],
                        sdat["a1"],
                        sdat["b0"],
                        sdat["b1"],
                    )
                    self._current_wf_parts[ifo] = (fp, fc, dtc, hp, hc, h00)

            filt += filter_i
            norm += norm_i

        loglr = self.marginalize_loglr(filt, norm)
        return (filt, norm) if self.return_sh_hh else loglr

    def reconstruct(self, rec=None, seed=None, set_loglr=None):
        """Reconstruct marginalized parameters for standard or 3D RQMC mode."""
        if not (self.mode_decomposition and self.marginalize_extrinsic_rqmc):
            return super().reconstruct(rec=rec, seed=seed, set_loglr=set_loglr)
        if (c := getattr(self, "_last_rqmc_cache", None)) is None:
            _, c = self.extrinsic_marg.marginalize(self.current_params, return_cache=1)
            self._last_rqmc_cache = c
        rng = numpy.random.default_rng(seed)
        d = self.extrinsic_marg.reconstruct_extrinsic(self.current_params, c, rng=rng)
        out = dict(rec or {})
        ks = ("tc", "ra", "dec", "polarization", "inclination", "coa_phase")
        out.update({k: d[k] for k in (*ks, "distance", "loglr") if k in d})
        out["loglikelihood"] = self.lognl + out["loglr"]
        return out

    def eval_3d_marg(
        self,
        params,
        ra,
        dec,
        cos_theta_jn,
        psi_j,
        tc_bounds=None,
        n_tc=7,
        tpk=None,
        sigt=None,
        r2pk=None,
        return_cache=False,
        use_eim=True,
    ):
        """Evaluate deterministic 3D marginalization over (tc, phi_0, d_L)."""
        st = self.prepare_intrinsic(params, use_eim=use_eim)
        return self.extrinsic_marg.eval_3d_marg(
            st,
            ra,
            dec,
            cos_theta_jn,
            psi_j,
            tc_bounds=tc_bounds,
            n_tc=n_tc,
            tpk=tpk,
            sigt=sigt,
            r2pk=r2pk,
            return_cache=return_cache,
        )

    def _loglr_mode_relbin(self, p):
        if self.marginalize_extrinsic_rqmc:
            wc = bool(self.reconstruct_inline or getattr(self, "_keep_rqmc_cache", 0))
            zi = getattr(self, "_current_z_int", None)
            logl, res = self.extrinsic_marg.marginalize(p, z_int=zi, return_cache=wc)
            self._last_rqmc_cache = res if wc else None
            self._current_stats.vess = ve = float(res.vess if wc else res["vess"])
            self._update_vess_stats(ve)
            if self.reconstruct_inline:
                rec = self.extrinsic_marg.reconstruct_extrinsic(
                    p, res, self.marginalize_rng
                )
                for k in self.reconstruct_stats:
                    setattr(self._current_stats, k, rec[k])
            return float(logl)
        ra, dec, pol, tc = (float(p[k]) for k in ("ra", "dec", "polarization", "tc"))
        cn, qn = self.evaluate_harmonics(p, ra, dec, pol, tc)
        if self.marginalize_phase:
            q0 = float(qn[self._max_q_m].real)
            return (
                (cn[2], q0) if self.return_sh_hh else self.marginalize_loglr(cn[2], q0)
            )
        p0 = float(p.get("coa_phase", 0.0)) if self.is_aligned_single_stream else 0.0
        sh, hh = self.sh_hh_at_phase(cn, qn, p0)
        if self.return_sh_hh:
            return sh, hh
        if self.distance_marginalization:
            return self.marginalize_loglr(sh, hh)
        u = self.reference_distance / float(p["distance"])
        return float(u * sh - 0.5 * u * u * hh)

    def _setup_mode_relbin(self, eps, explicit_mp, mcfg):
        t_s0 = time.perf_counter()
        np, ctg, red = numpy, numpy.ascontiguousarray, numpy.add.reduceat
        self.ifos = ifos = tuple(self.data.keys())
        self.det = {i: Detector(i) for i in ifos}
        self.data_epochs = {i: float(self.data[i].epoch) for i in ifos}
        self.end_time = {i: float(self.data[i].end_time) for i in ifos}
        self.reference_distance = dref = float(mcfg["reference_distance"])
        self.prec_version = None if (pv := mcfg["prec_version"]) is None else int(pv)
        self.split_coprec = bool(str_to_bool(mcfg["split_coprec"]))
        self.dt_g = min(float(mcfg["dt_g"]), 0.00025)
        self._last_rqmc_cache = self._current_z_int = self._eim_cal_bounds = None
        self._eim_active = False
        fid, p = self.fid_params, math.pi
        d0 = {"tc": 0.0, "ra": p, "dec": 0.0, "inclination": 0.0, "polarization": p}
        for k, v in (d0 | {"distance": dref}).items():
            fid.setdefault(k, v)
        if hasattr(getattr(self, "prior", None), "bounds"):
            for k, b in self.prior.bounds.items():
                fid.setdefault(k, 0.5 * (float(b[0]) + float(b[1])))
        self.approximant = fid.get("approximant", self.static_params.get("approximant"))
        self.df_full = df = float(next(iter(self.data.values())).delta_f)
        n_full = min(len(d) for d in self.data.values())
        k_lo = max(1, int(min(self.kmin.values())))
        k_hi = min(n_full - 2, int(max(self.kmax.values())))
        f_lo_c, f_hi_c = float(k_lo * df), float(k_hi * df)
        if (k_hi - k_lo + 1) <= 512:
            freqs_sp = ctg(np.arange(k_lo, k_hi + 1) * df, np.float64)
            df_sp = np.full(len(freqs_sp), df, np.float64)
        else:
            freqs_sp = ctg(np.geomspace(f_lo_c, f_hi_c, 512), np.float64)
            df_sp = np.gradient(freqs_sp)
        ks_sp = np.clip(np.rint(freqs_sp / df).astype(np.int64), k_lo, k_hi)
        jm_fid = self._extract_jmodes(freqs_sp, fid)
        p_fid = np.sum(abs(jm_fid.h_pos) ** 2 + abs(jm_fid.h_neg_conj) ** 2, 0)

        def _inv_psd(ifo, ks):
            pa = np.asarray(self.psds[ifo].data, np.float64)[ks]
            mk = (ks >= self.kmin[ifo]) & (ks <= self.kmax[ifo]) & (pa > 0)
            return np.where(mk & np.isfinite(pa), 1.0 / np.where(mk, pa, 1.0), 0.0)

        inv_p_sp = sum(_inv_psd(i, ks_sp) for i in self.ifos)
        snr2_d = p_fid * inv_p_sp * df_sp
        if (tot_s2 := float(np.sum(snr2_d))) > 0.0:
            ic = int(np.searchsorted(np.cumsum(snr2_d) / tot_s2, 1 - 1e-5))
            fc = float(freqs_sp[min(ic, len(freqs_sp) - 1)])
            fm = min(f_hi_c, max(1.18 * fc, fc + 35.0, f_lo_c + 20.0))
            k_hi = min(k_hi, max(k_lo + 4, math.floor(fm / df)))
        nf = k_hi - k_lo + 1
        ks_act = np.arange(k_lo, k_hi + 1, dtype=np.int64)
        freqs_act = ctg(ks_act * df, np.float64)
        m_act = freqs_sp <= float(freqs_act[-1]) + 1e-9
        snr2_act = snr2_d[m_act]
        s2_t, fg = float(np.sum(snr2_act)), float(np.sqrt(freqs_act[0] * freqs_act[-1]))
        self._f_het = (
            float(np.sum(freqs_sp[m_act] * snr2_act) / s2_t) if s2_t > 0 else fg
        )
        ckw = dict(fid, approximant=self.approximant)
        if self.prec_version is not None:
            ckw["phenomx_prec_version"] = self.prec_version
        carriers_act, c_modes = get_smooth_mode_carriers(freqs_act, ckw)
        self.n_carriers = carriers_act.shape[0]
        self.all_modes, al = jm_fid.modes, jm_fid.is_aligned_single_stream
        self.is_aligned_single_stream = al
        w_sp = (inv_p_sp * df_sp)[m_act]
        p_pos = np.sum(np.abs(jm_fid.h_pos[:, m_act]) ** 2 * w_sp, axis=1)
        p_neg = np.sum(np.abs(jm_fid.h_neg_conj[:, m_act]) ** 2 * w_sp, axis=1)
        if bool(str_to_bool(mcfg["prune_modes"])):
            ps, pt = float(mcfg["prune_snr"]), float(mcfg["prune_tol_nats"])
            thr = max(1e-8, pt / (2.0 * ps * ps))
            pm0 = 0.0 if al else float(np.max(p_neg))
            pmax = max(float(np.max(p_pos)), pm0, 1e-300)
            kp = (p_pos / pmax) >= thr
            kp[int(np.argmax(p_pos))] |= not np.any(kp)
            kn = np.zeros_like(kp) if al else ((p_neg / pmax) >= thr)
        else:
            kp = np.ones(len(self.all_modes), dtype=bool)
            kn = np.zeros_like(kp) if al else kp.copy()
        cm, nc1 = {lm: i for i, lm in enumerate(c_modes)}, max(0, self.n_carriers - 1)
        ci0, am0 = jm_fid.coprec_indices, self.all_modes

        def _ch(ia):
            if ci0 is not None:
                return [int(ci0[i]) for i in ia]
            if self.n_carriers <= 1:
                return [0] * len(ia)
            return [cm.get(am0[i], min(nc1, max(0, am0[i][0] - 2))) for i in ia]

        ip, in_ = np.where(kp)[0], np.where(kn)[0]
        cp0, cn0 = _ch(ip), _ch(in_)
        op, on = np.argsort(cp0, kind="stable"), np.argsort(cn0, kind="stable")
        self._pos_idx, self._neg_idx = ip[op], in_[on]
        self._pos_modes = tuple(am0[i] for i in self._pos_idx)
        self._neg_modes = tuple(am0[i] for i in self._neg_idx)
        ch_p, ch_n = [cp0[i] for i in op], [cn0[i] for i in on]
        self.n_pos_streams, self.n_neg_streams = np_s, nn_s = len(ip), len(in_)
        self.active_modes = tuple(dict.fromkeys(self._pos_modes + self._neg_modes))
        self.active_mode_indices = self._pos_idx
        self.n_active_modes, self.n_streams = len(self.active_modes), np_s + nn_s
        if self.marginalize_phase and (not al or np_s > 1):
            if explicit_mp:
                raise ValueError("marginalize_phase=True invalid for HM/precessing")
            self.marginalize_phase = False
        max_m = max((abs(em) for _, em in self.active_modes), default=2)
        eps = (0.16 if max_m <= 2 else (0.24 / max_m)) if eps is None else eps
        fa, fb, mdf = float(freqs_act[0]), float(freqs_act[-1]), mcfg["max_bin_df"]
        edge_lo = setup_bins(freqs_act, fa, fb, 1.0, eps, max_bin_df=mdf)
        self.n_bins, self.f_edges = len(edge_lo) - 1, ctg(freqs_act[edge_lo], float)
        self.f_mid = ctg(0.5 * (self.f_edges[:-1] + self.f_edges[1:]))
        self.df_bins = ctg(self.f_edges[1:] - self.f_edges[:-1])
        fe, b_sl, b_fh, e0, w_sub = self.f_edges, [], [], 0, 0.25 / self.dt_g
        while e0 < len(fe):
            e1 = e0 + 1
            while e1 < len(fe) and fe[e1] - fe[e0] <= w_sub:
                e1 += 1
            b_sl.append(slice(e0, e1))
            b_fh.append(0.5 * (float(fe[e0]) + float(fe[e1 - 1])))
            e0 = e1
        self._band_sl, self._band_fhet = tuple(b_sl), ctg(b_fh, np.float64)
        self.bin_edges_c = bin_ec = ctg(np.append(edge_lo[:-1], nf), np.int64)
        self.inv_carriers_edges = 1.0 / ctg(carriers_act[:, edge_lo])
        self.stream_carrier = ctg(ch_p + ch_n, np.int64)
        psl, nsl, cgr = [], [], []
        cp_a, cn_a = np.asarray(ch_p), np.asarray(ch_n)
        for c in range(self.n_carriers):
            gp, gn = np.where(cp_a == c)[0], np.where(cn_a == c)[0]
            sp = slice(int(gp[0]), int(gp[-1]) + 1) if len(gp) else None
            sn = slice(np_s + int(gn[0]), np_s + int(gn[-1]) + 1) if len(gn) else None
            psl.append(sp)
            nsl.append(sn)
            if sp or sn:
                cgr.append((c, np.r_[sp or slice(0), sn or slice(0)]))
        self._c_psl, self._c_nsl, self._c_groups = tuple(psl), tuple(nsl), tuple(cgr)
        am, pm, nm = self.active_modes, self._pos_modes, self._neg_modes
        p0 = p_pos[self._pos_idx]
        self._k_dom = pm.index((2, 2)) if (2, 2) in pm else int(np.argmax(p0))
        self._k_dom_n = (np_s + nm.index((2, 2))) if (2, 2) in nm else None
        self._ylm_p = _ylm_m2_mat(pm)
        self._ylm_pm = _ylm_m2_mat([(el, -em) for el, em in pm]) if al else None
        self._ylm_n = _ylm_m2_mat(nm) if (not al and nn_s) else None
        self._rows_p = ctg([em + 4 for _, em in pm], np.int64)
        self._rows_n = self._rows_p if al else ctg([-em + 4 for _, em in nm], np.int64)
        e9 = np.eye(9, dtype=np.complex128)
        self._sc_p = e9[self._rows_p]
        self._sc_n = e9[self._rows_n] if (al or nn_s) else None
        self._max_q_m = 8 if (not al and any(el == 4 for el, _ in am)) else 4
        ppk, pnk, nc = p0, p_neg[self._neg_idx], self.n_carriers
        pk_all = np.argsort(ppk if (al or not nn_s) else np.r_[ppk, pnk])
        self._pk_idx = pk = pk_all[-min(8, np_s + nn_s) :]
        pkc = self.stream_carrier[pk]
        gs = ((c, np.where(pkc == c)[0]) for c in range(nc))
        self._pk_groups = tuple((c, m, pk[m]) for c, m in gs if len(m))
        me = self.marginalized_extrinsic_priors
        tc_p = me.get("tc")
        tc_b = tuple(map(float, tc_p.bounds["tc"])) if hasattr(tc_p, "bounds") else None
        tc_hw0 = float(mcfg["tc_half_width"])
        tc_d = float(fid["tc"] if tc_b is None else 0.5 * (tc_b[0] + tc_b[1]))
        tc_c = tc_d if mcfg["tc_center"] is None else float(mcfg["tc_center"])
        tc_hw = max(tc_hw0, 0.5 * (tc_b[1] - tc_b[0]) + 0.01 if tc_b else tc_hw0)
        tc_b, thw = tc_b or (tc_c - tc_hw0, tc_c + tc_hw0), float(tc_hw) + 0.055
        self.t_rel_min = float(tc_c) - thw - max(self.data_epochs.values())
        trm = float(tc_c) + thw - min(self.data_epochs.values())
        self.n_t = math.ceil((trm - self.t_rel_min) / self.dt_g) + 1
        nc, n_ifo = self.n_carriers, len(self.ifos)
        self._w_ab, wd_list = {}, []
        b0, b1, b2 = (np.empty((n_ifo, nc, nc, self.n_bins), complex) for _ in range(3))
        off = freqs_act - np.repeat(self.f_mid, np.diff(bin_ec))
        off2, rstarts = off * off, bin_ec[:-1]
        c_r0 = carriers_act[:, None] * np.conj(carriers_act[None])
        for di, i in enumerate(self.ifos):
            inv_sn = 4.0 * df * _inv_psd(i, ks_act)
            da = np.asarray(self.data[i].data, np.complex128)[k_lo : k_hi + 1]
            wd_list.append((np.conj(da) * inv_sn)[None] * carriers_act)
            pr = c_r0 * inv_sn[None, None, :]
            b0[di] = red(pr, rstarts, axis=2)
            b1[di] = red(pr * off[None, None], rstarts, axis=2)
            b2[di] = red(pr * off2[None, None], rstarts, axis=2)
        self._b0_all, self._b1_all, self._b2_all = b0, b1, b2
        wda = ctg(np.concatenate(wd_list, 0))
        sa = (freqs_act, wda, self.bin_edges_c, self.f_mid, self.df_bins)
        wab_all = summary_time_grid_c(*sa, self.t_rel_min, self.dt_g, self.n_t)
        for di, i in enumerate(self.ifos):
            self._w_ab[i] = wab_all[di * nc : (di + 1) * nc]
        cd, n_e = int(self.stream_carrier[self._k_dom]), len(self.f_edges)
        b0d = np.maximum(b0[:, cd, cd].real, 0)
        cdf = np.r_[0.0, np.cumsum(np.sqrt(np.maximum(b0d.sum(0), 1e-30)))]
        qs = np.searchsorted(cdf / max(cdf[-1], 1e-30), np.linspace(0, 1, 96))
        t0_i = np.arange(n_e) if n_e <= 96 else np.unique(np.r_[0, qs, n_e - 1])
        self._t0_idx, self._f_t0 = t0_i, ctg(self.f_edges[t0_i], np.float64)
        self._inv_c_t0 = ctg(self.inv_carriers_edges[cd, t0_i], np.complex128)
        pe = np.eye(len(t0_i), dtype=complex)
        if 1 < len(t0_i) < n_e:
            fk = self._f_t0
            ih = np.clip(np.searchsorted(fk, self.f_edges, "right"), 1, len(t0_i) - 1)
            dfk = np.maximum(fk[ih] - fk[ih - 1], 1e-30)
            tf = np.clip((self.f_edges - fk[ih - 1]) / dfk, 0.0, 1.0)
            pe = np.zeros((n_e, len(t0_i)), complex)
            pe[np.arange(n_e), ih - 1], pe[np.arange(n_e), ih] = 1.0 - tf, tf
        self._w_t0 = ctg(np.stack([self._w_ab[i][cd] @ pe for i in self.ifos], 0))
        pem = 0.5 * (pe[:-1].real + pe[1:].real)
        self._b_t0 = ctg(np.stack([r @ pem for r in b0d], 0))
        tlo, thi = tc_b[0] - 0.04 - max(self.data_epochs.values()), tc_b[1] + 0.04
        thi -= min(self.data_epochs.values())
        glo = max(0, math.floor((tlo - self.t_rel_min) / self.dt_g))
        ghi = min(self.n_t - 1, math.ceil((thi - self.t_rel_min) / self.dt_g))
        self._t0_sl = slice(glo, ghi + 1, max(1, int(round(0.0005 / self.dt_g))))
        if self.marginalize_extrinsic_rqmc:
            from .extrinsic_rqmc import JointExtrinsicMarginalizer as JointMarg

            mp = self.marginalize_phase
            kw_rq = dict(self.extrinsic_rqmc_opts, marginalize_phase=mp)
            for k in ("dist_bounds", "dist_locs", "dist_density"):
                if (v := getattr(self, k, None)) is not None:
                    kw_rq["d_bounds" if k == "dist_bounds" else k] = v
            dp = getattr(self, "dist_prior", None) or me.get("distance")
            self.extrinsic_marg = JointMarg(self, tc_b, dist_prior=dp, **kw_rq)
        self._setup_time_s = float(time.perf_counter() - t_s0)

    def _extract_jmodes(self, freqs, params):
        kw = dict(self.static_params, **params)
        kw["approximant"], kw["distance"] = self.approximant, self.reference_distance
        kw["sample_points"], kw["split_coprec"] = freqs, self.split_coprec
        if self.prec_version is not None:
            kw["phenomx_prec_version"] = self.prec_version
        return get_fd_waveform_mode_sequence(**kw)

    def clear_eim_roq(self):
        """Disable event-local EIM-ROQ acceleration and clear cached operators."""
        self._eim_active = False
        self._eim_idx = self._f_eim = self._inv_carriers_eim = None
        self._w_roq = self._w_pk = self._b_roq = self._eim_cal_bounds = None

    def build_eim_roq(self, calibration_params, max_rank=48, ridge_rel=1e-12, tol=1e-5):
        """Calibrate event-local mode-space EIM-ROQ from intrinsic snapshots."""
        np, ctg = numpy, numpy.ascontiguousarray
        if not self.mode_decomposition or not calibration_params:
            return self.clear_eim_roq()
        snaps = []
        for p in calibration_params:
            re = self.prepare_intrinsic(p, False, False).r_edges
            if np.all(np.isfinite(re)) and float(np.max(np.abs(re))) > 0.0:
                snaps.append(re)
        if len(snaps) < 2:
            return self.clear_eim_roq()
        snaps, n_e = np.stack(snaps, 0), len(self.f_edges)
        b0_c = np.sum(np.real(np.diagonal(self._b0_all, axis1=1, axis2=2)), 0).T
        w_c = np.zeros((self.n_carriers, n_e), float)
        w_c[:, :-1] += 0.5 * b0_c
        w_c[:, 1:] += 0.5 * b0_c
        wf = np.sqrt(np.maximum(w_c.sum(0), 1e-6 * w_c.max()))
        _, sv, vh = np.linalg.svd(snaps.reshape(-1, n_e) * wf[None], False)
        rt = int(np.sum(sv >= float(tol) * max(float(sv[0]), 1e-30)))
        cap = max(12, snaps.shape[0] * snaps.shape[1] - 4)
        rank = min(int(max_rank), n_e, len(sv), cap, max(min(12, n_e, len(sv)), rt))
        idx = ctg(np.sort(scipy_qr(vh[:rank], pivoting=True)[2][:rank]), np.int64)
        self._eim_idx, self._f_eim = idx, ctg(self.f_edges[idx], np.float64)
        self._inv_carriers_eim = ctg(self.inv_carriers_edges[:, idx], np.complex128)
        ci, bs, eye_r = self.stream_carrier, self._band_sl, np.eye(rank, dtype=complex)
        nc, n_ifo = self.n_carriers, len(self.ifos)
        w_roq, w_pk = ({i: [None] * nc for i in self.ifos} for _ in range(2))
        t0_c, t1_c, inv_df = {}, {}, 1.0 / self.df_bins[None]
        for c, _ in self._c_groups:
            wc = np.sqrt(np.maximum(w_c[c], 1e-6 * np.max(w_c[c])))
            sc_w = snaps[:, ci == c, :].reshape(-1, n_e) * wc[None]
            sc_i = sc_w[:, idx]
            gram = sc_i.conj().T @ sc_i
            gram += (ridge_rel * float(np.trace(gram).real) / rank) * eye_r
            sol = np.linalg.solve(gram, sc_i.conj().T @ sc_w)
            tc = (wc[idx, None] * sol) / wc[None]
            t0_c[c] = 0.5 * (tc[:, :-1] + tc[:, 1:])
            t1_c[c] = (tc[:, 1:] - tc[:, :-1]) * inv_df
            tct = ctg(tc.T, np.complex128)
            for i in self.ifos:
                wa = self._w_ab[i][c]
                wb = np.stack([wa[:, s].astype(complex) @ tct[s] for s in bs], 0)
                w_roq[i][c] = ctg(wb, np.complex128)
                w_pk[i][c] = wb[0] if len(bs) == 1 else ctg(np.sum(wb, 0), complex)
        b_roq = np.zeros((n_ifo, nc, nc, rank, rank), np.complex128)
        b0, b1, b2, acs = self._b0_all, self._b1_all, self._b2_all, list(t0_c)
        for ia, c1 in enumerate(acs):
            a0, a1 = t0_c[c1], t1_c[c1]
            for c2 in acs[ia:]:
                b0h, b1h = t0_c[c2].conj().T, t1_c[c2].conj().T
                v0, v1, v2 = (b[:, c1, c2, None] for b in (b0, b1, b2))
                blk = (a0 * v0 + a1 * v1) @ b0h + (a0 * v1 + a1 * v2) @ b1h
                b_roq[:, c1, c2] = blk
                if c1 != c2:
                    b_roq[:, c2, c1] = blk.conj().swapaxes(-1, -2)
        cb = {}
        for k, v0 in calibration_params[0].items():
            if isinstance(v0, (int, float, np.number)) and not isinstance(v0, bool):
                vs = [float(p[k]) for p in calibration_params if k in p]
                lo, hi = min(vs), max(vs)
                pad = 0.25 * (hi - lo) + 1e-6 * max(1.0, 0.5 * (abs(lo) + abs(hi)))
                cb[k] = (lo - pad, hi + pad)
        self._w_roq, self._w_pk, self._b_roq = w_roq, w_pk, b_roq
        self._eim_cal_bounds, self._eim_active = cb, True
        return True

    def eval_extrinsic_marg(
        self,
        params,
        z_int=None,
        return_cache=False,
        use_eim=True,
        fixed_u=None,
        fixed_cos_theta_jn=None,
        state=None,
        n_rqmc=None,
    ):
        """Evaluate joint 7D (or 6D at fixed cos_theta_jn) extrinsic marginalization."""
        if not (self.mode_decomposition and self.marginalize_extrinsic_rqmc):
            raise RuntimeError("eval_extrinsic_marg requires mode_decomposition + rqmc")
        was, self._eim_active = self._eim_active, bool(use_eim and self._eim_active)
        try:
            return self.extrinsic_marg.marginalize(
                params,
                z_int=z_int,
                return_cache=return_cache,
                fixed_u=fixed_u,
                fixed_cos_theta_jn=fixed_cos_theta_jn,
                state=state,
                n_rqmc=n_rqmc,
            )
        finally:
            self._eim_active = was

    def eval_tier0_loglr(self, params, n_pts=40):
        """Fast <=48-pt (2, 2) screening loglr reusing _w_t0 & _b_t0 for RR."""
        if not self.mode_decomposition:
            prev = self._current_params
            self._current_params = {**self.static_params, **params}
            try:
                return float(self._loglr())
            finally:
                self._current_params = prev
        np, jm = numpy, self._extract_jmodes(self._f_t0, params)
        kd, kn, inv_c = self._k_dom, self._k_dom_n, self._inv_c_t0
        st0 = [jm.h_pos[self._pos_idx[kd]] * inv_c]
        if kn is not None and not self.is_aligned_single_stream:
            st0.append(jm.h_neg_conj[self._neg_idx[kn - self.n_pos_streams]] * inv_c)
        r_mat = np.stack(st0, 1)
        z2 = np.max(np.abs(self._w_t0[:, self._t0_sl] @ r_mat) ** 2, axis=1)
        dk = np.sum((np.abs(r_mat) ** 2)[None] * self._b_t0[..., None], axis=1)
        dks = np.where(np.isfinite(dk) & (dk > 1e-30), dk, 1e-30)
        rho2 = (1.0 if self.is_aligned_single_stream else 0.5) * float(np.sum(z2 / dks))
        return float(0.5 * rho2 - 4.0 * math.log(max(math.sqrt(max(rho2, 0.0)), 1.0)))

    def _ensure_m_stack(self, state):
        if state.m_stack is None:
            np, is_eim = numpy, state.r0 is None
            k_s, cg = state.r_edges.shape[0], self._c_groups
            m = np.empty((len(self.ifos), k_s, k_s), np.complex128)
            re, r0, r1 = state.r_edges, state.r0, state.r1
            grp = [
                (c, re[s], np.conj(re[s].T), s) if is_eim else (c, r0[s], r1[s], s)
                for c, s in cg
            ]
            b0, b1, b2 = self._b0_all, self._b1_all, self._b2_all
            for i, (c1, ga, g1a, sa) in enumerate(grp):
                for j in range(i, len(grp)):
                    c2, gb, g1b, sb = grp[j]
                    if is_eim:
                        blk = (ga[None] @ self._b_roq[:, c1, c2]) @ g1b[None]
                    else:
                        v0, v1, v2 = (b[:, c1, c2, None] for b in (b0, b1, b2))
                        blk = (ga[None] * v0 + g1a[None] * v1) @ np.conj(gb.T)
                        blk += (ga[None] * v1 + g1a[None] * v2) @ np.conj(g1b.T)
                    m[:, sa[:, None], sb[None, :]] = blk
                    if i != j:
                        m[:, sb[:, None], sa[None, :]] = np.conj(blk.swapaxes(-1, -2))
            di = np.arange(k_s)
            m[:, di, di] = np.maximum(m[:, di, di].real, 0.0)
            state.m_stack = m
        return state.m_stack

    def prepare_intrinsic(self, params, compute_m=True, use_eim=True):
        """Evaluate J-frame modes on bin edges/EIM knots and factor overlaps M_d."""
        np, ctg = numpy, numpy.ascontiguousarray
        eim = bool(use_eim and self._eim_active)
        if eim and (cb := self._eim_cal_bounds):
            eim = all(cb[k][0] <= params[k] <= cb[k][1] for k in cb if k in params)
        jm = self._extract_jmodes(self._f_eim if eim else self.f_edges, params)
        al, ci = self.is_aligned_single_stream, self.stream_carrier
        hp, hn = jm.h_pos[self._pos_idx], jm.h_neg_conj[self._neg_idx]
        raw = hp if (al or not self.n_neg_streams) else np.vstack((hp, hn))
        invc = self._inv_carriers_eim if eim else self.inv_carriers_edges
        r_e = ctg(raw * invc[ci], np.complex128)
        r0 = r1 = None
        if not eim:
            r0 = ctg(0.5 * (r_e[:, :-1] + r_e[:, 1:]), np.complex128)
            r1 = ctg((r_e[:, 1:] - r_e[:, :-1]) / self.df_bins[None], np.complex128)
        st = IntrinsicModeState(jm, r_e, r0, r1, None, al)
        return (self._ensure_m_stack(st), st)[1] if compute_m else st

    def dominant_snr_peaks(self, state, t_lo, t_hi):
        """Stride-4 (2, 2) SNR^2 scan + fast top-8 coherent zoom around peak."""
        ms, np, is_eim = self._ensure_m_stack(state), numpy, state.r0 is None
        re = state.r_edges if is_eim else state.r_edges.astype(np.complex64)
        glo = max(0, math.floor((t_lo - self.t_rel_min) / self.dt_g))
        ghi = min(self.n_t - 1, math.ceil((t_hi - self.t_rel_min) / self.dt_g))
        kd, kn, cd = self._k_dom, self._k_dom_n, int(self.stream_carrier[self._k_dom])
        al, npk = state.is_aligned_single_stream, len(self._pk_idx)
        hm, eye_pk = ((not al) or self.n_pos_streams > 1) and npk > 1, np.eye(npk)
        pk, tpk, sigt, r2p = self._pk_idx, {}, {}, {}
        for di, ifo in enumerate(self.ifos):
            ab = self._w_pk[ifo] if is_eim else self._w_ab[ifo]
            dk = max(float(ms[di, kd, kd].real), 1e-30)
            dn = 1.0 if kn is None else max(float(ms[di, kn, kn].real), 1e-30)

            def _p22(sl, ab=ab, dk=dk, dn=dn):
                zp = ab[cd][sl] @ re[kd]
                s2 = np.real(zp * np.conj(zp)).astype(float) / dk
                if kn is None:
                    return s2
                zn = ab[cd][sl] @ re[kn]
                return np.maximum(s2, np.real(zn * np.conj(zn)).astype(float) / dn)

            gpk = glo + 4 * int(np.argmax(_p22(slice(glo, ghi + 1, 4))))
            z0, z1 = max(glo, gpk - 24), min(ghi + 1, gpk + 25)
            s_z = s22 = _p22(slice(z0, z1))
            if hm:
                zm = np.empty((z1 - z0, npk), np.complex128)
                for c, loc_i, glb_i in self._pk_groups:
                    zm[:, loc_i] = ab[c][z0:z1] @ re[glb_i].T
                mp = ms[di][np.ix_(pk, pk)].astype(np.complex128)
                reg = max(1e-4 * float(np.max(np.real(np.diag(mp)))), 1e-30)
                y = np.linalg.solve(mp + reg * eye_pk, zm.T)
                s_hm = np.real(np.sum(zm.conj() * y.T, axis=1)) - 2.0 * (npk - 1)
                if float(np.max(s_hm)) > float(np.max(s22)) + 6.0:
                    s_z = s_hm
            ip, ip2 = int(np.argmax(s_z)), int(np.argmax(s22))
            tp = self.t_rel_min + (z0 + ip) * self.dt_g
            r2 = max(float(s_z[ip]), 0.5)
            if 0 < ip < len(s_z) - 1:
                ym, y0, yp = float(s_z[ip - 1]), float(s_z[ip]), float(s_z[ip + 1])
                if (d2 := ym - 2.0 * y0 + yp) < -1e-12:
                    tp += max(-0.5, min(0.5, 0.5 * (ym - yp) / d2)) * self.dt_g
                    r2 = max(r2, y0 - 0.125 * ((ym - yp) ** 2) / d2)
            stc = 0.005
            if 0 < ip2 < len(s22) - 1:
                d2w = float(s22[ip2 - 1] - 2.0 * s22[ip2] + s22[ip2 + 1])
                if (curv := max(-d2w / (self.dt_g * self.dt_g), 0.0)) > 1e-6:
                    stc = 1.0 / math.sqrt(max(0.5 * curv, 1e-6))
            sigt[ifo], tpk[ifo], r2p[ifo] = min(0.015, max(3e-5, stc)), tp, r2
        return tpk, sigt, r2p

    def eval_z_at_times(self, state, t_rel_by_ifo, streams=None):
        """Evaluate shifted z_{d, k}(t) via Cython + BLAS (exact or EIM-ROQ)."""
        np, ctg, is_eim = numpy, numpy.ascontiguousarray, state.r0 is None
        t0 = np.asarray(t_rel_by_ifo[self.ifos[0]], float)
        use64 = t0.size > 8 and not is_eim
        dt_b = np.complex64 if use64 else np.complex128
        out_sh, b_mats = (*t0.shape, self.n_streams), []
        for sp, sn in zip(self._c_psl, self._c_nsl, strict=True):
            if sp is not None or sn is not None:
                rp = None if sp is None else state.r_edges[sp]
                rn = None if sn is None else state.r_edges[sn]
                rm = rp if rn is None else (rn if rp is None else np.vstack((rp, rn)))
                b_mats.append(ctg(rm.T, dt_b))
        z_out = np.empty((len(self.ifos), *out_sh), complex)
        st_off = np.arange(16, dtype=np.int64)[None]
        for di, ifo in enumerate(self.ifos):
            ta1 = ctg(np.asarray(t_rel_by_ifo[ifo], float).ravel(), float)
            wa = self._w_roq[ifo] if is_eim else self._w_ab[ifo]
            if self.n_t >= 16:
                gp = np.clip((ta1 - self.t_rel_min) / self.dt_g, 0.0, self.n_t - 1.0)
                g0 = np.clip(np.floor(gp).astype(np.int64) - 7, 0, self.n_t - 16)
                u_frac = ctg(gp - g0, float)
                glo, ghi = int(np.min(g0)), int(np.max(g0)) + 15
                cols = g0[:, None] + st_off
                if ghi - glo < 2 * len(ta1) + 32:
                    gsl, st_cols = slice(glo, ghi + 1), ctg(cols - glo, np.int64)
                else:
                    gsl, inv = np.unique(cols, return_inverse=True)
                    st_cols = ctg(inv.reshape(len(ta1), 16), np.int64)
            else:
                ir = np.rint((ta1 - self.t_rel_min) / self.dt_g).astype(np.int64)
                gsl = np.clip(ir, 0, max(0, self.n_t - 1))
            bi = 0
            for c, (sp, sn) in enumerate(zip(self._c_psl, self._c_nsl, strict=True)):
                if sp is None and sn is None:
                    continue
                bm = b_mats[bi]
                if self.n_t >= 16:
                    if is_eim:
                        za = ctg(wa[c][:, gsl] @ bm, complex)
                    else:
                        wag = wa[c, gsl] if use64 else wa[c, gsl].astype(complex)
                        bsl = [wag[:, s] @ bm[s] for s in self._band_sl]
                        za = ctg(np.stack(bsl, 0), complex)
                    res = z_lagrange6_c(za, st_cols, u_frac, self.dt_g, self._band_fhet)
                elif is_eim:
                    res = (np.sum(wa[c][:, gsl], 0) @ bm).astype(np.complex128)
                else:
                    wag = wa[c, gsl] if use64 else wa[c, gsl].astype(complex)
                    res = (wag @ bm).astype(np.complex128)
                res, bi = res.reshape(*out_sh[:-1], -1), bi + 1
                kc = 0 if sp is None else (sp.stop - sp.start)
                if sp is not None:
                    z_out[di, ..., sp] = res[..., :kc]
                if sn is not None:
                    z_out[di, ..., sn] = res[..., kc:]
        return z_out if streams is None else ctg(z_out[..., streams])

    def harmonics_from_z(self, state, th, wt, z_all, compute_q=True):
        """Combine (z_all, wt, theta_jn) into (cp, cn, q0, qpn, qnp) harmonics."""
        np, al, ctg = numpy, state.is_aligned_single_stream, numpy.ascontiguousarray
        m_pts = z_all.shape[1]
        np_s, nn_s = self.n_pos_streams, self.n_neg_streams
        pm = self._pos_modes
        yp_a = _ylm_m2_eval(self._ylm_p, th)
        zp = np.einsum("dm,dmtr->mtr", wt, z_all[:, :, :, :np_s])
        zr = z_all if al else z_all[:, :, :, np_s:]
        zn = np.einsum("dm,dmtr->mtr", np.conj(wt), zr) if (al or nn_s) else None
        if al:
            y_p = _ylm_m2_eval(self._ylm_pm, th)
            s_l = np.array([(-1) ** el for el, _ in pm], float)[None]
            y_n = s_l * np.conj(yp_a)
        else:
            y_p = yp_a
            y_n = np.conj(_ylm_m2_eval(self._ylm_n, th)) if nn_s else None
        ap = (y_p[:, None, :] * zp) @ self._sc_p
        an = (
            ((y_n[:, None, :] * zn) @ self._sc_n) if (al or nn_s) else np.zeros_like(ap)
        )
        ntc = ap.shape[1]
        cp, cn = np.empty((m_pts, ntc, 5), complex), np.empty((m_pts, ntc, 5), complex)
        cp[:, :, 0] = ap[:, :, 4] + np.conj(an[:, :, 4])
        cp[:, :, 1:] = ap[:, :, 3::-1] + np.conj(an[:, :, 5:])
        cn[:, :, 0], cn[:, :, 1:] = 0.0, an[:, :, 3::-1] + np.conj(ap[:, :, 5:])
        if not compute_q:
            return cp, cn, None, None, None
        ms, n_ifo = self._ensure_m_stack(state), len(self.ifos)
        wt2a = ctg(np.real(wt * np.conj(wt)).T, float).astype(complex)
        wt2 = ctg((wt * wt).T, complex)

        def _mm(w, a, r, c):
            return ctg((w @ a.reshape(n_ifo, -1)).reshape(m_pts, r, c), complex)

        mpp = _mm(wt2a, ms[:, :np_s, :np_s], np_s, np_s)
        if al:
            mpn, mnn, rn_q = _mm(wt2, ms, np_s, np_s), mpp, self._rows_p
        elif nn_s:
            mpn = _mm(wt2, ms[:, :np_s, np_s:], np_s, nn_s)
            mnn = _mm(wt2a, ms[:, np_s:, np_s:], nn_s, nn_s)
            rn_q = self._rows_n
        else:
            mpn = np.zeros((m_pts, np_s, 1), complex)
            mnn, rn_q = np.zeros((m_pts, 1, 1), complex), np.zeros(1, np.int64)
        q_in = (mpp, mpn, mnn, ctg(y_p, complex), ctg(y_n, complex))
        return cp, cn, *harmonics_q_c(*q_in, self._rows_p, rn_q, self._max_q_m, al)

    def evaluate_harmonics_tc_grid(self, params, ra, dec, pol, tc_values):
        """Evaluate Fourier harmonics (c_n_grid, q_n) across a grid of tc_values."""
        if not self.mode_decomposition:
            raise RuntimeError("evaluate_harmonics() requires mode_decomposition=True")
        tc_arr = numpy.atleast_1d(numpy.asarray(tc_values, dtype=numpy.float64))
        tc_mid, st = float(numpy.median(tc_arr)), self.prepare_intrinsic(params, False)
        t_rel, wt = {}, numpy.empty((len(self.ifos), 1), numpy.complex128)
        c2z = 0.5 * numpy.exp(2j * st.jmodes.zeta_pol)
        for k, i in enumerate(self.ifos):
            td = float(self.det[i].time_delay_from_earth_center(ra, dec, tc_mid))
            t_rel[i] = tc_arr + td - self.data_epochs[i]
            wt[k, 0] = c2z * complex(*self.det[i].antenna_pattern(ra, dec, pol, tc_mid))
        z_all = self.eval_z_at_times(st, t_rel)[:, None, :, :]
        th = numpy.array([st.jmodes.theta_jn])
        cp, cn, q0, qpn, qnp = self.harmonics_from_z(st, th, wt, z_all)
        return cp[0] + cn[0], q0[0] + qpn[0] + qnp[0]

    def evaluate_harmonics(self, params, ra, dec, pol, tc):
        """Evaluate J-frame modes and return single-point harmonics (c_n, q_n)."""
        cn_g, q_n = self.evaluate_harmonics_tc_grid(params, ra, dec, pol, [tc])
        return cn_g[0], q_n

    def sh_hh_at_phase(self, c_n, q_n, phi0):
        """Evaluate exact (sh, hh) at orbital phase phi0 from (c_n, q_n)."""
        nc, mq = numpy.arange(len(c_n), dtype=float), (len(q_n) - 1) // 2
        nq = numpy.arange(-mq, mq + 1, dtype=float)
        sh = float(numpy.real(numpy.sum(c_n * numpy.exp(-1j * nc * phi0))))
        return sh, float(numpy.real(numpy.sum(q_n * numpy.exp(-1j * nq * phi0))))

    def _nowaveform_handler(self):
        """
        Returns -inf for loglr if no waveform generated.

        If `return_sh_hh` is set to True, a FailedWaveformError will be raised.
        """
        if self.return_sh_hh:
            raise FailedWaveformError(
                "Waveform failed to generate and "
                "return_sh_hh set to True! I don't know "
                "what to return in this case."
            )
        return -numpy.inf

    def write_metadata(self, fp, group=None):
        """
        Adds writing the fiducial parameters and epsilon to file's attrs.

        Parameters
        ----------
        fp : pycbc.inference.io.BaseInferenceFile instance
            The inference file to write to.
        group : str, optional
            If provided, the metadata will be written to the attrs specified
            by group, i.e., to ``fp[group].attrs``. Otherwise, metadata is
            written to the top-level attrs (``fp.attrs``).

        """
        super().write_metadata(fp, group=group)
        attrs = fp.attrs if group is None else fp[group].attrs
        for p, v in self.fid_params.items():
            attrs[f"{p}_ref"] = v

    def max_curvature_from_reference(self):
        """
        Return the maximum change in slope between frequency bins
        relative to the reference waveform.
        """
        dmax = 0
        for ifo in self.data:
            r = self.wf_ret[ifo][0] / self.h00_sparse[ifo]
            d = abs(numpy.diff(r / abs(r).min(), n=2)).max()
            dmax = max(dmax, d)
        return dmax

    @staticmethod
    def extra_args_from_config(cp, section, skip_args=None, dtypes=None):
        """Adds reading fiducial waveform parameters from config file."""
        # add fiducial params to skip list
        skip_args += [
            option for option in cp.options(section) if option.endswith("_ref")
        ]

        # get frequency power-law indices if specified
        # NOTE these should be supplied in units of 1/3
        gammas = None
        if cp.has_option(section, "gammas"):
            skip_args.append("gammas")
            gammas = numpy.array(
                [float(g) / 3.0 for g in cp.get(section, "gammas").split()]
            )
        args = super(Relative, Relative).extra_args_from_config(
            cp, section, skip_args=skip_args, dtypes=dtypes
        )

        # get fiducial params from config
        fid_params = {}
        for p in cp.options(section):
            if p.endswith("_ref"):
                val = cp.get(section, p)
                try:
                    val = float(val)
                except ValueError:
                    pass
                fid_params[p[:-4]] = val

        # add optional params with default values if not specified
        opt_params = {
            "ra": numpy.pi,
            "dec": 0.0,
            "inclination": 0.0,
            "polarization": numpy.pi,
        }
        fid_params.update({p: opt_params[p] for p in opt_params if p not in fid_params})
        args.update({"fiducial_params": fid_params, "gammas": gammas})
        return args


class RelativeTime(Relative):
    """
    Heterodyne likelihood optimized for time marginalization. In addition
    it supports phase (dominant-mode), sky location, and polarization
    marginalization.

    Parameters
    ----------
    sample_rate : float or 'auto', optional
        The spacing of the signal to noise series the marginalized times are
        drawn from. If 'auto', it is chosen from the signal so that the
        marginalization is as accurate as ``marginalization_accuracy`` asks.
    marginalization_accuracy : float, optional
        How much random error in the marginalized log likelihood ratio to
        accept, in nats, when 'auto' is choosing the sample rate. This is
        noise that differs between one evaluation of the same point and the
        next, so unlike a systematic error it does not cancel between two
        points a sampler is comparing.

    """

    name = "relative_time"

    def __init__(
        self, *args, sample_rate=4096, marginalization_accuracy=0.005, **kwargs
    ):
        super().__init__(*args, **kwargs)
        self.marginalization_accuracy = float(marginalization_accuracy)
        auto = str(sample_rate).lower() == "auto"
        if auto:
            # start from the data, which is as coarse as it can sensibly be
            sample_rate = self.data[next(iter(self.data))].sample_rate
        self.set_sample_rate(sample_rate, **kwargs)
        if auto:
            self.choose_sample_rate(**kwargs)
        self.draw_ifos(self.ref_snr, **kwargs)

    def set_sample_rate(self, rate, **kwargs):
        """
        Set the time resolution and redo what was built for the old one.
        """
        self.sample_rate = float(rate)
        if hasattr(self, "_ref_snr"):
            del self._ref_snr
        self.setup_peak_lock(sample_rate=self.sample_rate, **kwargs)

    def resolved_samples(self, snrs):
        """
        How many time samples share the weight of the SNR peak.

        The times are drawn in proportion to the likelihood along these
        series, so this is the number of samples that drawing actually has
        to choose between. One sample means the peak falls between grid
        points as often as not, and the answer depends on which.
        """
        worst = numpy.inf
        for ifo in snrs:
            logw = snrs[ifo].squared_norm().numpy() / 2.0
            weight = numpy.exp(logw - logw.max())
            worst = min(worst, weight.sum() ** 2 / (weight**2).sum())
        return worst

    def marginalization_error(self, resolved):
        """
        The scatter of the marginalized log likelihood ratio, in nats.

        The same point evaluated twice does not give the same answer: the
        times are drawn afresh each call. How far apart the two answers
        land is what a sampler sees as noise, and it is set by how many
        draws there effectively are. The draws come from a grid, so a peak
        spread over only a few grid points tells the drawing little more
        than those few points do, and the two counts multiply: measured
        across binary neutron star, neutron star black hole and binary
        black hole signals, at network signal to noise 10 to 40, in two
        networks and two prior widths, the scatter is
        ``1 / sqrt(vsamples * resolved)`` to within a factor of 1.2.

        This is what the resolution is costing, so it is what choosing the
        resolution can act on. It is not the whole scatter: the draws are
        a Monte Carlo whatever the grid, and once the grid is fine enough
        the scatter settles onto that floor and no rate lowers it further.
        Measured, the floor comes out about the size of this estimate at
        the rate the default accuracy asks for, which is to say the rule
        stops paying for resolution at about the point resolution stops
        being what limits the answer. Where the marginalization has few
        samples the floor is the larger of the two and no rate reaches the
        accuracy; only more samples do.
        """
        return 1.0 / (self.vsamples * resolved) ** 0.5

    def choose_sample_rate(self, accuracy=None, most=262144.0, **kwargs):
        """
        Pick a time resolution that meets the accuracy asked of the
        marginalization.

        The peak of the signal to noise series is narrow, and how narrow
        depends on the signal, so a fixed rate is either wasteful or wrong.
        What the rate buys is a smaller scatter in the marginalized
        likelihood, ``marginalization_error``, so the rate to ask for is
        the one that brings that scatter down to the accuracy wanted.
        Where the series already resolves the peak its width can be
        measured, and the rate that follows from it reached in one step.
        Where it does not there is nothing to measure, and the rate is
        doubled until there is.

        The rate is worth no more than it buys: the signal to noise series
        is rebuilt at every likelihood evaluation, so its length is a
        running cost rather than a setup one. The cost is linear in the
        rate, about a tenth of a millisecond per kHz per call for a binary
        neutron star, and above a few kHz the series is already most of
        what the model does.

        Parameters
        ----------
        accuracy : float, optional
            How much scatter in the marginalized log likelihood ratio to
            accept, in nats. Defaults to the model's
            ``marginalization_accuracy``.
        most : float, optional
            Never go above this rate. This is a bound on cost rather than
            on accuracy: the default costs about 26 ms a call, some thirty
            times everything else the model does, and past it the same
            accuracy is far cheaper bought with more marginalization
            samples, which cost about a sixth as much again for each
            quadrupling against three times as much for the rate.

        """
        if accuracy is None:
            accuracy = self.marginalization_accuracy

        # invert marginalization_error for the resolution wanted. Two
        # samples is a floor rather than an accuracy: below it the peak
        # falls between grid points and the answer is biased, not merely
        # noisy, so no scatter budget makes that acceptable.
        target = max(2.0, 1.0 / (self.vsamples * accuracy**2))

        resolved = self.resolved_samples(self.ref_snr)
        while resolved < target and self.sample_rate < most:
            if resolved >= 2.0:
                # resolved well enough to say how much more is needed
                steps = max(1, int(numpy.ceil(numpy.log2(target / resolved))))
            else:
                steps = 1
            self.set_sample_rate(min(self.sample_rate * 2**steps, most), **kwargs)
            resolved = self.resolved_samples(self.ref_snr)

        rate = self.sample_rate
        error = self.marginalization_error(resolved)
        if resolved < target:
            logger.warning(
                "Could not resolve the peak of the likelihood in "
                "time: %.1f samples across it at %s Hz leaves the "
                "marginalization scattering by %.3g, against the "
                "%.3g asked for. More marginalization samples "
                "would buy the same accuracy more cheaply",
                resolved,
                rate,
                error,
                accuracy,
            )
        elif resolved > FLOOR_RESOLVED:
            # Past this the measured law stops holding: the scatter levels
            # off at a floor set by the draws rather than by the grid, so
            # the rate asked for here was bought without buying the
            # accuracy it was meant to. The floor's size varied by a factor
            # of fifty across signals, too much to predict and quote, so
            # say that the estimate is optimistic rather than pretend to a
            # number for it.
            logger.warning(
                "Needed %.1f samples across the peak to reach a "
                "marginalization scatter of %.3g, which is past "
                "the %s where the scatter stops falling with the "
                "rate. The %s Hz chosen is real cost and the "
                "accuracy reached will be worse than asked. Raise "
                "marginalize_vector_samples instead, which buys "
                "the same accuracy far more cheaply",
                resolved,
                accuracy,
                FLOOR_RESOLVED,
                rate,
            )
        else:
            logger.info(
                "Chose a sample rate of %s Hz, spreading the peak "
                "over %.1f samples, for a marginalization scatter "
                "of %.3g against the %.3g asked for",
                rate,
                resolved,
                error,
                accuracy,
            )
        return rate

    @property
    def ref_snr(self):
        if not hasattr(self, "_ref_snr"):
            wfs = {
                ifo: (self.h00_sparse[ifo], self.h00_sparse[ifo])
                for ifo in self.h00_sparse
            }
            self._ref_snr = self.get_snr(wfs)
        return self._ref_snr

    def coarse_series(self, ifo, wfs, tstart, delta_t, num_samples):
        """The predictor on any grid, used to look for the peak"""
        sdat = self.sdat[ifo]
        dtc = tstart - self.end_time[ifo] - self.ta[ifo]
        return snr_predictor(
            self.fedges[ifo],
            dtc,
            delta_t,
            num_samples,
            wfs[ifo][0],
            wfs[ifo][1],
            self.h00_sparse[ifo],
            sdat["a0"],
            sdat["a1"],
            sdat["b0"],
            sdat["b1"],
        )

    def get_snr(self, wfs):
        """Return hp/hc maximized SNR time series"""
        delta_t = 1.0 / self.sample_rate
        self.follow_peak(wfs)
        snrs = {}
        for ifo in wfs:
            start = self.tstart[ifo] - delta_t * 2.0
            snr = self.coarse_series(
                ifo, wfs, start, delta_t, self.num_samples[ifo] + 4
            )
            snrs[ifo] = TimeSeries(snr, delta_t=delta_t, epoch=start)
        return snrs

    @catch_waveform_error
    def _loglr(self):
        r"""
        Computes the log likelihood ratio,

        .. math::

            \log \mathcal{L}(\Theta) = \sum_i
                \left<h_i(\Theta)|d_i\right> -
                \frac{1}{2}\left<h_i(\Theta)|h_i(\Theta)\right>,

        at the current parameter values :math:`\Theta`.

        Returns
        -------
        float
            The value of the log likelihood ratio.

        """
        # get model params
        p = self.current_params
        wfs = self.get_waveforms(p)
        lik = self.likelihood_function
        norm = 0.0
        filt = 0j
        pol_phase = numpy.exp(-2.0j * p["polarization"])

        self.snr_draw(wfs)
        p = self.current_params
        tc = self.geocentric_tc(p["tc"], p["ra"], p["dec"])

        for ifo in self.data:
            freqs = self.fedges[ifo]
            sdat = self.sdat[ifo]
            h00 = self.h00_sparse[ifo]
            end_time = self.end_time[ifo]
            times = self.antenna_time[ifo]

            hp, hc = wfs[ifo]
            det = self.det[ifo]
            if self.precalc_antenna_factors and not self.earth_rotation:
                # The sky draw already evaluated the response and the delay
                # at every one of its pointings, so re-evaluating them here
                # for the sampled subset is pure repeated work. Only usable
                # when a sky draw actually happened (the factors are False
                # before the first one and None whenever the marginalization
                # was skipped) and when the response is a single number per
                # detector; with earth rotation on it is a function of
                # frequency and the stored single-time values do not apply.
                fp, fc, times = self.get_precalc_antenna_factors(ifo)
            else:
                fp, fc = det.antenna_pattern(p["ra"], p["dec"], 0, times)
                times = det.time_delay_from_earth_center(p["ra"], p["dec"], times)
            dtc = tc - end_time - self.ta[ifo]

            if self.lformat == "earth_time_pol":
                filter_i, norm_i = lik(
                    freqs,
                    fp,
                    fc,
                    times,
                    dtc,
                    pol_phase,
                    hp,
                    hc,
                    h00,
                    sdat["a0"],
                    sdat["a1"],
                    sdat["b0"],
                    sdat["b1"],
                )
            else:
                f = (fp + 1.0j * fc) * pol_phase
                fp = f.real.copy()
                fc = f.imag.copy()
                if self.lformat == "earth_time":
                    filter_i, norm_i = lik(
                        freqs,
                        fp,
                        fc,
                        times,
                        dtc,
                        hp,
                        hc,
                        h00,
                        sdat["a0"],
                        sdat["a1"],
                        sdat["b0"],
                        sdat["b1"],
                    )
                else:
                    filter_i, norm_i = lik(
                        freqs,
                        fp,
                        fc,
                        times + dtc,
                        hp,
                        hc,
                        h00,
                        sdat["a0"],
                        sdat["a1"],
                        sdat["b0"],
                        sdat["b1"],
                    )
            filt += filter_i
            norm += norm_i
        return self.marginalize_loglr(filt, norm)

    def _nowaveform_handler(self):
        """Sets loglr values if no waveform generated."""
        return -numpy.inf


class RelativeTimeDom(RelativeTime):
    """
    Heterodyne likelihood optimized for time marginalization and only
    dominant-mode waveforms. This enables the ability to do inclination
    marginalization in addition to the other forms supportedy by RelativeTime.
    """

    name = "relative_time_dom"

    def sh_series(self, ifo, wfs, tstart, delta_t, num_samples):
        """The predictor on any grid, as the sh and hh it returns"""
        sdat = self.sdat[ifo]
        dtc = tstart - self.end_time[ifo] - self.ta[ifo]
        return snr_predictor_dom(
            self.fedges[ifo],
            dtc,
            delta_t,
            num_samples,
            wfs[ifo][0],
            self.h00_sparse[ifo],
            sdat["a0"],
            sdat["a1"],
            sdat["b0"],
            sdat["b1"],
        )

    def coarse_series(self, ifo, wfs, tstart, delta_t, num_samples):
        """The predictor on any grid, used to look for the peak"""
        return self.sh_series(ifo, wfs, tstart, delta_t, num_samples)[0]

    def get_snr(self, wfs):
        """Return hp/hc maximized SNR time series"""
        delta_t = 1.0 / self.sample_rate
        self.follow_peak(wfs)
        snrs = {}
        self.sh = {}
        self.hh = {}
        # with precalculated marginalization points the SNR series is not
        # drawn from, so only sh and hh are needed
        need_series = not hasattr(self, "premarg")
        for ifo in wfs:
            start = self.tstart[ifo] - delta_t * 2.0
            sh, hh = self.sh_series(ifo, wfs, start, delta_t, self.num_samples[ifo] + 4)
            self.sh[ifo] = TimeSeries(sh, delta_t=delta_t, epoch=start)
            self.hh[ifo] = hh
            if need_series:
                snrs[ifo] = TimeSeries(
                    abs(sh[2:-2]) / hh**0.5, delta_t=delta_t, epoch=self.tstart[ifo]
                )

        return snrs

    @catch_waveform_error
    def _loglr(self):
        r"""
        Computes the log likelihood ratio,
        or inner product <s|h> and <h|h> if `self.return_sh_hh` is True.

        .. math::

            \log \mathcal{L}(\Theta) = \sum_i
                \left<h_i(\Theta)|d_i\right> -
                \frac{1}{2}\left<h_i(\Theta)|h_i(\Theta)\right>,

        at the current parameter values :math:`\Theta`.

        Returns
        -------
        float
            The value of the log likelihood ratio.
        or
        tuple
            The inner product (<s|h>, <h|h>).

        """
        # calculate <d-h|d-h> = <h|h> - 2<h|d> + <d|d> up to a constant
        p = self.current_params

        p2 = p.copy()
        p2.pop("inclination")
        wfs = self.get_waveforms(p2)

        sh_total = hh_total = 0

        snrs = self.get_snr(wfs)
        self.snr_draw(snrs=snrs)
        tc = self.geocentric_tc(p["tc"], p["ra"], p["dec"])

        # after the draw, not before: the draw may propose the orientation
        # itself (conditional on each sky sample) rather than leaving the
        # prior values in place, and the likelihood has to be evaluated at
        # whatever it produced. Read it out of marginalize_vector_params and
        # NOT out of current_params: on code where the vector weights are
        # reset inside that property's getter, reading it here would discard
        # the sky weights the draw just added. With the orientation left
        # alone this is the same values as before.
        vp = self.marginalize_vector_params
        ic = numpy.cos(vp["inclination"] if "inclination" in vp else p["inclination"])
        ip = 0.5 * (1.0 + ic * ic)
        pol_phase = numpy.exp(
            -2.0j * (vp["polarization"] if "polarization" in vp else p["polarization"])
        )

        for ifo in self.sh:
            if self.precalc_antenna_factors:
                fp, fc, dt = self.get_precalc_antenna_factors(ifo)
            else:
                dt = self.det[ifo].time_delay_from_earth_center(p["ra"], p["dec"], tc)
                fp, fc = self.det[ifo].antenna_pattern(p["ra"], p["dec"], 0, tc)
            dts = tc + dt
            f = (fp + 1.0j * fc) * pol_phase
            # Note, this includes complex conjugation already
            # as our stored inner products were hp* x data
            htf = f.real * ip + 1.0j * f.imag * ic
            sh = self.sh[ifo].at_time(dts, interpolate="quadratic", extrapolate=0.0j)
            sh_total += sh * htf
            hh_total += self.hh[ifo] * abs(htf) ** 2.0

        loglr = self.marginalize_loglr(sh_total, hh_total)
        return (sh_total, hh_total) if self.return_sh_hh else loglr

    def _nowaveform_handler(self):
        """Sets loglr values if no waveform generated."""
        loglr = sh_total = hh_total = -numpy.inf
        return (sh_total, hh_total) if self.return_sh_hh else loglr
