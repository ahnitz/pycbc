# Copyright (C) 2026 Alexander Harvey Nitz
#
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
"""Coherent + Higher-Order-Mode (HM) Sky-Marginalized Tail Followup.

This module implements :class:`CoherentHMFollowup`, a Stage-5 followup scorer
downstream of ``pycbc_coinc_findtrigs`` that evaluates a sky-, inclination-,
polarization-, phase-, arrival-time-, and volumetric-distance-marginalized
coherent higher-order-mode likelihood ratio and 3-detector null diagnostic for
tail candidates passing a symmetric Stage-4 entry floor.
"""

import logging

import numpy as np
from scipy.special import i0e, logsumexp

from pycbc.detector import Detector
from pycbc.filter import matched_filter_core
from pycbc.filter.matchedfilter import get_cutoff_indices
from pycbc.psd import interpolate, inverse_spectrum_truncation
from pycbc.types import FrequencySeries, TimeSeries
from pycbc.waveform.waveform_modes import get_fd_waveform_modes, get_glm

logger = logging.getLogger(__name__)

DEFAULT_MODES_POS = ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4))

# Exact unit-variance calibration for td-whitened-prefilter='hyperbolic', delta=6.0
_HYPERBOLIC_DELTA = 6.0
_HYPERBOLIC_SIGMA = float(
    np.sqrt(
        np.sum(
            np.polynomial.hermite.hermgauss(61)[1]
            * (
                (np.sqrt(2.0) * np.polynomial.hermite.hermgauss(61)[0]) ** 2
                / (
                    1.0
                    + (np.sqrt(2.0) * np.polynomial.hermite.hermgauss(61)[0] / 6.0)
                    ** 2
                )
            )
        )
        / np.sqrt(np.pi)
    )
)


def _quadratic_interp_complex(series, t_start, dt, t_query):
    """Interpolate a complex time series using 3-point Lagrange interpolation.

    Parameters
    ----------
    series : numpy.ndarray
        1-D complex array sampled uniformly every ``dt`` seconds.
    t_start : float
        Start GPS time of ``series[0]``.
    dt : float
        Sample spacing in seconds.
    t_query : float or numpy.ndarray
        Target GPS time(s) to evaluate.

    Returns
    -------
    numpy.ndarray or complex
        Interpolated complex value(s), zero outside valid support.
    """
    x = (np.asarray(t_query, dtype=np.float64) - float(t_start)) / float(dt)
    n_pts = len(series)
    idx0 = np.rint(x).astype(np.int64)
    in_bounds = (idx0 >= 1) & (idx0 <= n_pts - 2)
    idx_safe = np.clip(idx0, 1, n_pts - 2)
    frac = np.where(in_bounds, x - idx_safe, 0.0)

    y_minus = series[idx_safe - 1]
    y_center = series[idx_safe]
    y_plus = series[idx_safe + 1]

    val = (
        0.5 * frac * (frac - 1.0) * y_minus
        + (1.0 - frac * frac) * y_center
        + 0.5 * frac * (frac + 1.0) * y_plus
    )
    return np.where(in_bounds, val, 0.0 + 0.0j)


class CoherentHMFollowup:
    """Coherent higher-order-mode sky-marginalized Stage-5 followup scorer.

    Evaluates a marginalized coherent likelihood ratio across sky location,
    inclination, polarization, coalescence phase, common geocentric arrival
    time offset, and volumetric distance using positive-``m`` mode templates
    from :func:`pycbc.waveform.waveform_modes.get_fd_waveform_modes`.

    Parameters
    ----------
    ifos : sequence of str
        Detector names in the target coincidence network (e.g. ``["H1", "L1"]``
        or ``["H1", "L1", "V1"]``).
    approximant : str, optional
        Frequency-domain mode-decomposed approximant passed to
        ``get_fd_waveform_modes``. Default is ``"IMRPhenomXHM"``.
    modes : sequence of tuple of (int, int), optional
        Positive-``m`` harmonic modes to include. Default is
        ``((2, 2), (2, 1), (3, 3), (3, 2), (4, 4))``.
    sky_points : int, optional
        Number of isotropic Fibonacci sky grid points. Default is ``1536``.
    sky_delta_logl_cut : float, optional
        Active sky pruning threshold below the peak 2-pol coherent logL bound.
        Default is ``25.0``.
    max_active_sky : int, optional
        Maximum number of active sky pixels retained before tangent-plane
        refinement. Default is ``64``.
    iota_points : int, optional
        Gauss-Lobatto quadrature nodes on ``cos(iota) in [-1, 1]``.
        Default is ``11``.
    psi_points : int, optional
        Equispaced polarization quadrature nodes on ``[0, pi)``.
        Default is ``12``.
    phi_points : int, optional
        Equispaced coalescence phase quadrature nodes on ``[0, 2*pi)``.
        Default is ``16``.
    dt_half_window : float, optional
        Coalescence time-offset half-width in seconds around the reference time.
        Default is ``0.006``.
    dt_points : int, optional
        Number of quadrature nodes across ``[-dt_half_window, +dt_half_window]``.
        Default is ``5``.
    dist_min_mpc : float, optional
        Minimum luminosity distance (Mpc) for the volumetric ``D_L^2`` prior.
        Default is ``10.0``.
    dist_max_mpc : float, optional
        Maximum luminosity distance (Mpc) for the volumetric ``D_L^2`` prior.
        Default is ``10000.0``.
    dist_points : int, optional
        Number of Gauss-Legendre nodes in ``log(D_L)`` for distance
        marginalization. Default is ``32``.
    tail_entry_floor : float, optional
        Symmetric Stage-4 ranking statistic floor below which candidates are
        passed through unchanged. Default is ``None`` (evaluate all passed
        candidates without gating when instantiated directly; CLI disables Stage
        5 when omitted).
    hm_weight : float, optional
        Weight applied to the hinged higher-order-mode evidence increment.
        Default is ``0.65``.
    coh_weight : float, optional
        Weight applied to the hinged physical coherent SNR increment.
        Default is ``0.55``.
    hm_threshold : float, optional
        Hinge threshold on ``delta_ln_B_hm`` before applying ``hm_weight``.
        Default is ``1.9``.
    coh_threshold : float, optional
        Hinge threshold on ``rho_coh_phys_22 - rho_incoh_22`` before applying
        ``coh_weight``. Default is ``0.45``.
    incoh_weight : float, optional
        Penalty weight for physical polarization amplitude/phase mismatch
        ``rho_incoh_22 - rho_coh_phys_22``. Default is ``0.50``.
    incoh_threshold : float, optional
        Hinge threshold for the physical polarization mismatch penalty.
        Default is ``0.30``.
    gap_cut : float, optional
        Stage-4 consistency cutoff on ``rho_incoh_22 - stage4_stat`` damping
        positive Stage-5 boosts on high-SNR glitch triggers. Default is ``0.5``.
    null3_weight : float, optional
        Penalty weight applied on 3+ detector coincidences exceeding
        ``null3_threshold`` in SNR-normalized 2-pol null SNR. Default is
        ``0.35``.
    null3_threshold : float, optional
        Hinge threshold on SNR-normalized 3+ detector null SNR.
        Default is ``1.5``.
    delta_stat_clip : tuple of (float, float), optional
        Optional ``(min_delta, max_delta)`` clip on the Stage-5 statistic
        adjustment. Default is ``(-4.0, 5.0)``.
    """

    def __init__(
        self,
        ifos,
        approximant="IMRPhenomXHM",
        modes=DEFAULT_MODES_POS,
        sky_points=1536,
        sky_delta_logl_cut=25.0,
        max_active_sky=64,
        iota_points=11,
        psi_points=12,
        phi_points=16,
        dt_half_window=0.006,
        dt_points=5,
        dist_min_mpc=10.0,
        dist_max_mpc=10000.0,
        dist_points=32,
        tail_entry_floor=None,
        hm_weight=0.65,
        coh_weight=0.55,
        hm_threshold=1.9,
        coh_threshold=0.45,
        incoh_weight=0.50,
        incoh_threshold=0.30,
        gap_cut=0.5,
        null3_weight=0.35,
        null3_threshold=1.5,
        delta_stat_clip=(-4.0, 5.0),
    ):
        self.ifos = list(ifos)
        self.approximant = str(approximant)
        self.modes = tuple((int(l_idx), int(m_idx)) for l_idx, m_idx in modes)
        self.sky_points = int(sky_points)
        self.sky_delta_logl_cut = float(sky_delta_logl_cut)
        self.max_active_sky = int(max_active_sky)
        self.iota_points = int(iota_points)
        self.psi_points = int(psi_points)
        self.phi_points = int(phi_points)
        self.dt_half_window = float(dt_half_window)
        self.dt_points = int(dt_points)
        self.dist_min_mpc = float(dist_min_mpc)
        self.dist_max_mpc = float(dist_max_mpc)
        self.dist_points = int(dist_points)
        self.tail_entry_floor = (
            None if tail_entry_floor is None else float(tail_entry_floor)
        )
        self.hm_weight = float(hm_weight)
        self.coh_weight = float(coh_weight)
        self.hm_threshold = float(hm_threshold)
        self.coh_threshold = float(coh_threshold)
        self.incoh_weight = float(incoh_weight)
        self.incoh_threshold = float(incoh_threshold)
        self.gap_cut = None if gap_cut is None else float(gap_cut)
        self.null3_weight = float(null3_weight)
        self.null3_threshold = float(null3_threshold)
        self.delta_stat_clip = delta_stat_clip

        self.detectors = {ifo: Detector(ifo) for ifo in self.ifos}
        for det in self.detectors.values():
            det.set_gmst_reference()

        # Isotropic Fibonacci lattice sky quadrature on S^2
        idx_sky = np.arange(self.sky_points, dtype=np.float64) + 0.5
        golden_ratio = 0.5 * (1.0 + np.sqrt(5.0))
        z_sky = 1.0 - 2.0 * idx_sky / float(self.sky_points)
        theta_sky = 2.0 * np.pi * idx_sky / golden_ratio
        self.sky_ra = np.mod(theta_sky, 2.0 * np.pi)
        self.sky_dec = np.arcsin(np.clip(z_sky, -1.0, 1.0))
        self.sky_weights = np.full(
            self.sky_points, 1.0 / float(self.sky_points), dtype=np.float64
        )

        # Gauss-Lobatto inclination quadrature on cos(iota) in [-1, 1] (includes +-1)
        if self.iota_points < 2:
            raise ValueError("iota_points must be >= 2 for Gauss-Lobatto quadrature")
        if self.iota_points == 2:
            cos_iota = np.array([-1.0, 1.0], dtype=np.float64)
            gl_weights = np.array([1.0, 1.0], dtype=np.float64)
        else:
            degree = self.iota_points - 1
            poly_deriv = np.polynomial.legendre.legder(
                [0.0] * degree + [1.0]
            )
            interior = np.polynomial.legendre.legroots(poly_deriv)
            cos_iota = np.concatenate(([-1.0], interior, [1.0]))
            leg_n = np.polynomial.legendre.legval(
                cos_iota, [0.0] * degree + [1.0]
            )
            gl_weights = 2.0 / (degree * (degree + 1) * (leg_n**2))

        self.cos_iota = cos_iota
        self.iota = np.arccos(np.clip(cos_iota, -1.0, 1.0))
        self.log_w_iota = np.log(0.5 * gl_weights)

        # Precompute mode inclination factors A^+_a(j) and A^x_a(j)
        self.amp_plus = np.zeros((self.iota_points, len(self.modes)), dtype=np.float64)
        self.amp_cross = np.zeros(
            (self.iota_points, len(self.modes)), dtype=np.float64
        )
        for j_inc, inc in enumerate(self.iota):
            for mode_idx, (l_idx, m_idx) in enumerate(self.modes):
                gp = get_glm(l_idx, m_idx, float(inc))
                gm = get_glm(l_idx, -m_idx, float(inc))
                sign_l = -1.0 if (l_idx % 2) else 1.0
                self.amp_plus[j_inc, mode_idx] = 0.5 * (gp + sign_l * gm)
                self.amp_cross[j_inc, mode_idx] = 0.5 * (gp - sign_l * gm)

        # Equispaced polarization quadrature on [0, pi)
        self.psi = np.linspace(0.0, np.pi, self.psi_points, endpoint=False)
        self.cos2psi = np.cos(2.0 * self.psi)
        self.sin2psi = np.sin(2.0 * self.psi)
        self.log_w_psi = np.full(self.psi_points, -np.log(self.psi_points))

        # Equispaced coalescence phase quadrature on [0, 2*pi)
        self.phi = np.linspace(0.0, 2.0 * np.pi, self.phi_points, endpoint=False)
        self.log_w_phi = np.full(self.phi_points, -np.log(self.phi_points))
        m_arr = np.array([m_idx for _, m_idx in self.modes], dtype=np.float64)
        self.phase_factor = ((-1j) ** m_arr[None, :]) * np.exp(
            1j * self.phi[:, None] * m_arr[None, :]
        )

        # Coalescence time offset quadrature on [-dt_half_window, +dt_half_window]
        if self.dt_points == 1:
            self.dt_grid = np.array([0.0], dtype=np.float64)
            self.log_w_dt = np.array([0.0], dtype=np.float64)
        else:
            self.dt_grid = np.linspace(
                -self.dt_half_window, self.dt_half_window, self.dt_points
            )
            dt_w = np.ones(self.dt_points, dtype=np.float64)
            dt_w[0] = 0.5
            dt_w[-1] = 0.5
            dt_w /= dt_w.sum()
            self.log_w_dt = np.log(dt_w)

        # Volumetric D_L^2 dD_L = D_L^3 d(ln D_L) quadrature via Gauss-Legendre in ln(D_L)
        u_nodes, u_weights = np.polynomial.legendre.leggauss(self.dist_points)
        ln_dmin = np.log(self.dist_min_mpc)
        ln_dmax = np.log(self.dist_max_mpc)
        half_span = 0.5 * (ln_dmax - ln_dmin)
        ln_d = 0.5 * (ln_dmax + ln_dmin) + half_span * u_nodes
        self.dist_grid = np.exp(ln_d)
        self.inv_dist = 1.0 / self.dist_grid
        self.inv_dist_sq = self.inv_dist**2
        raw_w = (
            u_weights
            * half_span
            * 3.0
            * (self.dist_grid**3)
            / (self.dist_max_mpc**3 - self.dist_min_mpc**3)
        )
        self.log_w_dist = np.log(raw_w / np.sum(raw_w))

        if (2, 2) not in self.modes:
            raise ValueError("Mode list must contain (2, 2)")
        self.idx_22 = self.modes.index((2, 2))

    @classmethod
    def insert_option_group(cls, parser):
        """Register Stage-5 coherent + HM followup CLI options.

        Parameters
        ----------
        parser : argparse.ArgumentParser
            Parser to extend with Stage-5 options.

        Returns
        -------
        argparse._ArgumentGroup
            The created option group.
        """
        group = parser.add_argument_group(
            "Stage-5 Coherent + HM Sky-Marginalized Followup Options",
            "Optional coherent higher-order-mode tail rescoring. Omit "
            "--stage5-tail-entry-floor to leave Stage 5 disabled.",
        )
        group.add_argument(
            "--stage5-approximant",
            default="IMRPhenomXHM",
            help="FD mode-decomposed HM approximant [default=IMRPhenomXHM].",
        )
        group.add_argument(
            "--stage5-sky-points",
            type=int,
            default=1536,
            help="Number of isotropic sky quadrature points [default=1536].",
        )
        group.add_argument(
            "--stage5-tail-entry-floor",
            type=float,
            default=None,
            help="Symmetric Stage-4 statistic floor to enter Stage 5. "
            "Default is None (disabled).",
        )
        group.add_argument(
            "--stage5-hm-weight",
            type=float,
            default=0.65,
            help="Weight for hinged HM evidence increment [default=0.65].",
        )
        group.add_argument(
            "--stage5-coh-weight",
            type=float,
            default=0.55,
            help="Weight for hinged coherent (2,2) increment [default=0.55].",
        )
        return group

    @classmethod
    def from_cli(cls, args, ifos):
        """Instantiate :class:`CoherentHMFollowup` from parsed CLI arguments.

        Parameters
        ----------
        args : argparse.Namespace
            Parsed CLI arguments containing options from
            :meth:`insert_option_group`.
        ifos : sequence of str
            Detector names for the target network.

        Returns
        -------
        CoherentHMFollowup or None
            Configured instance, or ``None`` if ``stage5_tail_entry_floor``
            is ``None``.
        """
        if args.stage5_tail_entry_floor is None:
            return None
        return cls(
            ifos=ifos,
            approximant=args.stage5_approximant,
            sky_points=args.stage5_sky_points,
            tail_entry_floor=args.stage5_tail_entry_floor,
            hm_weight=args.stage5_hm_weight,
            coh_weight=args.stage5_coh_weight,
        )

    @staticmethod
    def condition_strain_and_psd(
        strain_ts,
        psd_fs,
        low_freq_cutoff,
        high_freq_cutoff,
        td_prefilter="hyperbolic",
        edge_taper_seconds=2.0,
    ):
        """Condition a localized strain TimeSeries and PSD for Stage-5 filtering.

        Interpolates ``psd_fs`` onto the window frequency grid, applies
        ``inverse_spectrum_truncation``, applies a symmetric cosine edge taper to
        ``strain_ts`` to prevent seismic leakage, and optionally applies the
        5-OGC Gauss-Hermite-normalized hyperbolic whitened prefilter.

        Parameters
        ----------
        strain_ts : pycbc.types.TimeSeries
            Conditioned time-domain strain slice for one candidate window.
        psd_fs : pycbc.types.FrequencySeries
            Estimated power spectral density for the enclosing segment.
        low_freq_cutoff : float
            Low-frequency integration bound (Hz).
        high_freq_cutoff : float
            High-frequency integration bound (Hz).
        td_prefilter : str, optional
            Time-domain whitened prefilter mode (``"hyperbolic"`` or
            ``"none"``). Default is ``"hyperbolic"``.
        edge_taper_seconds : float, optional
            Cosine taper width applied at both ends of ``strain_ts``.
            Default is ``2.0``.

        Returns
        -------
        tuple of (pycbc.types.FrequencySeries, pycbc.types.FrequencySeries)
            Conditioned strain frequency series and matched truncated PSD.
        """
        # Interpolate PSD to exact window Nyquist length and sanitize before truncation
        win_df = 1.0 / float(strain_ts.duration)
        target_flen = len(strain_ts) // 2 + 1
        psd_interp = interpolate(psd_fs, win_df, length=target_flen)
        psd_raw_arr = np.asarray(psd_interp.numpy(), dtype=np.float64).copy()
        pos_raw = np.isfinite(psd_raw_arr) & (psd_raw_arr > 0.0)
        pos_raw_min = float(np.min(psd_raw_arr[pos_raw])) if np.any(pos_raw) else 1e-48
        psd_raw_arr[~pos_raw] = pos_raw_min
        psd_interp = FrequencySeries(psd_raw_arr, delta_f=win_df, copy=False)
        max_trunc_len = min(16 * int(round(1.0 / float(strain_ts.delta_t))), len(strain_ts) // 2)
        psd_clean = inverse_spectrum_truncation(
            psd_interp,
            max_trunc_len,
            low_frequency_cutoff=float(low_freq_cutoff),
        )
        psd_arr = psd_clean.numpy()
        pos_bins = np.isfinite(psd_arr) & (psd_arr > 0.0)
        pos_min = float(np.min(psd_arr[pos_bins])) if np.any(pos_bins) else 1e-48
        psd_arr[~pos_bins] = pos_min

        # Taper float64 strain copy and transform to complex128 frequency domain
        arr_t = np.asarray(strain_ts.numpy(), dtype=np.float64).copy()
        if edge_taper_seconds > 0.0:
            nt = min(len(arr_t) // 8, int(round(float(edge_taper_seconds) / float(strain_ts.delta_t))))
            if nt > 0:
                taper = 0.5 * (1.0 - np.cos(np.pi * np.arange(nt) / nt))
                arr_t[:nt] *= taper
                arr_t[-nt:] *= taper[::-1]

        data_fs = TimeSeries(
            arr_t, delta_t=float(strain_ts.delta_t), epoch=strain_ts.start_time
        ).to_frequencyseries()

        # Apply optional time-domain hyperbolic prefilter to suppress loud non-Gaussian spikes
        if td_prefilter == "hyperbolic":
            arr_f = data_fs.numpy().copy()
            freqs = data_fs.sample_frequencies.numpy()
            band = (
                (freqs >= float(low_freq_cutoff))
                & (freqs <= float(high_freq_cutoff))
                & (psd_arr > 0.0)
            )
            if np.any(band):
                td_norm = float(np.sqrt(np.sum(band) * float(data_fs.delta_f)))
                w_fd = np.zeros_like(arr_f)
                w_fd[band] = arr_f[band] / np.sqrt(psd_arr[band])
                w_ts = (
                    FrequencySeries(w_fd, delta_f=data_fs.delta_f, copy=False)
                    .to_timeseries()
                    .numpy()
                    / td_norm
                )
                w_ts = (
                    w_ts
                    / np.sqrt(1.0 + (w_ts / _HYPERBOLIC_DELTA) ** 2)
                    / _HYPERBOLIC_SIGMA
                )
                w_back = (
                    TimeSeries(w_ts * td_norm, delta_t=float(strain_ts.delta_t), copy=False)
                    .to_frequencyseries()
                    .numpy()
                )
                arr_f[band] = w_back[band] * np.sqrt(psd_arr[band])
            data_fs = FrequencySeries(
                arr_f, delta_f=data_fs.delta_f, epoch=data_fs.epoch
            )
        return data_fs, psd_clean

    def generate_basis_modes(self, mass1, mass2, spin1z, spin2z, delta_f, f_lower, f_final):
        """Generate positive-``m`` basis modes ``H_{lm}(f) = 2 * conj(u_{lm}(f))``.

        Parameters
        ----------
        mass1 : float
            Primary mass in solar masses.
        mass2 : float
            Secondary mass in solar masses.
        spin1z : float
            Aligned dimensionless spin of primary.
        spin2z : float
            Aligned dimensionless spin of secondary.
        delta_f : float
            Frequency bin spacing in Hz.
        f_lower : float
            Waveform starting frequency in Hz.
        f_final : float
            Waveform ending frequency in Hz.

        Returns
        -------
        dict
            Mapping ``(l, m) -> pycbc.types.FrequencySeries`` at 1 Mpc.
        """
        raw_modes = get_fd_waveform_modes(
            approximant=self.approximant,
            mass1=float(mass1),
            mass2=float(mass2),
            spin1z=float(spin1z),
            spin2z=float(spin2z),
            delta_f=float(delta_f),
            f_lower=float(f_lower),
            f_final=float(f_final),
            f_ref=float(f_lower),
            distance=1.0,
            coa_phase=0.0,
            mode_array=list(self.modes),
        )
        basis = {}
        for mode in self.modes:
            u_lm, _ = raw_modes[mode]
            h_lm = FrequencySeries(
                2.0 * np.conj(u_lm.numpy()),
                delta_f=float(u_lm.delta_f),
                epoch=u_lm.epoch,
                copy=False,
            )
            basis[mode] = h_lm
        return basis

    def compute_mode_inner_products(
        self,
        basis_modes,
        strain_fd,
        psd_fd,
        trig_times,
        low_freq_cutoff,
        high_freq_cutoff,
        window_half_sec=0.05,
    ):
        """Extract narrow-window complex mode inner products and Gram matrices.

        Parameters
        ----------
        basis_modes : dict
            Mapping ``(l, m) -> FrequencySeries`` from :meth:`generate_basis_modes`.
        strain_fd : dict
            Mapping ``ifo -> FrequencySeries`` of frequency-domain strain data.
        psd_fd : dict
            Mapping ``ifo -> FrequencySeries`` of detector PSDs matching ``strain_fd``.
        trig_times : dict
            Mapping ``ifo -> float`` of trigger GPS times (un-slid).
        low_freq_cutoff : float or dict
            Low-frequency integration cutoff (Hz).
        high_freq_cutoff : float or dict
            High-frequency integration cutoff (Hz).
        window_half_sec : float, optional
            Half-width in seconds around ``trig_times[ifo]`` to slice inner
            products. Default is ``0.05``.

        Returns
        -------
        tuple
            ``(z_series, z_start, z_dt, gram_matrices)`` dictionaries keyed by
            detector.
        """
        z_series = {}
        z_start = {}
        z_dt = {}
        gram_matrices = {}

        for ifo in self.ifos:
            d_fs = strain_fd[ifo]
            psd_fs = psd_fd[ifo]
            df = float(d_fs.delta_f)
            flen = len(d_fs)
            n_time = 2 * (flen - 1)
            dt = 1.0 / (n_time * df)
            epoch = float(d_fs.epoch)
            trig_t = float(trig_times[ifo])
            if d_fs.dtype != np.complex128:
                d_fs = FrequencySeries(
                    np.asarray(d_fs.numpy(), dtype=np.complex128),
                    delta_f=df,
                    epoch=epoch,
                    copy=False,
                )

            f_lo = (
                float(low_freq_cutoff[ifo])
                if isinstance(low_freq_cutoff, dict)
                else float(low_freq_cutoff)
            )
            f_hi = (
                float(high_freq_cutoff[ifo])
                if isinstance(high_freq_cutoff, dict)
                else float(high_freq_cutoff)
            )
            kmin, kmax = get_cutoff_indices(f_lo, f_hi, df, n_time)
            kmin = max(1, int(kmin))
            kmax = min(flen, int(kmax))

            # Align matched filter output across cyclic shift around trig_t
            inv_psd_band = 1.0 / psd_fs.numpy()[kmin:kmax]
            h_band = np.zeros((len(self.modes), kmax - kmin), dtype=np.complex128)
            z_slices = []
            slice_start_time = None

            for mode_idx, mode in enumerate(self.modes):
                h_fs = basis_modes[mode]
                if len(h_fs) != flen:
                    arr = np.zeros(flen, dtype=np.complex128)
                    n_copy = min(len(h_fs), flen)
                    arr[:n_copy] = h_fs.numpy()[:n_copy]
                    h_aligned = FrequencySeries(arr, delta_f=df, epoch=h_fs.epoch)
                else:
                    h_aligned = h_fs
                h_band[mode_idx] = h_aligned.numpy()[kmin:kmax]

                snr_raw, _, _ = matched_filter_core(
                    h_aligned,
                    d_fs,
                    psd=psd_fs,
                    low_frequency_cutoff=f_lo,
                    high_frequency_cutoff=f_hi,
                )
                # Raw complex inner product <H_a | d> = 4 * df * N_time * ifft(...)
                sh_ts = TimeSeries(
                    (4.0 * df) * snr_raw.numpy(),
                    delta_t=dt,
                    epoch=epoch,
                )
                # Shift window smoothly into [trig_t - win, trig_t + win] via roll
                rel_center = trig_t - epoch
                half_idx = int(np.ceil(window_half_sec / dt)) + 4
                c_idx = int(np.round(rel_center / dt))
                roll_shift = (n_time // 2) - c_idx
                rolled = np.roll(sh_ts.numpy(), roll_shift)
                i_lo = (n_time // 2) - half_idx
                i_hi = (n_time // 2) + half_idx + 1
                z_slices.append(rolled[i_lo:i_hi])
                if slice_start_time is None:
                    slice_start_time = epoch + (c_idx - half_idx) * dt

            z_series[ifo] = np.stack(z_slices, axis=0)
            z_start[ifo] = float(slice_start_time)
            z_dt[ifo] = float(dt)

            # Exact Hermitian Gram matrix G_{ab} = 4 * df * sum_k H_a* H_b / S_n
            weighted = h_band * inv_psd_band[None, :]
            gram = 4.0 * df * np.einsum("ak,bk->ab", np.conj(h_band), weighted)
            gram_matrices[ifo] = gram

        return z_series, z_start, z_dt, gram_matrices

    def _eval_22_sky_bound(
        self,
        ra_arr,
        dec_arr,
        ref_time,
        trig_times,
        slide_shifts,
        z_series,
        z_start,
        z_dt,
        g22_vec,
    ):
        """Evaluate 2-polarization (2, 2) coherent SNR^2 and volume bound on sky pixels.

        Parameters
        ----------
        ra_arr : numpy.ndarray
            Right ascension grid values (radians).
        dec_arr : numpy.ndarray
            Declination grid values (radians).
        ref_time : float
            Reference GPS time for antenna patterns and light-travel delays.
        trig_times : dict
            Mapping ``ifo -> float`` of un-slid detector trigger GPS times.
        slide_shifts : dict
            Mapping ``ifo -> float`` of discrete time-slide shifts.
        z_series : dict
            Mapping ``ifo -> numpy.ndarray`` of mode inner-product slices.
        z_start : dict
            Mapping ``ifo -> float`` of slice start GPS times.
        z_dt : dict
            Mapping ``ifo -> float`` of slice sample spacings.
        g22_vec : numpy.ndarray
            Per-detector ``(2, 2)`` mode squared norms.

        Returns
        -------
        tuple
            ``(rho_coh_sq, logl_bound, delays, fp_mat, fc_mat, tc_sky)``.
        """
        i22 = self.idx_22

        # Compute per-detector time delays and unrotated antenna responses
        delays = {}
        fp0 = {}
        fc0 = {}
        for ifo, det in self.detectors.items():
            delays[ifo] = det.time_delay_from_earth_center(ra_arr, dec_arr, ref_time)
            fp_arr, fc_arr = det.antenna_pattern(ra_arr, dec_arr, 0.0, ref_time)
            fp0[ifo] = fp_arr
            fc0[ifo] = fc_arr
        fp_mat = np.stack([fp0[ifo] for ifo in self.ifos], axis=0)
        fc_mat = np.stack([fc0[ifo] for ifo in self.ifos], axis=0)
        tc_sky = np.mean(
            [
                float(trig_times[ifo]) - slide_shifts[ifo] - delays[ifo]
                for ifo in self.ifos
            ],
            axis=0,
        )
        z22_sky = np.zeros((len(self.ifos), len(ra_arr)), dtype=np.complex128)
        for d_idx, ifo in enumerate(self.ifos):
            t_query = tc_sky + delays[ifo] + slide_shifts[ifo]
            z22_sky[d_idx] = _quadratic_interp_complex(
                z_series[ifo][i22], z_start[ifo], z_dt[ifo], t_query
            )

        # Solve 2-polarization linear least-squares coherent projection bound
        sqrt_g = np.sqrt(np.maximum(g22_vec, 1e-12))[:, None]
        wp = fp_mat * sqrt_g
        wc = fc_mat * sqrt_g
        wp_sq = np.sum(wp * wp, axis=0)
        wc_sq = np.sum(wc * wc, axis=0)
        wpc = np.sum(wp * wc, axis=0)
        det_w = np.maximum(wp_sq * wc_sq - wpc * wpc, 1e-12)
        z_norm = z22_sky / sqrt_g
        zp = np.sum(wp * z_norm, axis=0)
        zc = np.sum(wc * z_norm, axis=0)
        rho_coh_sq = np.maximum(
            0.0,
            np.real(
                (
                    wc_sq * zp * np.conj(zp)
                    + wp_sq * zc * np.conj(zc)
                    - wpc * (zp * np.conj(zc) + zc * np.conj(zp))
                )
                / det_w
            ),
        )
        logl_bound = 0.5 * rho_coh_sq + 1.5 * np.log(
            np.maximum(wp_sq + wc_sq, 1e-12)
        )
        return rho_coh_sq, logl_bound, delays, fp_mat, fc_mat, tc_sky

    @staticmethod
    def _subdivide_pixels(ra_arr, dec_arr, weight_arr, indices, step):
        """Replace selected sky cells with 3x3 tangent-plane sub-grids preserving sum(w).

        Parameters
        ----------
        ra_arr : numpy.ndarray
            Current sky right ascensions (radians).
        dec_arr : numpy.ndarray
            Current sky declinations (radians).
        weight_arr : numpy.ndarray
            Current sky pixel quadrature weights.
        indices : numpy.ndarray
            Indices of coarse sky pixels to subdivide.
        step : float
            Angular step size (radians) of the 3x3 refinement sub-grid.

        Returns
        -------
        tuple of numpy.ndarray
            Refined ``(ra_arr, dec_arr, weight_arr)`` arrays.
        """
        offs = np.array([-step, 0.0, step], dtype=np.float64)
        du, dv = np.meshgrid(offs, offs, indexing="ij")
        du, dv = du.ravel(), dv.ravel()

        keep = np.ones(len(ra_arr), dtype=bool)
        keep[indices] = False
        out_ra = [ra_arr[keep]]
        out_dec = [dec_arr[keep]]
        out_weights = [weight_arr[keep]]
        for idx in indices:
            ra0, dec0, w0 = ra_arr[idx], dec_arr[idx], weight_arr[idx]
            cos_d = max(0.05, np.cos(dec0))
            out_dec.append(
                np.clip(dec0 + dv, -0.5 * np.pi + 1e-4, 0.5 * np.pi - 1e-4)
            )
            out_ra.append(np.mod(ra0 + du / cos_d, 2.0 * np.pi))
            out_weights.append(np.full(9, w0 / 9.0, dtype=np.float64))
        return (
            np.concatenate(out_ra),
            np.concatenate(out_dec),
            np.concatenate(out_weights),
        )

    def _marginalize_weighted_distance(self, x_arr, y_arr, log_weights):
        """Marginalize weighted exp(x/D - y/(2D^2)) over D_L^2 with convex pruning.

        Parameters
        ----------
        x_arr : numpy.ndarray
            Matched-filter inner products ``Re<h_unit|d>``.
        y_arr : numpy.ndarray
            Template squared norms ``<h_unit|h_unit>``.
        log_weights : numpy.ndarray
            Prior log quadrature weights across extrinsic axes.

        Returns
        -------
        tuple
            ``(ln_b, best_sky_local, best_iota)``.
        """
        shape = x_arr.shape
        x_flat = x_arr.ravel()
        y_flat = np.broadcast_to(y_arr, shape).ravel()
        lw_flat = np.broadcast_to(log_weights, shape).ravel()

        # Exact upper bound max_{D in [Dmin, Dmax]} (x/D - y/(2 D^2)) >= log_d_marg(x, y)
        d_opt = np.clip(
            y_flat / np.maximum(x_flat, 1e-12), self.dist_min_mpc, self.dist_max_mpc
        )
        ub = np.maximum(
            x_flat / d_opt - 0.5 * y_flat / (d_opt * d_opt),
            x_flat / self.dist_max_mpc - 0.5 * y_flat / (self.dist_max_mpc**2),
        )
        k_opt = np.clip(
            np.searchsorted(self.dist_grid, d_opt), 0, len(self.dist_grid) - 1
        )
        lb = (
            x_flat * self.inv_dist[k_opt]
            - 0.5 * y_flat * self.inv_dist_sq[k_opt]
            + self.log_w_dist[k_opt]
        )

        keep_mask = (ub + lw_flat >= float(np.max(lb + lw_flat)) - 35.0) | (
            ub >= float(np.max(lb)) - 10.0
        )
        keep_idx = np.flatnonzero(keep_mask)
        xm = x_flat[keep_idx]
        ym = y_flat[keep_idx]
        lwm = lw_flat[keep_idx]

        # Chunked pure-NumPy logsumexp over D_L on surviving cells
        inv_d = self.inv_dist
        inv_d2_half = 0.5 * self.inv_dist_sq
        log_d_sub = np.empty(len(keep_idx), dtype=np.float64)
        for start in range(0, len(keep_idx), 16384):
            stop = start + 16384
            li = (
                xm[start:stop, None] * inv_d
                - ym[start:stop, None] * inv_d2_half
                + self.log_w_dist
            )
            row_max = np.max(li, axis=-1)
            log_d_sub[start:stop] = row_max + np.log(
                np.sum(np.exp(li - row_max[:, None]), axis=-1)
            )

        log_post_sub = log_d_sub + lwm
        p_max = float(np.max(log_post_sub))
        ln_b = p_max + float(np.log(np.sum(np.exp(log_post_sub - p_max))))
        best_flat = int(keep_idx[int(np.argmax(log_d_sub))])
        best_unravel = np.unravel_index(best_flat, shape)
        return ln_b, int(best_unravel[0]), int(best_unravel[2])

    def _incoherent_22_evidence(self, z_series, z_start, z_dt, gram_matrices, trig_times):
        """Compute incoherent (2, 2)-only phase- and distance-marginalized logL.

        Parameters
        ----------
        z_series : dict
            Mapping ``ifo -> numpy.ndarray`` of mode inner-product slices.
        z_start : dict
            Mapping ``ifo -> float`` of slice start GPS times.
        z_dt : dict
            Mapping ``ifo -> float`` of slice sample spacings.
        gram_matrices : dict
            Mapping ``ifo -> numpy.ndarray`` of Hermitian mode Gram matrices.
        trig_times : dict
            Mapping ``ifo -> float`` of un-slid trigger GPS times.

        Returns
        -------
        tuple
            ``(total_logb, rho_incoh_22)``.
        """
        i22 = self.idx_22
        total_logb = 0.0
        rho_incoh_sq = 0.0
        for ifo in self.ifos:
            z22 = _quadratic_interp_complex(
                z_series[ifo][i22], z_start[ifo], z_dt[ifo], float(trig_times[ifo])
            )
            g22 = float(np.real(gram_matrices[ifo][i22, i22]))
            if g22 <= 0.0:
                continue
            rho_sq = float(np.abs(z22) ** 2 / g22)
            rho_incoh_sq += rho_sq
            abs_z = np.abs(z22)
            arg = abs_z * self.inv_dist
            log_i0 = np.log(i0e(arg)) + arg
            log_int = log_i0 - 0.5 * g22 * self.inv_dist_sq + self.log_w_dist
            total_logb += float(logsumexp(log_int))
        return total_logb, float(np.sqrt(max(0.0, rho_incoh_sq)))

    @staticmethod
    def _infer_slide_shifts(trig_times, slide_step, ref_ifo=None):
        """Infer discrete per-IFO slide shifts aligning triggers near ref_time.

        Parameters
        ----------
        trig_times : dict
            Mapping ``ifo -> float`` of un-slid trigger GPS times.
        slide_step : float or None
            Discrete time-slide interval in seconds.
        ref_ifo : str, optional
            Reference interferometer key. Default is ``None``.

        Returns
        -------
        tuple
            ``(shifts_dict, ref_center_time)``.
        """
        ifos = list(trig_times.keys())
        anchor = ref_ifo if (ref_ifo is not None and ref_ifo in trig_times) else ifos[-1]
        ref_t = float(trig_times[anchor])
        if slide_step is None or slide_step <= 0.0:
            return {ifo: 0.0 for ifo in ifos}, ref_t
        shifts = {}
        for ifo in ifos:
            dt_raw = float(trig_times[ifo]) - ref_t
            shifts[ifo] = np.rint(dt_raw / float(slide_step)) * float(slide_step)
        aligned = [float(trig_times[ifo]) - shifts[ifo] for ifo in ifos]
        ref_center = float(np.mean(aligned))
        return shifts, ref_center

    def evaluate_candidate(
        self,
        basis_modes,
        strain_fd,
        psd_fd,
        trig_times,
        low_freq_cutoff,
        high_freq_cutoff,
        slide_step=None,
        stage4_stat=None,
        ref_ifo=None,
    ):
        """Evaluate Stage-5 coherent + HM sky-marginalized score for a candidate.

        Parameters
        ----------
        basis_modes : dict
            Mapping ``(l, m) -> FrequencySeries`` from :meth:`generate_basis_modes`.
        strain_fd : dict
            Mapping ``ifo -> FrequencySeries`` of conditioned strain data.
        psd_fd : dict
            Mapping ``ifo -> FrequencySeries`` of PSDs matching ``strain_fd``.
        trig_times : dict
            Mapping ``ifo -> float`` of un-slid detector trigger GPS times.
        low_freq_cutoff : float or dict
            Low-frequency integration cutoff (Hz).
        high_freq_cutoff : float or dict
            High-frequency integration cutoff (Hz).
        slide_step : float, optional
            Discrete time-slide interval in seconds. Used to align time-slid
            triggers symmetrically with zero-lag triggers. Default is ``None``.
        stage4_stat : float, optional
            Stage-4 ranking statistic. If ``tail_entry_floor`` is set and
            ``stage4_stat < tail_entry_floor``, returns immediately without
            re-evaluating. Default is ``None``.
        ref_ifo : str, optional
            Anchor interferometer name used when inferring discrete time slides.
            Default is ``None`` (uses last IFO in ``trig_times``).

        Returns
        -------
        dict
            Summary dictionary containing ``evaluated``, ``ln_B_coh_hm``,
            ``ln_B_coh_22``, ``ln_B_incoh_22``, ``delta_ln_B_coh22``,
            ``delta_ln_B_hm``, ``delta_ln_B_total``, ``rho_coh_22``,
            ``rho_incoh_22``, ``rho_null_22``, ``rho_coh_phys_22``,
            ``rho_null_phys_22``, ``rho_coh_hm``, ``maxl_ra``, ``maxl_dec``,
            ``maxl_cos_iota``, and (when ``stage4_stat`` is provided)
            ``stat5`` and ``delta_stat``.
        """
        if (
            self.tail_entry_floor is not None
            and stage4_stat is not None
            and float(stage4_stat) < self.tail_entry_floor
        ):
            return {
                "evaluated": False,
                "stat5": float(stage4_stat),
                "delta_stat": 0.0,
            }

        slide_shifts, ref_time = self._infer_slide_shifts(
            trig_times, slide_step, ref_ifo=ref_ifo
        )
        z_series, z_start, z_dt, gram_matrices = self.compute_mode_inner_products(
            basis_modes,
            strain_fd,
            psd_fd,
            trig_times,
            low_freq_cutoff,
            high_freq_cutoff,
        )

        ln_b_incoh_22, rho_incoh_22 = self._incoherent_22_evidence(
            z_series, z_start, z_dt, gram_matrices, trig_times
        )

        # Fast coarse sky-pruning pass via 2-polarization dominant-mode coherent bound
        i22 = self.idx_22
        n_det = len(self.ifos)
        g22_vec = np.array(
            [np.real(gram_matrices[ifo][i22, i22]) for ifo in self.ifos],
            dtype=np.float64,
        )
        _, logl_bound, _, _, _, _ = self._eval_22_sky_bound(
            self.sky_ra,
            self.sky_dec,
            ref_time,
            trig_times,
            slide_shifts,
            z_series,
            z_start,
            z_dt,
            g22_vec,
        )
        max_bound = float(np.max(logl_bound))
        active_idx = np.flatnonzero(logl_bound >= max_bound - self.sky_delta_logl_cut)
        if len(active_idx) > self.max_active_sky:
            top_order = np.argsort(logl_bound[active_idx])[::-1][: self.max_active_sky]
            active_idx = active_idx[top_order]
        elif len(active_idx) == 0:
            active_idx = np.array([int(np.argmax(logl_bound))], dtype=np.int64)

        # 2-level greedy hierarchical sky refinement across top coarse islands (12 covers mirrors)
        ra_act = self.sky_ra[active_idx]
        dec_act = self.sky_dec[active_idx]
        w_act = self.sky_weights[active_idx]
        if len(ra_act) > 0 and self.sky_points >= 192:
            step1 = np.sqrt(4.0 * np.pi / float(self.sky_points)) / 3.0
            coarse_indices = np.argsort(logl_bound[active_idx])[::-1][
                : min(12, len(active_idx))
            ]
            ra_act, dec_act, w_act = self._subdivide_pixels(
                ra_act, dec_act, w_act, coarse_indices, step1
            )
            _, bound_l1, _, _, _, _ = self._eval_22_sky_bound(
                ra_act,
                dec_act,
                ref_time,
                trig_times,
                slide_shifts,
                z_series,
                z_start,
                z_dt,
                g22_vec,
            )
            level1_indices = np.argsort(bound_l1)[::-1][: min(4, len(bound_l1))]
            ra_act, dec_act, w_act = self._subdivide_pixels(
                ra_act, dec_act, w_act, level1_indices, step1 / 3.0
            )

        rho_coh_22_sq_ref, _, delays_act, fp_act, fc_act, tc_act = (
            self._eval_22_sky_bound(
                ra_act,
                dec_act,
                ref_time,
                trig_times,
                slide_shifts,
                z_series,
                z_start,
                z_dt,
                g22_vec,
            )
        )
        n_act = len(ra_act)
        log_w_sky_act = np.log(w_act)

        # Interpolate all M modes at refined active sky pixels x dt_grid: (N_d, S_act, K_dt, M)
        n_dt = len(self.dt_grid)
        n_modes = len(self.modes)
        z_act = np.zeros((n_det, n_act, n_dt, n_modes), dtype=np.complex128)
        for d_idx, ifo in enumerate(self.ifos):
            t_query = (
                tc_act[:, None]
                + delays_act[ifo][:, None]
                + self.dt_grid[None, :]
                + slide_shifts[ifo]
            )
            z_ifo = z_series[ifo]
            for mode_idx in range(n_modes):
                z_act[d_idx, :, :, mode_idx] = _quadratic_interp_complex(
                    z_ifo[mode_idx], z_start[ifo], z_dt[ifo], t_query
                )

        res_hm = self._eval_grid_subset(
            z_act, gram_matrices, fp_act, fc_act, log_w_sky_act, mode_indices=None
        )
        res_22 = self._eval_grid_subset(
            z_act, gram_matrices, fp_act, fc_act, log_w_sky_act, mode_indices=(i22,)
        )

        # Coherent / null SNR diagnostics
        best_sky_local = int(res_hm["best_sky_local"])
        rho_coh_22 = float(np.sqrt(max(0.0, float(np.max(rho_coh_22_sq_ref)))))
        rho_null_22 = float(np.sqrt(max(0.0, rho_incoh_22**2 - rho_coh_22**2)))
        rho_coh_phys_22 = float(res_22["max_rho_mf"])
        rho_null_phys_22 = float(
            np.sqrt(max(0.0, rho_incoh_22**2 - rho_coh_phys_22**2))
        )

        delta_coh22 = res_22["ln_B"] - ln_b_incoh_22
        delta_hm = res_hm["ln_B"] - res_22["ln_B"]

        # Tail-preserving Stage-5 ranking statistic increment
        if stage4_stat is not None and self.gap_cut is not None:
            w_clean = float(
                np.clip(self.gap_cut - (rho_incoh_22 - float(stage4_stat)), 0.0, 1.0)
            )
        else:
            w_clean = 1.0
        d_hm = max(0.0, delta_hm - self.hm_threshold)
        drho = rho_coh_phys_22 - rho_incoh_22
        d_coh = max(0.0, drho - self.coh_threshold)
        d_neg = max(0.0, (-drho) - self.incoh_threshold)
        if n_det >= 3:
            rho_null_eff = rho_null_22 / float(
                np.sqrt(1.0 + (0.05 * rho_incoh_22) ** 2)
            )
            null3 = max(0.0, rho_null_eff - self.null3_threshold) ** 2
        else:
            null3 = 0.0

        delta_total = (
            w_clean * (self.hm_weight * d_hm + self.coh_weight * d_coh)
            - self.incoh_weight * d_neg
            - self.null3_weight * null3
        )
        if self.delta_stat_clip is not None:
            delta_total = float(
                np.clip(delta_total, self.delta_stat_clip[0], self.delta_stat_clip[1])
            )

        out = {
            "evaluated": True,
            "ln_B_coh_hm": res_hm["ln_B"],
            "ln_B_coh_22": res_22["ln_B"],
            "ln_B_incoh_22": ln_b_incoh_22,
            "delta_ln_B_coh22": delta_coh22,
            "delta_ln_B_hm": delta_hm,
            "delta_ln_B_total": delta_total,
            "rho_coh_22": rho_coh_22,
            "rho_incoh_22": rho_incoh_22,
            "rho_null_22": rho_null_22,
            "rho_coh_phys_22": rho_coh_phys_22,
            "rho_null_phys_22": rho_null_phys_22,
            "rho_coh_hm": res_hm["max_rho_mf"],
            "maxl_ra": float(ra_act[best_sky_local]),
            "maxl_dec": float(dec_act[best_sky_local]),
            "maxl_cos_iota": float(self.cos_iota[res_hm["best_iota"]]),
        }
        if stage4_stat is not None:
            stat5 = float(stage4_stat) + delta_total
            if self.tail_entry_floor is not None:
                stat5 = max(self.tail_entry_floor, stat5)
            out["stat5"] = stat5
            out["delta_stat"] = stat5 - float(stage4_stat)
        return out

    def _eval_grid_subset(
        self, z_act, gram_matrices, fp_act, fc_act, log_w_sky_act, mode_indices=None
    ):
        """Evaluate vectorized sky x dt x iota x psi x phi x D_L integral.

        Parameters
        ----------
        z_act : numpy.ndarray
            Complex mode inner products over active sky pixels and time grid.
        gram_matrices : dict
            Mapping ``ifo -> numpy.ndarray`` of Hermitian mode Gram matrices.
        fp_act : numpy.ndarray
            Plus antenna patterns over detectors and active sky pixels.
        fc_act : numpy.ndarray
            Cross antenna patterns over detectors and active sky pixels.
        log_w_sky_act : numpy.ndarray
            Prior log sky weights for active pixels.
        mode_indices : sequence of int, optional
            Subset of mode indices to evaluate. Default is ``None`` (all modes).

        Returns
        -------
        dict
            Evidence and maximum-likelihood summary dictionary.
        """
        # Select mode weights and inner products for full-HM or (2, 2)-only pass
        if mode_indices is None:
            idx = slice(None)
            ap = self.amp_plus
            ac = self.amp_cross
            pf = self.phase_factor
        else:
            idx = list(mode_indices)
            ap = self.amp_plus[:, idx]
            ac = self.amp_cross[:, idx]
            pf = self.phase_factor[:, idx]

        pf_conj = np.conj(pf)
        z_sub = z_act[..., idx]

        alpha = np.zeros(
            (z_act.shape[1], z_act.shape[2], self.iota_points, self.phi_points),
            dtype=np.float64,
        )
        beta = np.zeros_like(alpha)
        h00 = np.zeros(
            (z_act.shape[1], self.iota_points, self.phi_points), dtype=np.float64
        )
        h11 = np.zeros_like(h00)
        h01 = np.zeros_like(h00)

        # Accumulate psi=0 and psi=pi/4 basis projections and quadratic norms across detectors
        for d_idx, ifo in enumerate(self.ifos):
            gd = (
                gram_matrices[ifo][np.ix_(idx, idx)]
                if mode_indices is not None
                else gram_matrices[ifo]
            )
            fp_d = fp_act[d_idx]
            fc_d = fc_act[d_idx]

            w0_sj = (
                fp_d[:, None, None] * ap[None, :, :]
                - 1j * fc_d[:, None, None] * ac[None, :, :]
            )
            w1_sj = (
                fc_d[:, None, None] * ap[None, :, :]
                + 1j * fp_d[:, None, None] * ac[None, :, :]
            )

            alpha += np.real(
                np.einsum("sja,qa,ska->skjq", np.conj(w0_sj), pf_conj, z_sub[d_idx])
            )
            beta += np.real(
                np.einsum("sja,qa,ska->skjq", np.conj(w1_sj), pf_conj, z_sub[d_idx])
            )

            w0_sq = w0_sj[:, :, None, :] * pf[None, None, :, :]
            w1_sq = w1_sj[:, :, None, :] * pf[None, None, :, :]
            gw0 = np.einsum("ab,sjqb->sjqa", gd, w0_sq)
            gw1 = np.einsum("ab,sjqb->sjqa", gd, w1_sq)
            h00 += np.real(np.sum(np.conj(w0_sq) * gw0, axis=-1))
            h11 += np.real(np.sum(np.conj(w1_sq) * gw1, axis=-1))
            h01 += np.real(np.sum(np.conj(w0_sq) * gw1, axis=-1))

        # Rotate into full polarization grid and marginalize over volumetric distance prior
        c2 = self.cos2psi[None, None, None, :, None]
        s2 = self.sin2psi[None, None, None, :, None]
        x_full = c2 * alpha[..., None, :] + s2 * beta[..., None, :]
        y_full = (
            (c2 * c2) * h00[:, None, :, None, :]
            + (s2 * s2) * h11[:, None, :, None, :]
            + (2.0 * c2 * s2) * h01[:, None, :, None, :]
        )
        y_full = np.maximum(y_full, 1e-12)

        rho_mf_sq = np.where(x_full > 0.0, (x_full * x_full) / y_full, 0.0)
        max_rho_mf = float(np.sqrt(np.max(rho_mf_sq)))

        log_weights = (
            log_w_sky_act[:, None, None, None, None]
            + self.log_w_dt[None, :, None, None, None]
            + self.log_w_iota[None, None, :, None, None]
            + self.log_w_psi[None, None, None, :, None]
            + self.log_w_phi[None, None, None, None, :]
        )
        ln_b, best_sky_local, best_iota = self._marginalize_weighted_distance(
            x_full, y_full, log_weights
        )
        return {
            "ln_B": ln_b,
            "max_rho_mf": max_rho_mf,
            "best_sky_local": best_sky_local,
            "best_iota": best_iota,
        }
