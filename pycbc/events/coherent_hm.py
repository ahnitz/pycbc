# Copyright (C) 2026 Alexander Harvey Nitz
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation; either version 3 of the License, or (at your
# option) any later version.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# General Public License for more details.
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
from pycbc.events.coherent import coherent_snr, get_projection_matrix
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
            / np.sqrt(np.pi)
            * (2.0 * np.polynomial.hermite.hermgauss(61)[0] ** 2)
            / (
                1.0
                + (
                    np.sqrt(2.0) * np.polynomial.hermite.hermgauss(61)[0] / _HYPERBOLIC_DELTA
                )
                ** 2
            )
        )
    )
)


def _quadratic_interp_complex(series, start_time, dt, query_times):
    """Interpolate complex time series at ``query_times`` with 3-point Lagrange.

    Parameters
    ----------
    series : numpy.ndarray
        Complex inner-product time-series slice.
    start_time : float
        GPS timestamp of ``series[0]``.
    dt : float
        Sample spacing in seconds.
    query_times : float or numpy.ndarray
        Target GPS times at which to evaluate the interpolant.

    Returns
    -------
    numpy.ndarray
        Interpolated complex values (``0.0 + 0.0j`` outside valid bounds).
    """
    pos = (np.asarray(query_times, dtype=np.float64) - float(start_time)) / float(dt)
    n_len = len(series)
    idx0 = np.rint(pos).astype(np.int64)
    in_bounds = (idx0 >= 1) & (idx0 <= n_len - 2)
    idx_safe = np.clip(idx0, 1, n_len - 2)
    frac = pos - idx_safe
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
        Number of isotropic Fibonacci sky grid points. Default is ``768``.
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
        candidates when instantiated directly; CLI disables Stage 5 when omitted).
    max_stat : float, optional
        Optional upper Stage-4 ranking statistic ceiling at or above which
        candidates pass through unchanged. Default is ``None`` (no upper cutoff).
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
        ``null3_threshold`` in SNR-normalized 2-pol null SNR. Default is ``0.35``.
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
        sky_points=768,
        iota_points=11,
        psi_points=12,
        phi_points=16,
        dt_half_window=0.006,
        dt_points=5,
        dist_min_mpc=10.0,
        dist_max_mpc=10000.0,
        dist_points=32,
        tail_entry_floor=None,
        max_stat=None,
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
        if (2, 2) not in self.modes:
            raise ValueError("Mode list must contain (2, 2)")
        self.idx_22 = self.modes.index((2, 2))
        self.sky_points = int(sky_points)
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
        self.max_stat = None if max_stat is None else float(max_stat)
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

        # Isotropic Fibonacci sky grid on S^2
        idx_sky = np.arange(self.sky_points, dtype=np.float64) + 0.5
        golden = 0.5 * (1.0 + np.sqrt(5.0))
        self.sky_ra = np.mod(2.0 * np.pi * idx_sky / golden, 2.0 * np.pi)
        self.sky_dec = np.arcsin(np.clip(1.0 - 2.0 * idx_sky / float(self.sky_points), -1.0, 1.0))
        self.log_w_sky = np.full(self.sky_points, -np.log(float(self.sky_points)))

        # Gauss-Lobatto quadrature on cos(iota) in [-1, 1] and mode inclination factors
        if self.iota_points < 2:
            raise ValueError("iota_points must be >= 2 for Gauss-Lobatto quadrature")
        if self.iota_points == 2:
            cos_iota = np.array([-1.0, 1.0], dtype=np.float64)
            gl_w = np.array([1.0, 1.0], dtype=np.float64)
        else:
            deg = self.iota_points - 1
            coeffs = [0.0] * deg + [1.0]
            interior = np.polynomial.legendre.legroots(np.polynomial.legendre.legder(coeffs))
            cos_iota = np.concatenate(([-1.0], interior, [1.0]))
            gl_w = 2.0 / (deg * (deg + 1) * np.polynomial.legendre.legval(cos_iota, coeffs) ** 2)
        self.cos_iota = cos_iota
        self.log_w_iota = np.log(0.5 * gl_w)
        self.amp_plus = np.zeros((self.iota_points, len(self.modes)), dtype=np.float64)
        self.amp_cross = np.zeros((self.iota_points, len(self.modes)), dtype=np.float64)
        for j_inc, inc in enumerate(np.arccos(np.clip(cos_iota, -1.0, 1.0))):
            for mode_idx, (l_idx, m_idx) in enumerate(self.modes):
                gp = get_glm(l_idx, m_idx, float(inc))
                gm = get_glm(l_idx, -m_idx, float(inc))
                sign_l = -1.0 if (l_idx % 2) else 1.0
                self.amp_plus[j_inc, mode_idx] = 0.5 * (gp + sign_l * gm)
                self.amp_cross[j_inc, mode_idx] = 0.5 * (gp - sign_l * gm)

        # Polarization, phase, arrival-time offset, and volumetric distance grids
        psi = np.linspace(0.0, np.pi, self.psi_points, endpoint=False)
        self.cos2psi = np.cos(2.0 * psi)
        self.sin2psi = np.sin(2.0 * psi)
        self.log_w_psi = np.full(self.psi_points, -np.log(self.psi_points))

        phi = np.linspace(0.0, 2.0 * np.pi, self.phi_points, endpoint=False)
        self.log_w_phi = np.full(self.phi_points, -np.log(self.phi_points))
        m_arr = np.array([m_idx for _, m_idx in self.modes], dtype=np.float64)
        self.phase_factor = ((-1j) ** m_arr[None, :]) * np.exp(1j * phi[:, None] * m_arr[None, :])

        if self.dt_points == 1:
            self.dt_grid = np.array([0.0], dtype=np.float64)
            self.log_w_dt = np.array([0.0], dtype=np.float64)
        else:
            self.dt_grid = np.linspace(-self.dt_half_window, self.dt_half_window, self.dt_points)
            dt_w = np.ones(self.dt_points, dtype=np.float64)
            dt_w[0] = dt_w[-1] = 0.5
            self.log_w_dt = np.log(dt_w / dt_w.sum())

        u_nodes, u_weights = np.polynomial.legendre.leggauss(self.dist_points)
        ln_dmin, ln_dmax = np.log(self.dist_min_mpc), np.log(self.dist_max_mpc)
        half_span = 0.5 * (ln_dmax - ln_dmin)
        dist_grid = np.exp(0.5 * (ln_dmax + ln_dmin) + half_span * u_nodes)
        self.inv_dist = 1.0 / dist_grid
        self.inv_dist_sq = self.inv_dist**2
        raw_w = u_weights * half_span * 3.0 * (dist_grid**3) / (self.dist_max_mpc**3 - self.dist_min_mpc**3)
        self.log_w_dist = np.log(raw_w / np.sum(raw_w))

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
            default=768,
            help="Number of isotropic sky quadrature points [default=768].",
        )
        group.add_argument(
            "--stage5-tail-entry-floor",
            type=float,
            default=None,
            help="Symmetric Stage-4 statistic floor to enter Stage 5. "
            "Default is None (disabled).",
        )
        group.add_argument(
            "--stage5-max-stat",
            type=float,
            default=None,
            help="Optional upper Stage-4 statistic ceiling above which "
            "candidates pass through untouched [default=None (no upper cutoff)].",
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
            Parsed CLI arguments containing options from :meth:`insert_option_group`.
        ifos : sequence of str
            Detector names for the target network.

        Returns
        -------
        CoherentHMFollowup or None
            Configured instance, or ``None`` if ``stage5_tail_entry_floor`` is ``None``.
        """
        if args.stage5_tail_entry_floor is None:
            return None
        return cls(
            ifos=ifos,
            approximant=args.stage5_approximant,
            sky_points=args.stage5_sky_points,
            tail_entry_floor=args.stage5_tail_entry_floor,
            max_stat=args.stage5_max_stat,
            hm_weight=args.stage5_hm_weight,
            coh_weight=args.stage5_coh_weight,
        )

    @staticmethod
    def compute_symmetric_stopping_floor(
        bg_stats,
        target_bg_stat=None,
        target_ifar_yr=None,
        bg_time_sec=None,
        decimation_factors=None,
        delta_stat_clip=(-4.0, 5.0),
    ):
        """Determine symmetric Stage-5 stopping floor strictly from time-slide background.

        Parameters
        ----------
        bg_stats : array_like
            Stage-4 ranking statistic array from time-slide background only.
        target_bg_stat : float, optional
            Target Stage-4/5 ranking threshold ``S_target_bg``. If ``None``,
            inferred from ``target_ifar_yr`` and ``bg_time_sec``. Default is ``None``.
        target_ifar_yr : float, optional
            Target background IFAR (years) used when ``target_bg_stat`` is ``None``.
        bg_time_sec : float, optional
            Total background live time (seconds) matching ``bg_stats``.
        decimation_factors : array_like, optional
            Per-event decimation weights matching ``bg_stats``. Default is ``None``.
        delta_stat_clip : tuple of (float, float), optional
            Stage-5 statistic bounds ``(clip_low, clip_high)``. Default is ``(-4.0, 5.0)``.

        Returns
        -------
        float
            Symmetric stopping floor ``S_floor = S_target_bg - max(0, clip_high)``.
        """
        bg_arr = np.asarray(bg_stats, dtype=np.float64)
        if len(bg_arr) == 0:
            raise ValueError("bg_stats cannot be empty when computing stopping floor")
        if target_bg_stat is None:
            if target_ifar_yr is None or bg_time_sec is None:
                raise ValueError("Provide target_bg_stat or both target_ifar_yr and bg_time_sec")
            dec_arr = (
                np.ones(len(bg_arr), dtype=np.float64)
                if decimation_factors is None
                else np.asarray(decimation_factors, dtype=np.float64)
            )
            order = np.argsort(bg_arr)[::-1]
            far_hz = np.cumsum(dec_arr[order]) / float(bg_time_sec)
            valid = np.flatnonzero(far_hz <= 1.0 / (float(target_ifar_yr) * 86400.0 * 365.25))
            resolved_target = float(bg_arr[order[0 if len(valid) == 0 else int(valid[-1])]])
        else:
            resolved_target = float(target_bg_stat)
        return resolved_target - max(0.0, float(delta_stat_clip[1]))

    @staticmethod
    def order_candidates_banded(
        stats,
        gps_times,
        band_edges=(14.0, 12.0, 10.5, 9.5, 8.5, 7.5),
        block_sec=4096.0,
    ):
        """Order candidates in descending stat bands and ascending GPS/frame blocks.

        Parameters
        ----------
        stats : array_like
            Stage-4 ranking statistic array.
        gps_times : array_like
            Candidate GPS timestamps used for sequential frame locality.
        band_edges : sequence of float, optional
            Descending Stage-4 band boundaries. Default is
            ``(14.0, 12.0, 10.5, 9.5, 8.5, 7.5)``.
        block_sec : float, optional
            Frame cache block size in seconds within each band. Default is ``4096.0``.

        Returns
        -------
        numpy.ndarray
            Permutation array ordering candidates top-down by band and monotonically
            by ``(frame_block, gps_time)`` within each band.
        """
        stat_arr = np.asarray(stats, dtype=np.float64)
        time_arr = np.asarray(gps_times, dtype=np.float64)
        if len(stat_arr) != len(time_arr):
            raise ValueError("stats and gps_times must have identical length")
        if len(stat_arr) == 0:
            return np.zeros(0, dtype=np.int64)
        edges_desc = sorted((float(e) for e in band_edges), reverse=True)
        band_id = np.full(len(stat_arr), len(edges_desc), dtype=np.int64)
        for b_idx in range(len(edges_desc) - 1, -1, -1):
            band_id[stat_arr >= edges_desc[b_idx]] = b_idx
        block_id = (
            np.floor(time_arr / float(block_sec)).astype(np.int64)
            if (block_sec is not None and float(block_sec) > 0.0)
            else np.zeros(len(stat_arr), dtype=np.int64)
        )
        return np.lexsort((time_arr, block_id, band_id))

    @staticmethod
    def condition_strain_and_psd(
        strain_ts,
        psd_fs,
        low_freq_cutoff,
        high_freq_cutoff,
        td_prefilter="hyperbolic",
        edge_taper_seconds=2.0,
    ):
        """Apply PSD truncation, window taper, and optional hyperbolic TD prefilter.

        Parameters
        ----------
        strain_ts : pycbc.types.TimeSeries
            Conditioned detector strain time series for the candidate window.
        psd_fs : pycbc.types.FrequencySeries
            Noise power spectral density estimate.
        low_freq_cutoff : float
            Low-frequency integration bound (Hz).
        high_freq_cutoff : float
            High-frequency integration bound (Hz).
        td_prefilter : str, optional
            Time-domain whitened prefilter mode (``"hyperbolic"`` or ``"none"``).
            Default is ``"hyperbolic"``.
        edge_taper_seconds : float, optional
            Cosine taper width applied at both ends of ``strain_ts``. Default is ``2.0``.

        Returns
        -------
        tuple of (pycbc.types.FrequencySeries, pycbc.types.FrequencySeries)
            Conditioned strain frequency series and matched truncated PSD.
        """
        # Interpolate PSD to exact Nyquist length and sanitize before truncation
        win_df = 1.0 / float(strain_ts.duration)
        psd_interp = interpolate(psd_fs, win_df, length=len(strain_ts) // 2 + 1)
        psd_raw = np.asarray(psd_interp.numpy(), dtype=np.float64).copy()
        pos_raw = np.isfinite(psd_raw) & (psd_raw > 0.0)
        psd_raw[~pos_raw] = float(np.min(psd_raw[pos_raw])) if np.any(pos_raw) else 1e-48
        psd_clean = inverse_spectrum_truncation(
            FrequencySeries(psd_raw, delta_f=win_df, copy=False),
            min(16 * int(round(1.0 / float(strain_ts.delta_t))), len(strain_ts) // 2),
            low_frequency_cutoff=float(low_freq_cutoff),
        )
        psd_arr = psd_clean.numpy()
        pos_bins = np.isfinite(psd_arr) & (psd_arr > 0.0)
        psd_arr[~pos_bins] = float(np.min(psd_arr[pos_bins])) if np.any(pos_bins) else 1e-48

        # Taper float64 strain window and apply optional hyperbolic whitened prefilter
        arr_t = np.asarray(strain_ts.numpy(), dtype=np.float64).copy()
        if edge_taper_seconds > 0.0:
            nt = min(len(arr_t) // 8, int(round(float(edge_taper_seconds) / float(strain_ts.delta_t))))
            if nt > 0:
                taper = 0.5 * (1.0 - np.cos(np.pi * np.arange(nt) / nt))
                arr_t[:nt] *= taper
                arr_t[-nt:] *= taper[::-1]

        data_fs = TimeSeries(arr_t, delta_t=float(strain_ts.delta_t), epoch=strain_ts.start_time).to_frequencyseries()
        if td_prefilter == "hyperbolic":
            arr_f = data_fs.numpy().copy()
            freqs = data_fs.sample_frequencies.numpy()
            band = (freqs >= float(low_freq_cutoff)) & (freqs <= float(high_freq_cutoff)) & (psd_arr > 0.0)
            if np.any(band):
                td_norm = float(np.sqrt(np.sum(band) * float(data_fs.delta_f)))
                w_fd = np.zeros_like(arr_f)
                w_fd[band] = arr_f[band] / np.sqrt(psd_arr[band])
                w_ts = FrequencySeries(w_fd, delta_f=data_fs.delta_f, copy=False).to_timeseries().numpy() / td_norm
                w_ts = w_ts / np.sqrt(1.0 + (w_ts / _HYPERBOLIC_DELTA) ** 2) / _HYPERBOLIC_SIGMA
                w_back = TimeSeries(w_ts * td_norm, delta_t=float(strain_ts.delta_t), copy=False).to_frequencyseries().numpy()
                arr_f[band] = w_back[band] * np.sqrt(psd_arr[band])
            data_fs = FrequencySeries(arr_f, delta_f=data_fs.delta_f, epoch=data_fs.epoch)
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
            Frequency grid spacing (Hz).
        f_lower : float
            Waveform starting frequency (Hz).
        f_final : float
            Waveform ending frequency (Hz).

        Returns
        -------
        dict
            Mapping ``(l, m) -> pycbc.types.FrequencySeries`` for each mode.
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
            mode_array=[list(m) for m in self.modes],
        )
        return {
            mode: FrequencySeries(
                2.0 * np.conj(raw_modes[mode][0].numpy()),
                delta_f=float(raw_modes[mode][0].delta_f),
                epoch=raw_modes[mode][0].epoch,
                copy=False,
            )
            for mode in self.modes
        }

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
            Half-width in seconds around ``trig_times[ifo]``. Default is ``0.05``.

        Returns
        -------
        tuple
            ``(z_series, z_start, z_dt, gram_matrices)`` dictionaries keyed by IFO.
        """
        z_series, z_start, z_dt, gram_matrices = {}, {}, {}, {}
        for ifo in self.ifos:
            d_fs = strain_fd[ifo]
            psd_fs = psd_fd[ifo]
            df, flen, epoch = float(d_fs.delta_f), len(d_fs), float(d_fs.epoch)
            n_time = 2 * (flen - 1)
            dt = 1.0 / (n_time * df)
            if d_fs.dtype != np.complex128:
                d_fs = FrequencySeries(np.asarray(d_fs.numpy(), dtype=np.complex128), delta_f=df, epoch=epoch, copy=False)

            f_lo = float(low_freq_cutoff[ifo]) if isinstance(low_freq_cutoff, dict) else float(low_freq_cutoff)
            f_hi = float(high_freq_cutoff[ifo]) if isinstance(high_freq_cutoff, dict) else float(high_freq_cutoff)
            kmin, kmax = get_cutoff_indices(f_lo, f_hi, df, n_time)
            kmin, kmax = max(1, int(kmin)), min(flen, int(kmax))
            inv_psd_band = 1.0 / psd_fs.numpy()[kmin:kmax]
            h_band = np.zeros((len(self.modes), kmax - kmin), dtype=np.complex128)
            z_slices = []
            slice_start_time = None

            # Compute <H_a | d>(t) via matched_filter_core and slice around trig_times[ifo]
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
                    h_aligned, d_fs, psd=psd_fs, low_frequency_cutoff=f_lo, high_frequency_cutoff=f_hi
                )
                half_idx = int(np.ceil(window_half_sec / dt)) + 4
                c_idx = int(np.round((float(trig_times[ifo]) - epoch) / dt))
                rolled = np.roll((4.0 * df) * snr_raw.numpy(), (n_time // 2) - c_idx)
                z_slices.append(rolled[(n_time // 2) - half_idx : (n_time // 2) + half_idx + 1])
                if slice_start_time is None:
                    slice_start_time = epoch + (c_idx - half_idx) * dt

            z_series[ifo] = np.stack(z_slices, axis=0)
            z_start[ifo] = float(slice_start_time)
            z_dt[ifo] = float(dt)
            gram_matrices[ifo] = 4.0 * df * np.einsum("ak,bk->ab", np.conj(h_band), h_band * inv_psd_band[None, :])

        return z_series, z_start, z_dt, gram_matrices

    def _eval_grid_subset(self, z_grid, gram_matrices, fp_mat, fc_mat, mode_indices=None, log_sky_weight=None):
        """Evaluate vectorized sky x dt x iota x psi x phi x D_L evidence integral.

        Parameters
        ----------
        z_grid : numpy.ndarray
            Complex mode inner products over sky grid and time offset grid.
        gram_matrices : dict
            Mapping ``ifo -> numpy.ndarray`` of Hermitian mode Gram matrices.
        fp_mat : numpy.ndarray
            Plus antenna patterns of shape ``(n_det, sky_points)``.
        fc_mat : numpy.ndarray
            Cross antenna patterns of shape ``(n_det, sky_points)``.
        mode_indices : sequence of int, optional
            Subset of mode indices to evaluate. Default is ``None`` (all modes).
        log_sky_weight : float, optional
            Log sky-pixel prior weight override. Default is ``None`` (coarse grid).

        Returns
        -------
        dict
            Evidence and maximum-likelihood summary dictionary.
        """
        idx = slice(None) if mode_indices is None else list(mode_indices)
        ap = self.amp_plus if mode_indices is None else self.amp_plus[:, idx]
        ac = self.amp_cross if mode_indices is None else self.amp_cross[:, idx]
        pf = self.phase_factor if mode_indices is None else self.phase_factor[:, idx]
        pf_conj = np.conj(pf)
        z_sub = z_grid[..., idx]

        n_sky, n_dt = z_grid.shape[1], z_grid.shape[2]
        alpha = np.zeros((n_sky, n_dt, self.iota_points, self.phi_points), dtype=np.float64)
        beta = np.zeros_like(alpha)
        h00 = np.zeros((n_sky, self.iota_points, self.phi_points), dtype=np.float64)
        h11 = np.zeros_like(h00)
        h01 = np.zeros_like(h00)

        # Accumulate psi=0 and psi=pi/4 network inner products and Gram norms
        for d_idx, ifo in enumerate(self.ifos):
            gd = gram_matrices[ifo] if mode_indices is None else gram_matrices[ifo][np.ix_(idx, idx)]
            w0_sj = fp_mat[d_idx][:, None, None] * ap[None] - 1j * fc_mat[d_idx][:, None, None] * ac[None]
            w1_sj = fc_mat[d_idx][:, None, None] * ap[None] + 1j * fp_mat[d_idx][:, None, None] * ac[None]
            alpha += np.real(np.einsum("sja,qa,ska->skjq", np.conj(w0_sj), pf_conj, z_sub[d_idx]))
            beta += np.real(np.einsum("sja,qa,ska->skjq", np.conj(w1_sj), pf_conj, z_sub[d_idx]))
            w0_sq = w0_sj[:, :, None, :] * pf[None, None]
            w1_sq = w1_sj[:, :, None, :] * pf[None, None]
            h00 += np.real(np.sum(np.conj(w0_sq) * np.einsum("ab,sjqb->sjqa", gd, w0_sq), axis=-1))
            h11 += np.real(np.sum(np.conj(w1_sq) * np.einsum("ab,sjqb->sjqa", gd, w1_sq), axis=-1))
            h01 += np.real(np.sum(np.conj(w0_sq) * np.einsum("ab,sjqb->sjqa", gd, w1_sq), axis=-1))

        # Rotate across polarization grid and marginalize over volumetric D_L^2 prior
        c2 = self.cos2psi[None, None, None, :, None]
        s2 = self.sin2psi[None, None, None, :, None]
        x_full = c2 * alpha[..., None, :] + s2 * beta[..., None, :]
        y_full = np.maximum(
            (c2 * c2) * h00[:, None, :, None, :]
            + (s2 * s2) * h11[:, None, :, None, :]
            + (2.0 * c2 * s2) * h01[:, None, :, None, :],
            1e-12,
        )
        max_rho_mf = float(np.sqrt(np.max(np.where(x_full > 0.0, (x_full * x_full) / y_full, 0.0))))

        log_d = np.empty_like(x_full)
        inv_d, inv_d2_half = self.inv_dist, 0.5 * self.inv_dist_sq
        for s0 in range(0, n_sky, 64):
            s1 = s0 + 64
            li = x_full[s0:s1, ..., None] * inv_d - y_full[s0:s1, ..., None] * inv_d2_half + self.log_w_dist
            lmax = np.max(li, axis=-1)
            log_d[s0:s1] = lmax + np.log(np.sum(np.exp(li - lmax[..., None]), axis=-1))

        sky_w = float(self.log_w_sky[0]) if log_sky_weight is None else float(log_sky_weight)
        log_post = (
            log_d
            + sky_w
            + self.log_w_dt[None, :, None, None, None]
            + self.log_w_iota[None, None, :, None, None]
            + self.log_w_psi[None, None, None, :, None]
            + self.log_w_phi[None, None, None, None, :]
        )
        best_flat = int(np.argmax(log_d))
        best_idx = np.unravel_index(best_flat, x_full.shape)
        return {
            "ln_B": float(logsumexp(log_post)),
            "max_rho_mf": max_rho_mf,
            "best_sky": int(best_idx[0]),
            "best_dt": int(best_idx[1]),
            "best_iota": int(best_idx[2]),
        }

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
            Discrete time-slide interval in seconds. Default is ``None``.
        stage4_stat : float, optional
            Stage-4 ranking statistic. Returns immediately if outside
            ``[tail_entry_floor, max_stat)``. Default is ``None``.
        ref_ifo : str, optional
            Anchor interferometer for discrete time slides. Default is ``None``.

        Returns
        -------
        dict
            Summary dictionary with ``evaluated``, evidence ratios, coherent/null
            SNR diagnostics, MAP extrinsic estimates, and ``stat5``/``delta_stat``.
        """
        if stage4_stat is not None and (
            (self.tail_entry_floor is not None and float(stage4_stat) < self.tail_entry_floor)
            or (self.max_stat is not None and float(stage4_stat) >= self.max_stat)
        ):
            return {"evaluated": False, "stat5": float(stage4_stat), "delta_stat": 0.0}

        # Guard against non-finite strain/PSD samples (e.g. GWOSC data dropouts near boundaries)
        for ifo in self.ifos:
            if not (np.all(np.isfinite(strain_fd[ifo].numpy())) and np.all(np.isfinite(psd_fd[ifo].numpy()))):
                s4_val = 0.0 if stage4_stat is None else float(stage4_stat)
                return {"evaluated": False, "stat5": s4_val, "delta_stat": 0.0}

        # Infer discrete per-IFO time-slide shifts identically on slide==0 and slide!=0
        anchor = ref_ifo if (ref_ifo is not None and ref_ifo in trig_times) else self.ifos[-1]
        ref_t = float(trig_times[anchor])
        if slide_step is None or slide_step <= 0.0:
            slide_shifts = {ifo: 0.0 for ifo in self.ifos}
            ref_time = ref_t
        else:
            slide_shifts = {
                ifo: np.rint((float(trig_times[ifo]) - ref_t) / float(slide_step)) * float(slide_step)
                for ifo in self.ifos
            }
            ref_time = float(np.mean([float(trig_times[ifo]) - slide_shifts[ifo] for ifo in self.ifos]))

        z_series, z_start, z_dt, gram_matrices = self.compute_mode_inner_products(
            basis_modes, strain_fd, psd_fd, trig_times, low_freq_cutoff, high_freq_cutoff
        )

        # Incoherent (2, 2) phase- and distance-marginalized baseline evidence
        i22 = self.idx_22
        ln_b_incoh_22, rho_incoh_sq = 0.0, 0.0
        for ifo in self.ifos:
            z22 = _quadratic_interp_complex(z_series[ifo][i22], z_start[ifo], z_dt[ifo], float(trig_times[ifo]))
            g22 = float(np.real(gram_matrices[ifo][i22, i22]))
            if g22 <= 0.0:
                continue
            rho_incoh_sq += float(np.abs(z22) ** 2 / g22)
            arg = np.abs(z22) * self.inv_dist
            ln_b_incoh_22 += float(
                logsumexp(np.log(i0e(arg)) + arg - 0.5 * g22 * self.inv_dist_sq + self.log_w_dist)
            )
        rho_incoh_22 = float(np.sqrt(max(0.0, rho_incoh_sq)))

        # Screen coarse sky grid down to top K=64 pixels by unconstrained 2-pol coherent SNR
        g22_vec = np.array([max(1e-12, float(np.real(gram_matrices[ifo][i22, i22]))) for ifo in self.ifos])
        sqrt_g = np.sqrt(g22_vec)[:, None]

        def _score_sky(ra_arr, dec_arr):
            delays_s = {
                ifo: det.time_delay_from_earth_center(ra_arr, dec_arr, ref_time)
                for ifo, det in self.detectors.items()
            }
            ant_s = {
                ifo: self.detectors[ifo].antenna_pattern(ra_arr, dec_arr, 0.0, ref_time)
                for ifo in self.ifos
            }
            fp_m = np.stack([ant_s[ifo][0] for ifo in self.ifos], axis=0)
            fc_m = np.stack([ant_s[ifo][1] for ifo in self.ifos], axis=0)
            tc_s = np.mean([float(trig_times[ifo]) - slide_shifts[ifo] - delays_s[ifo] for ifo in self.ifos], axis=0)
            z22_m = np.stack(
                [
                    _quadratic_interp_complex(
                        z_series[ifo][i22], z_start[ifo], z_dt[ifo], tc_s + delays_s[ifo] + slide_shifts[ifo]
                    )
                    for ifo in self.ifos
                ],
                axis=0,
            )
            wp, wc = fp_m * sqrt_g, fc_m * sqrt_g
            wp2, wc2, wpc = np.sum(wp * wp, axis=0), np.sum(wc * wc, axis=0), np.sum(wp * wc, axis=0)
            zp, zc = np.sum(wp * (z22_m / sqrt_g), axis=0), np.sum(wc * (z22_m / sqrt_g), axis=0)
            det_w = np.maximum(wp2 * wc2 - wpc * wpc, 1e-12)
            rho22 = np.real(
                (wc2 * zp * np.conj(zp) + wp2 * zc * np.conj(zc) - wpc * (zp * np.conj(zc) + zc * np.conj(zp))) / det_w
            )
            return delays_s, fp_m, fc_m, tc_s, rho22

        sky_ra_grid, sky_dec_grid = self.sky_ra, self.sky_dec
        delays, fp_mat, fc_mat, tc_sky, rho22_sky = _score_sky(sky_ra_grid, sky_dec_grid)
        n_keep = min(64, self.sky_points)
        sky_weight = float(self.log_w_sky[0])
        if len(self.ifos) >= 3 and self.sky_points >= 8:
            # Refine top coarse islands with 4x4 subpixels (~1.8 deg) for 3+ det timing
            top_c = np.argpartition(rho22_sky, -8)[-8:]
            step = np.sqrt(4.0 * np.pi / float(self.sky_points)) / 4.0
            offs = np.array([-1.5, -0.5, 0.5, 1.5]) * step
            d_dec, d_ra = np.meshgrid(offs, offs, indexing="ij")
            dec_sub = np.clip(
                self.sky_dec[top_c, None] + d_dec.ravel()[None, :], -0.5 * np.pi + 1e-4, 0.5 * np.pi - 1e-4
            )
            ra_sub = np.mod(
                self.sky_ra[top_c, None] + d_ra.ravel()[None, :] / np.maximum(np.cos(dec_sub), 0.1), 2.0 * np.pi
            )
            sky_ra_grid, sky_dec_grid = ra_sub.ravel(), dec_sub.ravel()
            delays, fp_mat, fc_mat, tc_sky, rho22_sky = _score_sky(sky_ra_grid, sky_dec_grid)
            sky_weight -= float(np.log(16.0))
        top_sky = np.argpartition(rho22_sky, -n_keep)[-n_keep:]

        fp_top, fc_top = fp_mat[:, top_sky], fc_mat[:, top_sky]
        z_grid = np.zeros((len(self.ifos), n_keep, len(self.dt_grid), len(self.modes)), dtype=np.complex128)
        for d_idx, ifo in enumerate(self.ifos):
            tq = tc_sky[top_sky, None] + delays[ifo][top_sky, None] + self.dt_grid[None, :] + slide_shifts[ifo]
            for m_idx in range(len(self.modes)):
                z_grid[d_idx, :, :, m_idx] = _quadratic_interp_complex(
                    z_series[ifo][m_idx], z_start[ifo], z_dt[ifo], tq
                )

        res_hm = self._eval_grid_subset(z_grid, gram_matrices, fp_top, fc_top, mode_indices=None, log_sky_weight=sky_weight)
        res_22 = self._eval_grid_subset(z_grid, gram_matrices, fp_top, fc_top, mode_indices=(i22,), log_sky_weight=sky_weight)

        # Compute 2-polarization coherent & null SNR via pycbc.events.coherent
        s_best, k_best = res_22["best_sky"], res_22["best_dt"]
        rho_coh_phys_22 = float(res_22["max_rho_mf"])
        sigma_dict = {ifo: float(np.sqrt(max(1e-12, np.real(gram_matrices[ifo][i22, i22])))) for ifo in self.ifos}
        proj_mat = get_projection_matrix(
            {ifo: float(fp_top[d_i, s_best]) for d_i, ifo in enumerate(self.ifos)},
            {ifo: float(fc_top[d_i, s_best]) for d_i, ifo in enumerate(self.ifos)},
            sigma_dict,
        )
        if np.all(np.isfinite(proj_mat)):
            snr_dict = {
                ifo: np.array([z_grid[d_i, s_best, k_best, i22] / sigma_dict[ifo]])
                for d_i, ifo in enumerate(self.ifos)
            }
            rho_c22_arr, _, _, _ = coherent_snr(snr_dict, np.array([0]), -1.0, proj_mat)
            rho_coh_22 = float(rho_c22_arr[0]) if len(rho_c22_arr) > 0 else 0.0
        else:
            rho_coh_22 = rho_coh_phys_22
        rho_null_22 = float(np.sqrt(max(0.0, rho_incoh_22**2 - rho_coh_22**2)))
        rho_null_phys_22 = float(np.sqrt(max(0.0, rho_incoh_22**2 - rho_coh_phys_22**2)))

        # Tail-preserving Stage-5 ranking increment
        delta_coh22 = res_22["ln_B"] - ln_b_incoh_22
        delta_hm = res_hm["ln_B"] - res_22["ln_B"]
        drho = rho_coh_phys_22 - rho_incoh_22
        drho_hm = float(res_hm["max_rho_mf"]) - rho_incoh_22
        if stage4_stat is not None and self.gap_cut is not None:
            gap_eff = float(self.gap_cut)
            # Relax (2,2)-template chisq gap cutoff only when HM evidence and coherent HM/22 consistency are strong
            if delta_hm >= 3.5 and drho_hm >= 1.5 and drho >= -0.05:
                gap_eff = min(5.0, gap_eff + 0.8 * (delta_hm - 3.5))
            w_clean = float(np.clip(gap_eff - (rho_incoh_22 - float(stage4_stat)), 0.0, 1.0))
        else:
            w_clean = 1.0
        null3 = (
            max(0.0, rho_null_22 / float(np.sqrt(1.0 + (0.05 * rho_incoh_22) ** 2)) - self.null3_threshold) ** 2
            if len(self.ifos) >= 3
            else 0.0
        )
        delta_total = (
            w_clean * (self.hm_weight * max(0.0, delta_hm - self.hm_threshold) + self.coh_weight * max(0.0, drho - self.coh_threshold))
            - self.incoh_weight * max(0.0, (-drho) - self.incoh_threshold)
            - self.null3_weight * null3
        )
        if self.delta_stat_clip is not None:
            delta_total = float(np.clip(delta_total, self.delta_stat_clip[0], self.delta_stat_clip[1]))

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
            "maxl_ra": float(sky_ra_grid[top_sky[res_hm["best_sky"]]]),
            "maxl_dec": float(sky_dec_grid[top_sky[res_hm["best_sky"]]]),
            "maxl_cos_iota": float(self.cos_iota[res_hm["best_iota"]]),
        }
        if stage4_stat is not None:
            stat5 = float(stage4_stat) + delta_total
            if self.tail_entry_floor is not None:
                stat5 = max(self.tail_entry_floor, stat5)
            out["stat5"] = stat5
            out["delta_stat"] = stat5 - float(stage4_stat)
        return out
