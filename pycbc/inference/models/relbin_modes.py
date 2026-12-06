"""Mode-by-mode relative binning in the inertial J-frame.

Precomputes time-grid summary tables (a0, a1) and mode-carrier overlap arrays
(b0, b1, b2) across the full coalescence-time prior + Earth light-travel window,
enabling fast, exact (< 1e-3 nats) log-likelihood and Fourier harmonic
(C_n, Q_n) evaluations for aligned and precessing multi-mode CBC waveforms.
"""

import math

import lal
import lalsimulation as ls
import numpy as np

from pycbc.detector import Detector
from pycbc.inference.models.mode_generator import (
    ALIGNED_22_APPROXIMANTS,
    ALIGNED_HM_APPROXIMANTS,
    COPREC_MODES_XPHM,
    PREC_22_APPROXIMANTS,
    PREC_HM_APPROXIMANTS,
    JModeGenerator,
    prune_modes_by_snr,
    spin_weighted_y_m2,
)
from pycbc.inference.models.relbin import setup_bins
from pycbc.inference.models.relbin_cpu import (
    data_mode_overlaps_shifted_c,
    data_mode_overlaps_single_c,
    mode_overlap_matrix_c,
    q_prep_fused_c,
    summary_time_grid_c,
)


def _subdivide_bin_indices(freqs, fbin_ind, max_bin_df):
    """Subdivide any bin wider than max_bin_df to control residual dt curvature."""
    if max_bin_df is None or max_bin_df <= 0.0:
        return np.ascontiguousarray(fbin_ind, dtype=np.int64)
    edges = [int(fbin_ind[0])]
    for i in range(len(fbin_ind) - 1):
        i0 = int(fbin_ind[i])
        i1 = int(fbin_ind[i + 1])
        width = float(freqs[i1] - freqs[i0])
        if width > max_bin_df and (i1 - i0) > 1:
            n_sub = max(2, math.ceil(width / max_bin_df))
            sub = np.linspace(i0, i1, n_sub + 1)
            for s in sub[1:]:
                idx = round(float(s))
                if idx > edges[-1]:
                    edges.append(idx)
        elif i1 > edges[-1]:
            edges.append(i1)
    return np.ascontiguousarray(edges, dtype=np.int64)


def _smooth_carrier_from_mode(h_mode):
    """Construct strictly positive-envelope smooth carrier from a single mode."""
    amp = np.abs(h_mode)
    max_a = float(np.max(amp))
    floor = 1e-5 * max(max_a, 1e-60)
    phase = np.where(
        amp > 1e-9 * max(max_a, 1e-60),
        h_mode / np.maximum(amp, 1e-300),
        1.0 + 0j,
    )
    return np.sqrt(amp * amp + floor * floor) * phase


def _build_smooth_carriers(freqs_act, fiducial_params, mode_gen):
    """Build smooth per-harmonic carrier waveforms h_{0,c}(f) on freqs_act.

    Aligned 22 and Pv2/Pv2_NRTidalv2 use 1 carrier (2,2).
    Aligned HM (XHM) and Precessing HM (XPHM) use 5 carriers, one per
    co-precessing mode (2,2), (2,1), (3,3), (3,2), (4,4), preventing
    inter-harmonic chirp phase beating across all mass ratios.
    """
    n_f = len(freqs_act)
    app = mode_gen.approximant

    if app in ALIGNED_22_APPROXIMANTS:
        jm = mode_gen.extract_modes(freqs_act, fiducial_params)
        return _smooth_carrier_from_mode(jm.h_pos[0])[None, :]

    if app in PREC_22_APPROXIMANTS:
        f_amp_grid = np.geomspace(freqs_act[0], freqs_act[-1], min(512, n_f))
        jm_g = mode_gen.extract_modes(f_amp_grid, fiducial_params)
        p_rms2_g = np.sum(
            np.abs(jm_g.h_pos) ** 2 + np.abs(jm_g.h_neg_conj) ** 2, axis=0
        )
        max_a = float(np.sqrt(np.max(p_rms2_g)))
        floor = 1e-5 * max(max_a, 1e-60)
        amp_g = np.sqrt(p_rms2_g + floor * floor)
        amp = np.interp(freqs_act, f_amp_grid, amp_g)
        m1_si, m2_si, dist_si, _, _, f_ref, s1, s2 = mode_gen._extract_params_si(
            fiducial_params
        )
        is_tidal = "NRTidalv2" in app
        pv_enum = ls.IMRPhenomPv2NRTidal_V if is_tidal else ls.IMRPhenomPv2_V
        nrt_ver = ls.NRTidalv2_V if is_tidal else ls.NoNRT_V
        extra = lal.CreateDict()
        if is_tidal:
            ls.SimInspiralWaveformParamsInsertTidalLambda1(
                extra, float(fiducial_params.get("lambda1", 0.0))
            )
            ls.SimInspiralWaveformParamsInsertTidalLambda2(
                extra, float(fiducial_params.get("lambda2", 0.0))
            )
        fv = mode_gen._make_fvec(freqs_act)
        hp0, hc0 = ls.SimIMRPhenomPFrequencySequence(
            fv,
            s1[2],
            s2[2],
            0.0,
            0.0,
            m1_si,
            m2_si,
            dist_si,
            0.0,
            0.0,
            f_ref,
            pv_enum,
            nrt_ver,
            extra,
        )
        h_ref = hp0.data.data + 1j * hc0.data.data
        a_ref = np.abs(h_ref)
        phase = np.where(
            a_ref > 1e-9 * max(float(np.max(a_ref)), 1e-60),
            h_ref / np.maximum(a_ref, 1e-300),
            1.0 + 0j,
        )
        return (amp * phase)[None, :]

    if app in ALIGNED_HM_APPROXIMANTS:
        jm = mode_gen.extract_modes(freqs_act, fiducial_params)
        carriers = np.empty((len(jm.modes), n_f), dtype=np.complex128)
        for c in range(len(jm.modes)):
            carriers[c] = _smooth_carrier_from_mode(jm.h_pos[c])
        return carriers

    if app in PREC_HM_APPROXIMANTS:
        m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2 = (
            mode_gen._extract_params_si(fiducial_params)
        )
        h_cp = mode_gen._extract_xphm_coprec(
            freqs_act, m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2
        )
        carriers = np.empty((len(mode_gen.coprec_modes), n_f), dtype=np.complex128)
        for c in range(len(mode_gen.coprec_modes)):
            carriers[c] = _smooth_carrier_from_mode(h_cp[c])
        return carriers

    raise ValueError(f"Unsupported approximant for carriers: {app}")


class ModeRelBin:
    """Fast J-frame mode-by-mode relative-binning likelihood evaluator."""

    def __init__(
        self,
        data,
        psds,
        fiducial_params,
        approximant="IMRPhenomXPHM",
        f_lower=20.0,
        f_upper=None,
        tc_center=0.0,
        tc_half_width=0.16,
        earth_margin=0.045,
        dt_g=0.0005,
        eps=0.05,
        max_bin_df=6.0,
        prec_version=None,
        prune_modes=False,
        prune_snr=30.0,
        prune_tol_nats=1e-4,
        reference_distance=None,
    ):
        self.ifos = tuple(data.keys())
        self.detectors = {ifo: Detector(ifo) for ifo in self.ifos}
        self.approximant = str(approximant)
        self.fiducial_params = dict(fiducial_params)
        if reference_distance is None:
            reference_distance = float(fiducial_params.get("distance", 100.0))
        self.reference_distance = float(reference_distance)
        self.fiducial_params["distance"] = self.reference_distance

        f_ref = fiducial_params.get("f_ref", None)
        self.mode_gen = JModeGenerator(
            approximant=self.approximant, prec_version=prec_version, f_ref=f_ref
        )
        self.split_coprec = self.approximant in PREC_HM_APPROXIMANTS

        first_d = data[self.ifos[0]]
        self.df = float(first_d.delta_f)
        self.data_epochs = {ifo: float(data[ifo].start_time) for ifo in self.ifos}
        freqs_full = np.asarray(first_d.sample_frequencies.data, dtype=np.float64)

        if isinstance(f_lower, dict):
            f_lo_map = {ifo: float(f_lower[ifo]) for ifo in self.ifos}
        else:
            f_lo_map = {ifo: float(f_lower) for ifo in self.ifos}

        f_nyq = float(freqs_full[-1])
        if f_upper is None:
            f_hi_map = dict.fromkeys(self.ifos, f_nyq)
        elif isinstance(f_upper, dict):
            f_hi_map = {ifo: min(float(f_upper[ifo]), f_nyq) for ifo in self.ifos}
        else:
            f_hi_map = {ifo: min(float(f_upper), f_nyq) for ifo in self.ifos}

        f_lo_global = min(f_lo_map.values())
        f_hi_global = max(f_hi_map.values())
        k_lo = max(1, math.ceil(f_lo_global / self.df))
        k_hi = min(len(freqs_full) - 2, math.floor(f_hi_global / self.df))

        # Trim high-frequency tail using fiducial cumulative SNR^2 (99.999% + margin)
        freqs_cand = np.ascontiguousarray(freqs_full[k_lo : k_hi + 1], dtype=np.float64)
        jm_fid_band = self.mode_gen.extract_modes(
            freqs_cand, self.fiducial_params, split_coprec=self.split_coprec
        )
        p_fid_band = np.sum(
            np.abs(jm_fid_band.h_pos) ** 2 + np.abs(jm_fid_band.h_neg_conj) ** 2,
            axis=0,
        )
        inv_psd_sum = np.zeros(len(freqs_cand), dtype=np.float64)
        for ifo in self.ifos:
            psd_arr = np.asarray(psds[ifo].data, dtype=np.float64)[k_lo : k_hi + 1]
            mask_d = (
                (freqs_cand >= f_lo_map[ifo])
                & (freqs_cand <= f_hi_map[ifo])
                & (psd_arr > 0.0)
                & np.isfinite(psd_arr)
            )
            inv_psd_sum[mask_d] += 1.0 / psd_arr[mask_d]
        snr2_density = p_fid_band * inv_psd_sum
        tot_snr2 = float(np.sum(snr2_density))
        if tot_snr2 > 0.0:
            cum = np.cumsum(snr2_density) / tot_snr2
            idx_99999 = int(np.searchsorted(cum, 1.0 - 1e-5))
            f_cut_sig = float(freqs_cand[min(idx_99999, len(freqs_cand) - 1)])
            f_eff_hi = min(
                f_hi_global,
                max(1.18 * f_cut_sig, f_cut_sig + 35.0, f_lo_global + 20.0),
            )
            k_hi = min(k_hi, max(k_lo + 4, math.floor(f_eff_hi / self.df)))

        self.k_lo = k_lo
        self.k_hi = k_hi
        freqs_act = np.ascontiguousarray(freqs_full[k_lo : k_hi + 1], dtype=np.float64)
        self.freqs_act = freqs_act
        n_act = len(freqs_act)

        fbin_ind_raw = setup_bins(
            freqs_act, float(freqs_act[0]), float(freqs_act[-1]), chi=1.0, eps=eps
        )
        edge_lo = _subdivide_bin_indices(freqs_act, fbin_ind_raw, max_bin_df)
        self.n_bins = len(edge_lo) - 1
        self.f_edges = np.ascontiguousarray(freqs_act[edge_lo], dtype=np.float64)
        self.f_mid = np.ascontiguousarray(
            0.5 * (self.f_edges[:-1] + self.f_edges[1:]), dtype=np.float64
        )
        self.df_bins = np.ascontiguousarray(
            self.f_edges[1:] - self.f_edges[:-1], dtype=np.float64
        )
        bin_edges_c = edge_lo.copy()
        bin_edges_c[-1] = n_act
        self.bin_edges_c = np.ascontiguousarray(bin_edges_c, dtype=np.int64)

        carriers_act = _build_smooth_carriers(
            freqs_act, self.fiducial_params, self.mode_gen
        )
        self.n_carriers = carriers_act.shape[0]
        self.carriers_edges = np.ascontiguousarray(
            carriers_act[:, edge_lo], dtype=np.complex128
        )
        self.inv_carriers_edges = 1.0 / self.carriers_edges

        # Mode pruning & carrier assignment
        self.all_modes = jm_fid_band.modes
        self.is_aligned_single_stream = jm_fid_band.is_aligned_single_stream
        if prune_modes:
            fid_edges = self.mode_gen.extract_modes(
                self.f_edges, self.fiducial_params, split_coprec=self.split_coprec
            )
            psd_e = np.zeros(len(self.f_edges), dtype=np.float64)
            for ifo in self.ifos:
                psd_full = np.asarray(psds[ifo].data, dtype=np.float64)
                p_vals = psd_full[k_lo + edge_lo]
                ok = (p_vals > 0.0) & np.isfinite(p_vals)
                psd_e[ok] += 1.0 / p_vals[ok]
            self.mode_keep_mask = prune_modes_by_snr(
                fid_edges,
                target_snr=prune_snr,
                tol_nats=prune_tol_nats,
                psd_weights=psd_e,
            )
        else:
            self.mode_keep_mask = np.ones(len(self.all_modes), dtype=bool)
        self.active_mode_indices = np.where(self.mode_keep_mask)[0]
        self.active_modes = tuple(self.all_modes[i] for i in self.active_mode_indices)
        self.n_active_modes = len(self.active_modes)

        if self.approximant in PREC_HM_APPROXIMANTS:
            all_cp = jm_fid_band.coprec_indices
            c_half = [int(all_cp[i]) for i in self.active_mode_indices]
        elif self.approximant in ALIGNED_HM_APPROXIMANTS:
            cp_map = {lm: idx for idx, lm in enumerate(COPREC_MODES_XPHM)}
            c_half = [cp_map[self.active_modes[k]] for k in range(self.n_active_modes)]
        else:
            c_half = [0] * self.n_active_modes

        if self.is_aligned_single_stream:
            self.n_streams = self.n_active_modes
            self.stream_carrier = np.array(c_half, dtype=np.int64)
        else:
            self.n_streams = 2 * self.n_active_modes
            self.stream_carrier = np.array(c_half + c_half, dtype=np.int64)
        self._carrier_groups = tuple(
            np.where(self.stream_carrier == c)[0] for c in range(self.n_carriers)
        )
        c_m_lo = np.zeros(self.n_carriers, dtype=np.int64)
        c_m_hi = np.full(self.n_carriers, 8, dtype=np.int64)
        for c in range(self.n_carriers):
            ells_c = [
                self.active_modes[k][0]
                for k in range(self.n_active_modes)
                if c_half[k] == c
            ]
            if ells_c:
                max_el = max(ells_c)
                c_m_lo[c] = 4 - max_el
                c_m_hi[c] = 4 + max_el
            else:
                c_m_lo[c] = 1
                c_m_hi[c] = 0
        self._c_m_lo = c_m_lo
        self._c_m_hi = c_m_hi
        self._c_half = np.array(c_half, dtype=np.int64)
        self._emm_arr = np.array([emm for _, emm in self.active_modes], dtype=np.int64)
        self._rows_p = self._emm_arr + 4
        self._rows_n = -self._emm_arr + 4

        # Precompute fast scatter table for q_mat[m1, m2] -> q_n[m2 - m1 + max_m]
        self._max_q_m = (
            8
            if (
                not self.is_aligned_single_stream
                and any(el == 4 for el, _ in self.active_modes)
            )
            else 4
        )
        m1_grid, m2_grid = np.meshgrid(
            np.arange(-4, 5), np.arange(-4, 5), indexing="ij"
        )
        n_ord = m2_grid - m1_grid
        valid_q = np.abs(n_ord) <= self._max_q_m
        self._q_src_flat = np.where(valid_q.ravel())[0]
        self._q_dst_ord = n_ord.ravel()[self._q_src_flat] + self._max_q_m

        # Coarse time grid covering tc window + Earth light-travel + epoch offset
        t_half = float(tc_half_width) + float(earth_margin)
        self.dt_g = float(dt_g)
        self.t_rel_min = float(tc_center) - t_half - max(self.data_epochs.values())
        t_rel_max = float(tc_center) + t_half - min(self.data_epochs.values())
        self.n_t = math.ceil((t_rel_max - self.t_rel_min) / self.dt_g) + 1

        self.a0 = {}
        self.a1 = {}
        self.b0 = {}
        self.b1 = {}
        self.b2 = {}
        self.dd = {}

        bin_df_offset = np.empty(n_act, dtype=np.float64)
        for b in range(self.n_bins):
            i0 = int(bin_edges_c[b])
            i1 = int(bin_edges_c[b + 1])
            bin_df_offset[i0:i1] = freqs_act[i0:i1] - self.f_mid[b]
        bin_df_offset2 = bin_df_offset * bin_df_offset
        reduce_starts = bin_edges_c[:-1]

        for ifo in self.ifos:
            d_arr = np.asarray(data[ifo].data, dtype=np.complex128)[k_lo : k_hi + 1]
            psd_arr = np.asarray(psds[ifo].data, dtype=np.float64)[k_lo : k_hi + 1]
            mask_d = (
                (freqs_act >= f_lo_map[ifo])
                & (freqs_act <= f_hi_map[ifo])
                & (psd_arr > 0.0)
                & np.isfinite(psd_arr)
            )
            inv_sn = np.zeros(n_act, dtype=np.float64)
            inv_sn[mask_d] = 4.0 * self.df / psd_arr[mask_d]
            self.dd[ifo] = float(np.sum((np.abs(d_arr) ** 2) * inv_sn))

            weighted_d_conj_h0 = np.ascontiguousarray(
                (np.conj(d_arr) * inv_sn)[None, :] * carriers_act, dtype=np.complex128
            )
            a0_d, a1_d = summary_time_grid_c(
                freqs_act,
                weighted_d_conj_h0,
                self.bin_edges_c,
                self.f_mid,
                self.t_rel_min,
                self.dt_g,
                self.n_t,
            )
            self.a0[ifo] = a0_d
            self.a1[ifo] = a1_d

            b0_d = np.zeros(
                (self.n_carriers, self.n_carriers, self.n_bins), dtype=np.complex128
            )
            b1_d = np.zeros_like(b0_d)
            b2_d = np.zeros_like(b0_d)
            for c1 in range(self.n_carriers):
                for c2 in range(c1, self.n_carriers):
                    prod = carriers_act[c1] * np.conj(carriers_act[c2]) * inv_sn
                    val0 = np.add.reduceat(prod, reduce_starts)
                    val1 = np.add.reduceat(prod * bin_df_offset, reduce_starts)
                    val2 = np.add.reduceat(prod * bin_df_offset2, reduce_starts)
                    b0_d[c1, c2] = val0
                    b1_d[c1, c2] = val1
                    b2_d[c1, c2] = val2
                    if c2 != c1:
                        b0_d[c2, c1] = np.conj(val0)
                        b1_d[c2, c1] = np.conj(val1)
                        b2_d[c2, c1] = np.conj(val2)
            self.b0[ifo] = b0_d
            self.b1[ifo] = b1_d
            self.b2[ifo] = b2_d

        self._b0_stack = np.ascontiguousarray(
            np.stack([self.b0[ifo] for ifo in self.ifos], axis=0), dtype=np.complex128
        )
        self._b1_stack = np.ascontiguousarray(
            np.stack([self.b1[ifo] for ifo in self.ifos], axis=0), dtype=np.complex128
        )
        self._b2_stack = np.ascontiguousarray(
            np.stack([self.b2[ifo] for ifo in self.ifos], axis=0), dtype=np.complex128
        )
        self._vp0 = np.zeros((self.n_carriers, 9, self.n_bins), dtype=np.complex128)
        self._vp1 = np.zeros_like(self._vp0)
        self._vn0 = np.zeros_like(self._vp0)
        self._vn1 = np.zeros_like(self._vp0)
        self._b_row = np.zeros((9, self.n_bins), dtype=np.complex128)
        self._p_both = np.zeros(
            (2 * self.n_carriers, 9, 2 * self.n_bins), dtype=np.complex128
        )
        self._vh_both = np.zeros(
            (2 * self.n_carriers, 2 * self.n_bins, 9), dtype=np.complex128
        )

    def _pack_streams_on_edges(self, jmodes):
        """Return active mode streams scaled by inverse carriers on f_edges."""
        idx = self.active_mode_indices
        c_idx = self.stream_carrier
        if self.is_aligned_single_stream:
            raw = jmodes.h_pos[idx]
        else:
            raw = np.concatenate((jmodes.h_pos[idx], jmodes.h_neg_conj[idx]), axis=0)
        return np.ascontiguousarray(
            raw * self.inv_carriers_edges[c_idx], dtype=np.complex128
        )

    def _ratios_from_edge_values(self, r_edges):
        r0 = np.ascontiguousarray(
            0.5 * (r_edges[:, :-1] + r_edges[:, 1:]), dtype=np.complex128
        )
        r1 = np.ascontiguousarray(
            (r_edges[:, 1:] - r_edges[:, :-1]) / self.df_bins[None, :],
            dtype=np.complex128,
        )
        return r0, r1

    def _overlap_matrix_blas(self, r0, r1, b0, b1, b2):
        """Compute Hermitian M[k, kp] = <h_kp | h_k> via batched BLAS GEMM."""
        if self.n_streams <= 2:
            return mode_overlap_matrix_c(r0, r1, self.stream_carrier, b0, b1, b2)
        m_mat = np.empty((self.n_streams, self.n_streams), dtype=np.complex128)
        r0_h = [
            np.ascontiguousarray(np.conj(r0[idx].T)) for idx in self._carrier_groups
        ]
        r1_h = [
            np.ascontiguousarray(np.conj(r1[idx].T)) for idx in self._carrier_groups
        ]
        for c1 in range(self.n_carriers):
            idx1 = self._carrier_groups[c1]
            if len(idx1) == 0:
                continue
            r0_1 = r0[idx1]
            r1_1 = r1[idx1]
            for c2 in range(c1, self.n_carriers):
                idx2 = self._carrier_groups[c2]
                if len(idx2) == 0:
                    continue
                p = r0_1 * b0[c1, c2][None, :] + r1_1 * b1[c1, c2][None, :]
                q = r0_1 * b1[c1, c2][None, :] + r1_1 * b2[c1, c2][None, :]
                blk = p @ r0_h[c2] + q @ r1_h[c2]
                m_mat[np.ix_(idx1, idx2)] = blk
                if c2 != c1:
                    m_mat[np.ix_(idx2, idx1)] = np.conj(blk.T)
        return m_mat

    def _project_q_mat_fast(self, u, r0_base, r1_base, b0, b1, b2):
        """Compute 9x9 harmonic matrix u @ M @ conj(u.T) via (9, B) projection."""
        if self.n_streams <= 9:
            m_d = self._overlap_matrix_blas(r0_base, r1_base, b0, b1, b2)
            return u @ m_d @ np.conj(u.T)
        v0 = []
        v1 = []
        v0_h = []
        v1_h = []
        for idx_c in self._carrier_groups:
            if len(idx_c) == 0:
                v0.append(None)
                v1.append(None)
                v0_h.append(None)
                v1_h.append(None)
                continue
            uc = u[:, idx_c]
            v0_c = uc @ r0_base[idx_c]
            v1_c = uc @ r1_base[idx_c]
            v0.append(v0_c)
            v1.append(v1_c)
            v0_h.append(np.ascontiguousarray(np.conj(v0_c.T)))
            v1_h.append(np.ascontiguousarray(np.conj(v1_c.T)))
        q_mat = np.zeros((9, 9), dtype=np.complex128)
        for c1 in range(self.n_carriers):
            if v0[c1] is None:
                continue
            for c2 in range(c1, self.n_carriers):
                if v0[c2] is None:
                    continue
                p = v0[c1] * b0[c1, c2][None, :] + v1[c1] * b1[c1, c2][None, :]
                q = v0[c1] * b1[c1, c2][None, :] + v1[c1] * b2[c1, c2][None, :]
                blk = p @ v0_h[c2] + q @ v1_h[c2]
                if c2 == c1:
                    q_mat += blk
                else:
                    q_mat += blk + np.conj(blk.T)
        return q_mat

    def _scatter_q_n(self, q_mat_tot):
        q_flat = q_mat_tot.ravel()[self._q_src_flat]
        n_out = 2 * self._max_q_m + 1
        return np.bincount(
            self._q_dst_ord, weights=np.real(q_flat), minlength=n_out
        ) + 1j * np.bincount(self._q_dst_ord, weights=np.imag(q_flat), minlength=n_out)

    def _build_u_matrices(self, jmodes, ra, dec, pol, tc):
        """Build per-detector harmonic matrices u_d of shape (9, n_streams)."""
        theta_jn = jmodes.theta_jn
        c2_zeta = np.exp(2j * jmodes.zeta_pol)
        n_harm = 9
        m_offset = 4
        n_streams = self.n_streams
        u_dict = {}

        if self.is_aligned_single_stream:
            y_m = np.array(
                [
                    spin_weighted_y_m2(ell, -mp, theta_jn, 0.0)
                    for ell, mp in self.active_modes
                ],
                dtype=np.complex128,
            )
            yp_c = np.array(
                [
                    ((-1) ** ell) * np.conj(spin_weighted_y_m2(ell, +mp, theta_jn, 0.0))
                    for ell, mp in self.active_modes
                ],
                dtype=np.complex128,
            )
            mp_rows = np.array(
                [mp + m_offset for _, mp in self.active_modes], dtype=np.int64
            )
            cols = np.arange(n_streams, dtype=np.int64)
            for ifo in self.ifos:
                fp, fx = self.detectors[ifo].antenna_pattern(ra, dec, pol, tc)
                f_c = 0.5 * c2_zeta * (fp + 1j * fx)
                u = np.zeros((n_harm, n_streams), dtype=np.complex128)
                u[mp_rows, cols] = f_c * y_m + np.conj(f_c) * yp_c
                u_dict[ifo] = u
        else:
            n_act = self.n_active_modes
            # Deduplicate spherical harmonic evaluations across split coprec modes
            unique_lm = {}
            for ell, emm in self.active_modes:
                if (ell, emm) not in unique_lm:
                    unique_lm[(ell, emm)] = spin_weighted_y_m2(ell, emm, theta_jn, 0.0)
            y_pos = np.array(
                [unique_lm[lm] for lm in self.active_modes], dtype=np.complex128
            )
            y_neg_c = np.conj(y_pos)
            emm_arr = np.array([emm for _, emm in self.active_modes], dtype=np.int64)
            rows_p = emm_arr + m_offset
            rows_n = -emm_arr + m_offset
            cols_p = np.arange(n_act, dtype=np.int64)
            cols_n = n_act + cols_p
            for ifo in self.ifos:
                fp, fx = self.detectors[ifo].antenna_pattern(ra, dec, pol, tc)
                w_p = 0.5 * c2_zeta * (fp + 1j * fx)
                w_n = np.conj(w_p)
                u = np.zeros((n_harm, n_streams), dtype=np.complex128)
                u[rows_p, cols_p] = w_p * y_pos
                u[rows_n, cols_n] = w_n * y_neg_c
                u_dict[ifo] = u
        return u_dict

    def _z_single_detector(self, ifo, r_edges, r0_base, r1_base, ra, dec, tc):
        det = self.detectors[ifo]
        dt_earth = det.time_delay_from_earth_center(ra, dec, tc)
        t_rel = float(tc) + float(dt_earth) - self.data_epochs[ifo]
        g = round((t_rel - self.t_rel_min) / self.dt_g)
        if g < 0:
            g = 0
        elif g >= self.n_t:
            g = self.n_t - 1
        dt_res = t_rel - (self.t_rel_min + g * self.dt_g)
        if abs(dt_res) > 1e-12:
            return data_mode_overlaps_shifted_c(
                r_edges,
                self.f_edges,
                self.df_bins,
                self.stream_carrier,
                self.a0[ifo],
                self.a1[ifo],
                g,
                dt_res,
            )
        return data_mode_overlaps_single_c(
            r0_base, r1_base, self.stream_carrier, self.a0[ifo], self.a1[ifo], g
        )

    def compute_detector_overlaps(self, jmodes, ra, dec, tc):
        """Compute per-detector z_{d,k}(t_d) and M^{(d)}_{kk'} at (ra, dec, tc)."""
        r_edges = self._pack_streams_on_edges(jmodes)
        r0_base, r1_base = self._ratios_from_edge_values(r_edges)
        z_dict = {}
        m_dict = {}
        for ifo in self.ifos:
            z_dict[ifo] = self._z_single_detector(
                ifo, r_edges, r0_base, r1_base, ra, dec, tc
            )
            m_dict[ifo] = self._overlap_matrix_blas(
                r0_base, r1_base, self.b0[ifo], self.b1[ifo], self.b2[ifo]
            )
        return z_dict, m_dict

    def harmonics_from_overlaps(self, jmodes, z_dict, m_dict, ra, dec, pol, tc):
        """Collapse per-detector overlaps into Fourier harmonics (c_n, q_n) in phi0."""
        u_dict = self._build_u_matrices(jmodes, ra, dec, pol, tc)
        a_m = np.zeros(9, dtype=np.complex128)
        q_mat_tot = np.zeros((9, 9), dtype=np.complex128)
        for ifo in self.ifos:
            u = u_dict[ifo]
            a_m += u @ z_dict[ifo]
            q_mat_tot += u @ m_dict[ifo] @ np.conj(u.T)

        q_n = self._scatter_q_n(q_mat_tot)
        c_n = np.empty(5, dtype=np.complex128)
        c_n[0] = np.real(a_m[4])
        c_n[1:] = a_m[3::-1] + np.conj(a_m[5:])
        return c_n, q_n

    def _network_harmonics_from_ratios(
        self, jmodes, r0_base, r1_base, z_dict, ra, dec, pol, tc
    ):
        """Compute (c_n, q_n) across all detectors using factored antenna weights."""
        if self.is_aligned_single_stream:
            u_dict = self._build_u_matrices(jmodes, ra, dec, pol, tc)
            a_m = np.zeros(9, dtype=np.complex128)
            q_mat_tot = np.zeros((9, 9), dtype=np.complex128)
            for ifo in self.ifos:
                u = u_dict[ifo]
                a_m += u @ z_dict[ifo]
                m_d = self._overlap_matrix_blas(
                    r0_base, r1_base, self.b0[ifo], self.b1[ifo], self.b2[ifo]
                )
                q_mat_tot += u @ m_d @ np.conj(u.T)
        else:
            theta_jn = jmodes.theta_jn
            c2_zeta = np.exp(2j * jmodes.zeta_pol)
            unique_lm = {}
            for ell, emm in self.active_modes:
                if (ell, emm) not in unique_lm:
                    unique_lm[(ell, emm)] = spin_weighted_y_m2(ell, emm, theta_jn, 0.0)
            y_pos = np.array(
                [unique_lm[lm] for lm in self.active_modes], dtype=np.complex128
            )
            y_neg_c = np.conj(y_pos)
            n_act = self.n_active_modes

            z_p_tot = np.zeros(n_act, dtype=np.complex128)
            z_n_tot = np.zeros(n_act, dtype=np.complex128)
            n_ifo = len(self.ifos)
            wp2_abs = np.empty(n_ifo, dtype=np.float64)
            wp2 = np.empty(n_ifo, dtype=np.complex128)

            for d_idx, ifo in enumerate(self.ifos):
                fp, fx = self.detectors[ifo].antenna_pattern(ra, dec, pol, tc)
                w_p = 0.5 * c2_zeta * (fp + 1j * fx)
                w_n = np.conj(w_p)
                z_d = z_dict[ifo]
                z_p_tot += w_p * z_d[:n_act]
                z_n_tot += w_n * z_d[n_act:]
                wp2_abs[d_idx] = float(np.real(w_p * w_n))
                wp2[d_idx] = w_p * w_p

            vp_z = y_pos * z_p_tot
            vn_z = y_neg_c * z_n_tot
            a_m = (
                np.bincount(self._rows_p, weights=np.real(vp_z), minlength=9)
                + 1j * np.bincount(self._rows_p, weights=np.imag(vp_z), minlength=9)
                + np.bincount(self._rows_n, weights=np.real(vn_z), minlength=9)
                + 1j * np.bincount(self._rows_n, weights=np.imag(vn_z), minlength=9)
            )

            q_prep_fused_c(
                y_pos,
                y_neg_c,
                r0_base,
                r1_base,
                self._c_half,
                self._rows_p,
                self._rows_n,
                self._b0_stack,
                self._b1_stack,
                self._b2_stack,
                wp2_abs,
                wp2,
                self._c_m_lo,
                self._c_m_hi,
                self._vp0,
                self._vp1,
                self._vn0,
                self._vn1,
                self._b_row,
                self._p_both,
                self._vh_both,
            )
            q_mat_tot = np.sum(self._p_both @ self._vh_both, axis=0)

        q_n = self._scatter_q_n(q_mat_tot)
        c_n = np.empty(5, dtype=np.complex128)
        c_n[0] = np.real(a_m[4])
        c_n[1:] = a_m[3::-1] + np.conj(a_m[5:])
        return c_n, q_n

    def evaluate_harmonics(self, params, ra, dec, pol, tc):
        """Evaluate J-frame modes and return Fourier harmonics (c_n, q_n) at d_ref."""
        eval_p = dict(params)
        eval_p["distance"] = self.reference_distance
        jmodes = self.mode_gen.extract_modes(
            self.f_edges, eval_p, split_coprec=self.split_coprec
        )
        r_edges = self._pack_streams_on_edges(jmodes)
        r0_base, r1_base = self._ratios_from_edge_values(r_edges)
        z_dict = {
            ifo: self._z_single_detector(ifo, r_edges, r0_base, r1_base, ra, dec, tc)
            for ifo in self.ifos
        }
        return self._network_harmonics_from_ratios(
            jmodes, r0_base, r1_base, z_dict, ra, dec, pol, tc
        )

    def evaluate_harmonics_tc_grid(self, params, ra, dec, pol, tc_values):
        """Batched BLAS evaluation of (c_n, q_n) across a grid of tc_values."""
        tc_arr = np.asarray(tc_values, dtype=np.float64)
        n_tc = len(tc_arr)
        tc_mid = float(np.median(tc_arr))
        eval_p = dict(params)
        eval_p["distance"] = self.reference_distance
        jmodes = self.mode_gen.extract_modes(
            self.f_edges, eval_p, split_coprec=self.split_coprec
        )

        r_edges = self._pack_streams_on_edges(jmodes)
        r0_base, r1_base = self._ratios_from_edge_values(r_edges)
        u_dict = self._build_u_matrices(jmodes, ra, dec, pol, tc_mid)

        a_m_grid = np.zeros((n_tc, 9), dtype=np.complex128)
        q_mat_tot = np.zeros((9, 9), dtype=np.complex128)
        for ifo in self.ifos:
            det = self.detectors[ifo]
            dt_earth = det.time_delay_from_earth_center(ra, dec, tc_mid)
            t_rel_arr = tc_arr + float(dt_earth) - self.data_epochs[ifo]
            g_arr = np.clip(
                np.rint((t_rel_arr - self.t_rel_min) / self.dt_g).astype(np.int64),
                0,
                self.n_t - 1,
            )
            dt_res_arr = t_rel_arr - (self.t_rel_min + g_arr * self.dt_g)
            if float(np.ptp(dt_res_arr)) < 1e-11:
                dt_res = float(dt_res_arr[0])
                if abs(dt_res) > 1e-12:
                    e_edge = np.exp(-2j * math.pi * self.f_edges * dt_res)
                    r0_t, r1_t = self._ratios_from_edge_values(
                        r_edges * e_edge[None, :]
                    )
                else:
                    r0_t, r1_t = r0_base, r1_base
                z_grid = np.empty((self.n_streams, n_tc), dtype=np.complex128)
                for c, idx_c in enumerate(self._carrier_groups):
                    if len(idx_c) == 0:
                        continue
                    z_grid[idx_c] = (
                        r0_t[idx_c] @ self.a0[ifo][c][:, g_arr]
                        + r1_t[idx_c] @ self.a1[ifo][c][:, g_arr]
                    )
            else:
                z_grid = np.empty((self.n_streams, n_tc), dtype=np.complex128)
                for jt in range(n_tc):
                    dt_res = float(dt_res_arr[jt])
                    if abs(dt_res) > 1e-12:
                        z_grid[:, jt] = data_mode_overlaps_shifted_c(
                            r_edges,
                            self.f_edges,
                            self.df_bins,
                            self.stream_carrier,
                            self.a0[ifo],
                            self.a1[ifo],
                            int(g_arr[jt]),
                            dt_res,
                        )
                    else:
                        z_grid[:, jt] = data_mode_overlaps_single_c(
                            r0_base,
                            r1_base,
                            self.stream_carrier,
                            self.a0[ifo],
                            self.a1[ifo],
                            int(g_arr[jt]),
                        )
            u = u_dict[ifo]
            a_m_grid += (u @ z_grid).T
            q_mat_tot += self._project_q_mat_fast(
                u, r0_base, r1_base, self.b0[ifo], self.b1[ifo], self.b2[ifo]
            )

        q_n = self._scatter_q_n(q_mat_tot)
        c_n_grid = np.empty((n_tc, 5), dtype=np.complex128)
        c_n_grid[:, 0] = np.real(a_m_grid[:, 4])
        c_n_grid[:, 1:] = a_m_grid[:, 3::-1] + np.conj(a_m_grid[:, 5:])
        return c_n_grid, q_n

    def sh_hh_at_phase(self, c_n, q_n, phi0):
        """Evaluate exact (sh, hh) at orbital phase phi0 from (c_n, q_n)."""
        n_c = np.arange(len(c_n), dtype=np.float64)
        sh = float(np.real(np.sum(c_n * np.exp(-1j * n_c * phi0))))
        m_c = (len(q_n) - 1) // 2
        n_q = np.arange(-m_c, m_c + 1, dtype=np.float64)
        hh = float(np.real(np.sum(q_n * np.exp(-1j * n_q * phi0))))
        return sh, hh

    def loglikelihood(self, params):
        """Evaluate exact point log-likelihood ratio lnL(params) - lnL(0)."""
        c_n, q_n = self.evaluate_harmonics(
            params,
            float(params["ra"]),
            float(params["dec"]),
            float(params["polarization"]),
            float(params["tc"]),
        )
        phi0 = (
            float(params.get("coa_phase", 0.0))
            if self.is_aligned_single_stream
            else 0.0
        )
        sh_ref, hh_ref = self.sh_hh_at_phase(c_n, q_n, phi0)
        u = self.reference_distance / float(params["distance"])
        return u * sh_ref - 0.5 * u * u * hh_ref
