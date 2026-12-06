"""Fast sparse-frequency J-frame waveform mode generator.

Extracts inertial J-frame positive- and negative-frequency spherical-harmonic
mode streams (plus optional smooth co-precessing amplitudes, unwrapped phases,
and Euler twisting angles) directly from LALSimulation sparse-frequency
routines for aligned and precessing CBC approximants.
"""

import math
from dataclasses import dataclass

import lal
import lalsimulation as ls
import numpy as np

from pycbc.inference.models.relbin_cpu import twist_coprec_c
from pycbc.waveform import get_fd_waveform_sequence

COPREC_MODES_XPHM = ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4))
J_MODES_ALL = tuple((ell, emm) for ell in (2, 3, 4) for emm in range(-ell, ell + 1))
J_MODES_L2 = tuple((2, emm) for emm in range(-2, 3))
ALIGNED_22_MODES = ((2, 2),)

ALIGNED_22_APPROXIMANTS = frozenset({"TaylorF2", "IMRPhenomD", "IMRPhenomXAS"})
PREC_22_APPROXIMANTS = frozenset({"IMRPhenomPv2", "IMRPhenomPv2_NRTidalv2"})
ALIGNED_HM_APPROXIMANTS = frozenset({"IMRPhenomXHM"})
PREC_HM_APPROXIMANTS = frozenset({"IMRPhenomXPHM"})

# LAL default PhenomXPrecVersion is 300 (which uses MSA internally, identical to 223).
DEFAULT_PHENOMX_PREC_VERSION = 300
MSA_PREC_VERSIONS = frozenset({220, 221, 222, 223, 300})

# 5 angles for solving the linear system in SimIMRPhenomPFrequencySequence.
_PV2_THETA_SOLVE = np.array([0.35, 0.85, 1.35, 1.95, 2.55], dtype=np.float64)


@dataclass
class JModeWaveform:
    """Inertial J-frame mode waveform streams on a sparse frequency grid."""

    freqs: np.ndarray
    modes: tuple
    h_pos: np.ndarray  # shape (M, N), positive-frequency J-frame modes
    h_neg_conj: np.ndarray  # shape (M, N), conj(h_neg) J-frame modes
    theta_jn: float
    alpha0: float
    phi_aligned: float
    zeta_pol: float
    approximant: str
    chip: float = 0.0
    is_aligned_single_stream: bool = False
    coprec_indices: tuple = None


@dataclass
class SmoothModeData:
    """Smooth co-precessing mode amplitudes/phases and Euler twisting angles."""

    freqs: np.ndarray
    coprec_modes: tuple
    cp_amp: np.ndarray  # shape (M_cp, N) or None
    cp_phase: np.ndarray  # shape (M_cp, N) or None
    alpha: np.ndarray  # shape (N,) at m'=2 or None
    beta: np.ndarray  # shape (N,) at m'=2 or None
    gamma: np.ndarray  # shape (N,) at m'=2 or None
    alpha_by_mp: np.ndarray  # shape (4, N) for m'=(1,2,3,4) or None
    beta_by_mp: np.ndarray  # shape (4, N) for m'=(1,2,3,4) or None
    gamma_by_mp: np.ndarray  # shape (4, N) for m'=(1,2,3,4) or None
    theta_jn: float
    alpha0: float
    phi_aligned: float
    zeta_pol: float
    modes_j: tuple
    approximant: str
    chip: float = 0.0
    alpha_offset_mode: str = "xphm_pi_minus_alpha0"


def wigner_d_element(ell, emm, mprime, beta):
    """Evaluate Wigner small-d matrix element d^ell_{m, m'}(beta)."""
    beta_arr = np.asarray(beta, dtype=np.float64)
    cb = np.cos(0.5 * beta_arr)
    sb = np.sin(0.5 * beta_arr)
    kmin = max(0, emm - mprime)
    kmax = min(ell + emm, ell - mprime)
    if kmin > kmax:
        return np.zeros_like(beta_arr, dtype=np.float64)
    pref = math.sqrt(
        math.factorial(ell + emm)
        * math.factorial(ell - emm)
        * math.factorial(ell + mprime)
        * math.factorial(ell - mprime)
    )
    res = np.zeros_like(beta_arr, dtype=np.float64)
    for k in range(kmin, kmax + 1):
        sign = -1.0 if ((k - emm + mprime) & 1) else 1.0
        denom = (
            math.factorial(ell + emm - k)
            * math.factorial(k)
            * math.factorial(mprime - emm + k)
            * math.factorial(ell - mprime - k)
        )
        p_cb = 2 * ell + emm - mprime - 2 * k
        p_sb = mprime - emm + 2 * k
        term = sign / denom
        if p_cb:
            term = term * (cb**p_cb)
        if p_sb:
            term = term * (sb**p_sb)
        res = res + term
    return pref * res


def spin_weighted_y_m2(ell, emm, theta, phi=0.0):
    """Evaluate spin-weighted spherical harmonic _{-2}Y_{ell, emm}(theta, phi)."""
    sgn = -1.0 if (emm & 1) else 1.0
    norm = math.sqrt((2 * ell + 1) / (4.0 * math.pi))
    d_val = wigner_d_element(ell, emm, 2, np.asarray(theta, dtype=np.float64))
    return sgn * norm * d_val * np.exp(1j * emm * phi)


def source_to_j_frame(params, approximant="IMRPhenomXPHM", extra_lal_params=None):
    """Convert source-frame masses/spins/inclination/phi_ref to LAL J-frame."""
    m1_si = float(params["mass1"]) * lal.MSUN_SI
    m2_si = float(params["mass2"]) * lal.MSUN_SI
    f_ref = float(params.get("f_ref", 20.0))
    phi_ref = float(params.get("coa_phase", 0.0))
    incl = float(params.get("inclination", 0.0))
    s1 = (
        float(params.get("spin1x", 0.0)),
        float(params.get("spin1y", 0.0)),
        float(params.get("spin1z", 0.0)),
    )
    s2 = (
        float(params.get("spin2x", 0.0)),
        float(params.get("spin2y", 0.0)),
        float(params.get("spin2z", 0.0)),
    )
    if approximant in PREC_HM_APPROXIMANTS:
        lp = extra_lal_params if extra_lal_params is not None else lal.CreateDict()
        res = ls.SimIMRPhenomXPCalculateModelParametersFromSourceFrame(
            m1_si, m2_si, f_ref, phi_ref, incl, *s1, *s2, lp
        )
        return tuple(float(x) for x in res)
    if approximant in PREC_22_APPROXIMANTS:
        res = ls.SimIMRPhenomPCalculateModelParametersFromSourceFrame(
            m1_si,
            m2_si,
            f_ref,
            phi_ref,
            incl,
            *s1,
            *s2,
            ls.IMRPhenomPv2_V,
        )
        return tuple(float(x) for x in res)
    return (s1[2], s2[2], 0.0, incl, 0.0, phi_ref, 0.0)


def reconstruct_pols(jmodes, incl=None, phi0=0.0):
    """Reconstruct (hp, hc) from JModeWaveform at given inclination and phase."""
    theta_jn = jmodes.theta_jn if incl is None else float(incl)
    modes = jmodes.modes
    n_f = len(jmodes.freqs)

    if jmodes.is_aligned_single_stream:
        # Aligned-spin fast path: single intrinsic mode stream (or 5 aligned HM modes)
        h_p_tot = np.zeros(n_f, dtype=np.complex128)
        h_n_conj_tot = np.zeros(n_f, dtype=np.complex128)
        for k, (ell, mp) in enumerate(modes):
            # In aligned waveforms, phi0 shifts orbital phase: exp(+1j * mp * phi0)
            phase_orb = np.exp(1j * mp * phi0)
            ym = spin_weighted_y_m2(ell, -mp, theta_jn, 0.0)
            yp_c = np.conj(spin_weighted_y_m2(ell, +mp, theta_jn, 0.0))
            h_p_tot += ym * phase_orb * jmodes.h_pos[k]
            h_n_conj_tot += yp_c * phase_orb * jmodes.h_neg_conj[k]
    else:
        h_p_tot = np.zeros(n_f, dtype=np.complex128)
        h_n_conj_tot = np.zeros(n_f, dtype=np.complex128)
        for k, (ell, emm) in enumerate(modes):
            y_pos = spin_weighted_y_m2(ell, emm, theta_jn, phi0)
            y_neg_c = np.conj(y_pos)
            h_p_tot += y_pos * jmodes.h_pos[k]
            h_n_conj_tot += y_neg_c * jmodes.h_neg_conj[k]

    hp_j = 0.5 * (h_p_tot + h_n_conj_tot)
    hc_j = 0.5j * (h_p_tot - h_n_conj_tot)
    c2 = math.cos(-2.0 * jmodes.zeta_pol)
    s2 = math.sin(-2.0 * jmodes.zeta_pol)
    hp = c2 * hp_j - s2 * hc_j
    hc = s2 * hp_j + c2 * hc_j
    return hp, hc


def _precompute_wigner_terms():
    terms = {}
    for ell in (2, 3, 4):
        for mp_abs in range(1, ell + 1):
            for mp in (-mp_abs, mp_abs):
                for emm in range(-ell, ell + 1):
                    kmin = max(0, emm - mp)
                    kmax = min(ell + emm, ell - mp)
                    pref = math.sqrt(
                        math.factorial(ell + emm)
                        * math.factorial(ell - emm)
                        * math.factorial(ell + mp)
                        * math.factorial(ell - mp)
                    )
                    poly = []
                    for k in range(kmin, kmax + 1):
                        sign = -1.0 if ((k - emm + mp) & 1) else 1.0
                        denom = (
                            math.factorial(ell + emm - k)
                            * math.factorial(k)
                            * math.factorial(mp - emm + k)
                            * math.factorial(ell - mp - k)
                        )
                        poly.append(
                            (
                                pref * sign / denom,
                                2 * ell + emm - mp - 2 * k,
                                mp - emm + 2 * k,
                            )
                        )
                    terms[(ell, emm, mp)] = tuple(poly)
    return terms


_WIGNER_TERMS = _precompute_wigner_terms()


def _eval_wigner_from_pows(cb_pows, sb_pows, ell, emm, mp):
    terms = _WIGNER_TERMS.get((ell, emm, mp))
    if terms is None:
        return None
    c0, p0, q0 = terms[0]
    acc = c0 * cb_pows[p0] * sb_pows[q0]
    for coeff, p_cb, p_sb in terms[1:]:
        acc = acc + coeff * cb_pows[p_cb] * sb_pows[p_sb]
    return acc


def _twist_coprec_arrays(
    h_cp_all,
    coprec_modes,
    modes_j,
    al_by_mp,
    be_by_mp,
    ga_by_mp,
    off_angle,
    split_coprec=False,
):
    """Twist co-precessing mode array (M_cp, N) to J-frame (h_pos, h_neg_conj)."""
    if split_coprec:
        split_modes = []
        split_cp = []
        for k_cp, (ell, _) in enumerate(coprec_modes):
            for emm in range(-ell, ell + 1):
                split_modes.append((ell, emm))
                split_cp.append(k_cp)
        out_modes = tuple(split_modes)
        out_cp = tuple(split_cp)
    else:
        out_modes = modes_j
        out_cp = None

    if (
        modes_j == J_MODES_ALL
        and all(1 <= mp <= 4 for _, mp in coprec_modes)
        and all(2 <= ell <= 4 for ell, _ in coprec_modes)
    ):
        if isinstance(al_by_mp, np.ndarray):
            al4 = np.ascontiguousarray(al_by_mp, dtype=np.float64)
            be4 = np.ascontiguousarray(be_by_mp, dtype=np.float64)
            ga4 = np.ascontiguousarray(ga_by_mp, dtype=np.float64)
        else:
            n_f = h_cp_all.shape[1]
            z0 = np.zeros(n_f, dtype=np.float64)
            al4 = np.ascontiguousarray(
                np.vstack([al_by_mp.get(mp, z0) for mp in (1, 2, 3, 4)]),
                dtype=np.float64,
            )
            be4 = np.ascontiguousarray(
                np.vstack([be_by_mp.get(mp, z0) for mp in (1, 2, 3, 4)]),
                dtype=np.float64,
            )
            ga4 = np.ascontiguousarray(
                np.vstack([ga_by_mp.get(mp, z0) for mp in (1, 2, 3, 4)]),
                dtype=np.float64,
            )
        cp_ell = np.array([ell for ell, _ in coprec_modes], dtype=np.int64)
        cp_mp = np.array([mp for _, mp in coprec_modes], dtype=np.int64)
        h_pos, h_neg_conj = twist_coprec_c(
            np.ascontiguousarray(h_cp_all, dtype=np.complex128),
            al4,
            be4,
            ga4,
            float(off_angle),
            cp_ell,
            cp_mp,
            1 if split_coprec else 0,
        )
        return h_pos, h_neg_conj, out_modes, out_cp

    n_f = h_cp_all.shape[1]
    if split_coprec:
        h_pos = np.empty((len(out_modes), n_f), dtype=np.complex128)
        h_neg_conj = np.empty((len(out_modes), n_f), dtype=np.complex128)
    else:
        mode_index = {lm: idx for idx, lm in enumerate(modes_j)}
        h_pos = np.zeros((len(modes_j), n_f), dtype=np.complex128)
        h_neg_conj = np.zeros((len(modes_j), n_f), dtype=np.complex128)

    # Precompute cb^p, sb^p, exp(1j*mp*ga), and exp(-1j*m*(al-off_angle)) per mp
    mp_cache = {}
    for _, mp in coprec_modes:
        if mp in mp_cache:
            continue
        al_shifted = al_by_mp[mp] - off_angle
        be = be_by_mp[mp]
        ga = ga_by_mp[mp]
        cb = np.cos(0.5 * be)
        sb = np.sin(0.5 * be)
        cb_pows = [np.ones(n_f, dtype=np.float64)]
        sb_pows = [np.ones(n_f, dtype=np.float64)]
        for _ in range(8):
            cb_pows.append(cb_pows[-1] * cb)
            sb_pows.append(sb_pows[-1] * sb)
        e1 = np.exp(-1j * al_shifted)
        e1_c = np.conj(e1)
        exp_m = {0: np.ones(n_f, dtype=np.complex128)}
        cur_p, cur_n = exp_m[0], exp_m[0]
        for emm in range(1, 5):
            cur_p = cur_p * e1
            cur_n = cur_n * e1_c
            exp_m[emm] = cur_p
            exp_m[-emm] = cur_n
        mp_cache[mp] = (cb_pows, sb_pows, exp_m, np.exp(1j * mp * ga))

    flat_idx = 0
    for k_cp, (ell, mp) in enumerate(coprec_modes):
        cb_pows, sb_pows, exp_m, exp_gam_p = mp_cache[mp]
        h_cp_gam = h_cp_all[k_cp] * exp_gam_p
        sp = -1.0 if (mp & 1) else 1.0
        sn = -1.0 if ((ell + mp) & 1) else 1.0
        h_sp = sp * h_cp_gam
        h_sn = sn * h_cp_gam
        for emm in range(-ell, ell + 1):
            d_neg = _eval_wigner_from_pows(cb_pows, sb_pows, ell, emm, -mp)
            d_pos = _eval_wigner_from_pows(cb_pows, sb_pows, ell, emm, +mp)
            term_p = h_sp * d_neg * exp_m[emm]
            term_n = h_sn * d_pos * exp_m[-emm]
            if split_coprec:
                h_pos[flat_idx] = term_p
                h_neg_conj[flat_idx] = term_n
                flat_idx += 1
            else:
                j_idx = mode_index[(ell, emm)]
                h_pos[j_idx] += term_p
                h_neg_conj[j_idx] += term_n

    return h_pos, h_neg_conj, out_modes, out_cp


def twist_smooth_modes_to_j(smooth_data):
    """Twist co-precessing smooth mode data into JModeWaveform."""
    freqs = smooth_data.freqs
    cp_modes = smooth_data.coprec_modes
    h_cp_all = smooth_data.cp_amp * np.exp(1j * smooth_data.cp_phase)

    if smooth_data.approximant in ALIGNED_22_APPROXIMANTS or (
        smooth_data.approximant in ALIGNED_HM_APPROXIMANTS
    ):
        h_pos = h_cp_all.copy()
        h_neg_conj = np.empty_like(h_cp_all)
        for k, (ell, _) in enumerate(cp_modes):
            h_neg_conj[k] = ((-1) ** ell) * h_cp_all[k]
        return JModeWaveform(
            freqs=freqs,
            modes=cp_modes,
            h_pos=h_pos,
            h_neg_conj=h_neg_conj,
            theta_jn=smooth_data.theta_jn,
            alpha0=smooth_data.alpha0,
            phi_aligned=smooth_data.phi_aligned,
            zeta_pol=smooth_data.zeta_pol,
            approximant=smooth_data.approximant,
            chip=smooth_data.chip,
            is_aligned_single_stream=True,
        )

    modes_j = smooth_data.modes_j
    if smooth_data.alpha_by_mp is not None:
        al_by_mp = {mp: smooth_data.alpha_by_mp[i] for i, mp in enumerate((1, 2, 3, 4))}
        be_by_mp = {mp: smooth_data.beta_by_mp[i] for i, mp in enumerate((1, 2, 3, 4))}
        ga_by_mp = {mp: smooth_data.gamma_by_mp[i] for i, mp in enumerate((1, 2, 3, 4))}
    else:
        al_by_mp, be_by_mp, ga_by_mp = {}, {}, {}
        for mp in (1, 2, 3, 4):
            f_scaled = np.clip((2.0 / mp) * freqs, freqs[0], freqs[-1])
            al_by_mp[mp] = np.interp(f_scaled, freqs, smooth_data.alpha)
            be_by_mp[mp] = np.interp(f_scaled, freqs, smooth_data.beta)
            ga_by_mp[mp] = np.interp(f_scaled, freqs, smooth_data.gamma)

    if smooth_data.alpha_offset_mode == "xphm_pi_minus_alpha0":
        off_angle = math.pi - smooth_data.alpha0
    elif smooth_data.alpha_offset_mode == "xphm_minus_alpha0":
        off_angle = -smooth_data.alpha0
    else:
        off_angle = 0.0

    h_pos, h_neg_conj, _, _ = _twist_coprec_arrays(
        h_cp_all, cp_modes, modes_j, al_by_mp, be_by_mp, ga_by_mp, off_angle
    )

    return JModeWaveform(
        freqs=freqs,
        modes=modes_j,
        h_pos=h_pos,
        h_neg_conj=h_neg_conj,
        theta_jn=smooth_data.theta_jn,
        alpha0=smooth_data.alpha0,
        phi_aligned=smooth_data.phi_aligned,
        zeta_pol=smooth_data.zeta_pol,
        approximant=smooth_data.approximant,
        chip=smooth_data.chip,
        is_aligned_single_stream=False,
    )


class JModeGenerator:
    """Cached sparse-frequency J-frame mode extractor."""

    def __init__(
        self,
        approximant="IMRPhenomXPHM",
        prec_version=None,
        f_ref=None,
        coprec_modes=None,
    ):
        self.approximant = str(approximant)
        self.f_ref = None if f_ref is None else float(f_ref)
        self.prec_version = (
            DEFAULT_PHENOMX_PREC_VERSION if prec_version is None else int(prec_version)
        )
        self.coprec_modes = (
            COPREC_MODES_XPHM if coprec_modes is None else tuple(coprec_modes)
        )
        self._cp_dicts = {}
        self._one_mode_dicts = {}
        self._base_dict = self._make_base_dict()
        self._pv2_solve_mat_inv = self._build_pv2_solve_matrix()

    def _make_base_dict(self):
        lp = lal.CreateDict()
        if self.approximant in PREC_HM_APPROXIMANTS:
            # SimIMRPhenomXPCalculateModelParametersFromSourceFrame reads uninitialized
            # fMin under SpinTaylor PrecVersion >= 310; 300 gives exact J-frame map
            pv_map = 300 if self.prec_version >= 310 else self.prec_version
            ls.SimInspiralWaveformParamsInsertPhenomXPrecVersion(lp, pv_map)
        return lp

    def _get_cp_dict(self, ell, mp):
        key = (ell, mp)
        if key not in self._cp_dicts:
            lp = lal.CreateDict()
            if self.approximant in PREC_HM_APPROXIMANTS:
                ls.SimInspiralWaveformParamsInsertPhenomXPrecVersion(
                    lp, self.prec_version
                )
                ls.SimInspiralWaveformParamsInsertPhenomXReturnCoPrec(lp, 1)
            ma = ls.SimInspiralCreateModeArray()
            ls.SimInspiralModeArrayActivateMode(ma, int(ell), int(mp))
            ls.SimInspiralWaveformParamsInsertModeArray(lp, ma)
            self._cp_dicts[key] = lp
        return self._cp_dicts[key]

    def _get_one_mode_dict(self, ell, mp):
        key = (ell, mp)
        if key not in self._one_mode_dicts:
            lp = lal.CreateDict()
            if self.approximant in PREC_HM_APPROXIMANTS:
                ls.SimInspiralWaveformParamsInsertPhenomXPrecVersion(
                    lp, self.prec_version
                )
            ma = ls.SimInspiralCreateModeArray()
            ls.SimInspiralModeArrayActivateMode(ma, int(ell), int(mp))
            ls.SimInspiralWaveformParamsInsertModeArray(lp, ma)
            self._one_mode_dicts[key] = lp
        return self._one_mode_dicts[key]

    @staticmethod
    def _build_pv2_solve_matrix():
        # Matrix A_{r, k} = Y_{-2, 2, m_k}(theta_r, 0) for m_k in [-2..2]
        mat = np.empty((5, 5), dtype=np.complex128)
        for r, th in enumerate(_PV2_THETA_SOLVE):
            for c, emm in enumerate(range(-2, 3)):
                mat[r, c] = spin_weighted_y_m2(2, emm, th, 0.0)
        return np.linalg.inv(mat)

    @staticmethod
    def _make_fvec(freqs):
        fv = lal.CreateREAL8Vector(len(freqs))
        fv.data = np.asarray(freqs, dtype=np.float64)
        return fv

    def _extract_params_si(self, params):
        m1_si = float(params["mass1"]) * lal.MSUN_SI
        m2_si = float(params["mass2"]) * lal.MSUN_SI
        dist_si = float(params.get("distance", 100.0)) * 1e6 * lal.PC_SI
        incl = float(params.get("inclination", 0.0))
        phi_ref = float(params.get("coa_phase", 0.0))
        default_f_ref = 20.0 if self.f_ref is None else self.f_ref
        f_ref = float(params.get("f_ref", default_f_ref))
        s1 = (
            float(params.get("spin1x", 0.0)),
            float(params.get("spin1y", 0.0)),
            float(params.get("spin1z", 0.0)),
        )
        s2 = (
            float(params.get("spin2x", 0.0)),
            float(params.get("spin2y", 0.0)),
            float(params.get("spin2z", 0.0)),
        )
        return m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2

    def _extract_xphm_coprec(
        self, freqs, m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2
    ):
        need_prepend = (self.prec_version >= 310) and (freqs[0] >= f_ref)
        f_eval = np.concatenate(([0.5 * f_ref], freqs)) if need_prepend else freqs
        fv = self._make_fvec(f_eval)
        h_cp_arr = np.empty((len(self.coprec_modes), len(freqs)), dtype=np.complex128)
        for idx, (ell, mp) in enumerate(self.coprec_modes):
            hp_c, hc_c = ls.SimIMRPhenomXPHMFrequencySequence(
                fv,
                m1_si,
                m2_si,
                *s1,
                *s2,
                dist_si,
                incl,
                phi_ref,
                f_ref,
                self._get_cp_dict(ell, mp),
            )
            arr = hp_c.data.data + 1j * hc_c.data.data
            h_cp_arr[idx] = arr[1:] if need_prepend else arr
        return h_cp_arr

    def _extract_angles_onemode_fallback(
        self, f_arr, m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2
    ):
        """Extract exact (alpha_eff, beta, gamma) via 1xCoPrec + 2-3xOneMode(2, m)."""
        f_lo, f_hi = float(f_arr[0]), float(f_arr[-1])
        scaff_lo = np.geomspace(f_lo, min(4.0 * f_lo, f_hi), 96)
        scaff_hi = np.geomspace(f_lo, f_hi, 64)
        f_all = np.unique(np.concatenate((f_arr, scaff_lo, scaff_hi)))
        idx_map = np.searchsorted(f_all, f_arr)

        need_prepend = (self.prec_version >= 310) and (f_all[0] >= f_ref)
        f_eval = np.concatenate(([0.5 * f_ref], f_all)) if need_prepend else f_all
        fv = self._make_fvec(f_eval)

        lp_cp = self._get_cp_dict(2, 2)
        lp_1m = self._get_one_mode_dict(2, 2)
        hp_c, hc_c = ls.SimIMRPhenomXPHMFrequencySequence(
            fv, m1_si, m2_si, *s1, *s2, dist_si, incl, phi_ref, f_ref, lp_cp
        )
        h_cp = hp_c.data.data + 1j * hc_c.data.data
        if need_prepend:
            h_cp = h_cp[1:]

        def get_m(m_val):
            hp_m, _ = ls.SimIMRPhenomXPHMFrequencySequenceOneMode(
                fv,
                2,
                m_val,
                m1_si,
                m2_si,
                *s1,
                *s2,
                dist_si,
                incl,
                phi_ref,
                f_ref,
                lp_1m,
            )
            arr = hp_m.data.data
            return arr[1:] if need_prepend else arr

        abs_cp = np.abs(h_cp)
        max_cp = float(np.max(abs_cp))
        valid = abs_cp > 1e-15 * max(max_cp, 1e-60)
        h_safe = np.where(valid, h_cp, 1.0 + 0j)

        hm2 = get_m(-2)
        r_m2 = hm2 / h_safe
        abs_m2 = np.abs(r_m2)
        am2v = abs_m2[valid]
        use_pos = bool(np.any(am2v < 0.0625))
        use_neg = bool(np.any(am2v >= 0.0625))

        n_all = len(f_all)
        al_eff = np.zeros(n_all, dtype=np.float64)
        gam2 = np.zeros(n_all, dtype=np.float64)
        beta = np.zeros(n_all, dtype=np.float64)

        if use_neg and not use_pos:
            hm1 = get_m(-1)
            r_m1 = hm1 / h_safe
            v_mode = valid & (abs_m2 > 1e-6)
            am2m = abs_m2[v_mode]
            am1m = np.abs(r_m1[v_mode])
            cb = np.clip(am2m**0.25, 0.0, 1.0)
            sb_m1 = np.divide(am1m, 2.0 * cb**3, out=np.zeros_like(cb), where=cb > 0.5)
            sb = np.where(cb > 0.5, sb_m1, np.sqrt(np.maximum(0.0, 1.0 - cb * cb)))
            ns = np.hypot(cb, sb)
            beta[v_mode] = 2.0 * np.arctan2(sb / ns, cb / ns)
            pm2 = r_m2[v_mode] / am2m
            pm1 = np.divide(
                r_m1[v_mode],
                am1m,
                out=np.ones(len(am2m), dtype=np.complex128),
                where=am1m > 1e-12,
            )
            e_al = np.where(am1m > 1e-12, pm2 / pm1, 1.0 + 0j)
            al_v = np.unwrap(np.angle(e_al))
            al_eff[v_mode] = al_v
            gam2[v_mode] = np.unwrap(np.angle(pm2 * np.exp(-2j * al_v)))
            valid = v_mode
        elif use_pos and not use_neg:
            hp2 = get_m(+2)
            hp1 = get_m(+1)
            r_p2 = hp2 / h_safe
            r_p1 = hp1 / h_safe
            abs_p2 = np.abs(r_p2)
            v_mode = valid & (abs_p2 > 1e-6)
            ap2m = abs_p2[v_mode]
            ap1m = np.abs(r_p1[v_mode])
            sb = np.clip(ap2m**0.25, 0.0, 1.0)
            cb_p1 = np.divide(ap1m, 2.0 * sb**3, out=np.zeros_like(sb), where=sb > 0.5)
            cb = np.where(sb > 0.5, cb_p1, np.sqrt(np.maximum(0.0, 1.0 - sb * sb)))
            ns = np.hypot(cb, sb)
            beta[v_mode] = 2.0 * np.arctan2(sb / ns, cb / ns)
            pp2 = r_p2[v_mode] / ap2m
            pp1 = np.divide(
                r_p1[v_mode],
                ap1m,
                out=np.ones(len(ap2m), dtype=np.complex128),
                where=ap1m > 1e-12,
            )
            e_al = np.where(ap1m > 1e-12, pp1 / pp2, 1.0 + 0j)
            al_v = np.unwrap(np.angle(e_al))
            al_eff[v_mode] = al_v
            gam2[v_mode] = np.unwrap(np.angle(pp2 * np.exp(2j * al_v)))
            valid = v_mode
        else:
            hm1 = get_m(-1)
            hp2 = get_m(+2)
            hp1 = get_m(+1)
            r_m1 = hm1 / h_safe
            r_p2 = hp2 / h_safe
            r_p1 = hp1 / h_safe
            abs_p2 = np.abs(r_p2)
            v_mode = valid & ((abs_m2 + abs_p2) > 1e-6)
            am2m = abs_m2[v_mode]
            am1m = np.abs(r_m1[v_mode])
            ap2m = abs_p2[v_mode]
            ap1m = np.abs(r_p1[v_mode])
            neg_dom = am2m >= ap2m
            cb_neg = np.clip(am2m**0.25, 0.0, 1.0)
            sb_neg = np.divide(
                am1m,
                2.0 * np.maximum(am2m, 1e-30) ** 0.75,
                out=np.zeros_like(cb_neg),
                where=am2m > 1e-12,
            )
            sb_pos = np.clip(ap2m**0.25, 0.0, 1.0)
            cb_pos = np.divide(
                ap1m,
                2.0 * np.maximum(ap2m, 1e-30) ** 0.75,
                out=np.zeros_like(sb_pos),
                where=ap2m > 1e-12,
            )
            cb = np.where(neg_dom, cb_neg, cb_pos)
            sb = np.where(neg_dom, sb_neg, sb_pos)
            ns = np.hypot(cb, sb)
            beta[v_mode] = 2.0 * np.arctan2(sb / ns, cb / ns)
            ones_c = np.ones(len(am2m), dtype=np.complex128)
            pm2 = np.divide(r_m2[v_mode], am2m, out=ones_c.copy(), where=am2m > 1e-30)
            pm1 = np.divide(r_m1[v_mode], am1m, out=ones_c.copy(), where=am1m > 1e-12)
            pp2 = np.divide(r_p2[v_mode], ap2m, out=ones_c.copy(), where=ap2m > 1e-30)
            pp1 = np.divide(r_p1[v_mode], ap1m, out=ones_c.copy(), where=ap1m > 1e-12)
            e_al = np.where(
                neg_dom,
                np.where(am1m > 1e-12, pm2 / pm1, 1.0 + 0j),
                np.where(ap1m > 1e-12, pp1 / pp2, 1.0 + 0j),
            )
            al_v = np.unwrap(np.angle(e_al))
            al_eff[v_mode] = al_v
            e_2gam = np.where(
                neg_dom, pm2 * np.exp(-2j * al_v), pp2 * np.exp(2j * al_v)
            )
            gam2[v_mode] = np.unwrap(np.angle(e_2gam))
            valid = v_mode

        gam = 0.5 * gam2
        valid_idxs = np.where(valid)[0]
        if len(valid_idxs) >= 2 and not np.all(valid):
            i0, i1 = int(valid_idxs[-2]), int(valid_idxs[-1])
            df_end = max(float(f_all[i1] - f_all[i0]), 1e-12)
            d_al = (al_eff[i1] - al_eff[i0]) / df_end
            d_ga = (gam[i1] - gam[i0]) / df_end
            tail = ~valid & (np.arange(n_all) > i1)
            al_eff[tail] = al_eff[i1] + d_al * (f_all[tail] - f_all[i1])
            gam[tail] = gam[i1] + d_ga * (f_all[tail] - f_all[i1])
            beta[tail] = beta[i1]
        if len(valid_idxs) > 0:
            idx_t = int(valid_idxs[len(valid_idxs) // 3])
            f_test = 0.5 * f_all[idx_t]
            f_pt = np.array(
                [min(0.5 * f_ref, 0.5 * f_test), f_test, max(f_hi, 2.0 * f_test)],
                dtype=np.float64,
            )
            fv1 = self._make_fvec(f_pt)
            hp_c21, hc_c21 = ls.SimIMRPhenomXPHMFrequencySequence(
                fv1,
                m1_si,
                m2_si,
                *s1,
                *s2,
                dist_si,
                incl,
                phi_ref,
                f_ref,
                self._get_cp_dict(2, 1),
            )
            h_cp21_mid = (hp_c21.data.data + 1j * hc_c21.data.data)[1]
            m_test = -1 if beta[idx_t] <= 0.5 * math.pi else +1
            hp_21_m, _ = ls.SimIMRPhenomXPHMFrequencySequenceOneMode(
                fv1,
                2,
                m_test,
                m1_si,
                m2_si,
                *s1,
                *s2,
                dist_si,
                incl,
                phi_ref,
                f_ref,
                self._get_one_mode_dict(2, 1),
            )
            val_21 = hp_21_m.data.data[1]
            d_val = float(wigner_d_element(2, m_test, -1, np.array([beta[idx_t]]))[0])
            pred_21 = (
                -1.0
                * h_cp21_mid
                * d_val
                * np.exp(-1j * m_test * al_eff[idx_t] + 1j * gam[idx_t])
            )
            if np.real(val_21 * np.conj(pred_21)) < 0.0:
                gam += math.pi

        return al_eff[idx_map], beta[idx_map], gam[idx_map]

    def _extract_xphm_angles(
        self, freqs, m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2, chip, theta_jn
    ):
        """Return (alpha_4, beta_4, gamma_4, offset_mode) where shape is (4, N)."""
        n_f = len(freqs)
        f4 = np.concatenate((2.0 * freqs, freqs, (2.0 / 3.0) * freqs, 0.5 * freqs))

        use_msa = (self.prec_version in MSA_PREC_VERSIONS) and not (
            chip <= 1e-10 and abs(theta_jn - incl) > 0.1
        )
        if use_msa:
            fv4 = self._make_fvec(f4)
            al4, gam4, cb4 = ls.SimIMRPhenomXPMSAAngles(
                fv4, m1_si, m2_si, *s1, *s2, 0.0, f_ref, 2, self._base_dict
            )
            al = al4.data.reshape(4, n_f)
            ga = gam4.data.reshape(4, n_f)
            be = np.arccos(np.clip(cb4.data.reshape(4, n_f), -1.0, 1.0))
            off_mode = "xphm_minus_alpha0" if chip <= 1e-12 else "xphm_pi_minus_alpha0"
            return al, be, ga, off_mode

        f4_u, inv = np.unique(f4, return_inverse=True)
        al_u, be_u, ga_u = self._extract_angles_onemode_fallback(
            f4_u, m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2
        )
        return (
            al_u[inv].reshape(4, n_f),
            be_u[inv].reshape(4, n_f),
            ga_u[inv].reshape(4, n_f),
            "none",
        )

    def extract_smooth_modes(self, freqs, params):
        """Extract SmoothModeData on an arbitrary sorted positive frequency grid."""
        freqs_arr = np.ascontiguousarray(freqs, dtype=np.float64)
        n_f = len(freqs_arr)
        m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2 = self._extract_params_si(
            params
        )

        if self.approximant in ALIGNED_22_APPROXIMANTS:
            wf_kw = dict(params)
            wf_kw["approximant"] = self.approximant
            wf_kw["inclination"] = 0.0
            wf_kw["coa_phase"] = 0.0
            wf_kw["f_ref"] = float(
                params.get("f_ref", 0.0 if self.f_ref is None else self.f_ref)
            )
            hp0, _ = get_fd_waveform_sequence(sample_points=freqs_arr, **wf_kw)
            # H_n*(incl=0) = 2 * hp0 = conj(Y_{-2,2,2}(0,0)) * h0
            norm_y22 = math.sqrt(5.0 / (4.0 * math.pi))
            h0 = (2.0 / norm_y22) * np.asarray(hp0.data, dtype=np.complex128)
            amp = np.abs(h0)[None, :]
            phase = np.unwrap(np.angle(np.where(amp[0] > 0, h0, 1.0)))[None, :]
            return SmoothModeData(
                freqs=freqs_arr,
                coprec_modes=ALIGNED_22_MODES,
                cp_amp=amp,
                cp_phase=phase,
                alpha=None,
                beta=None,
                gamma=None,
                alpha_by_mp=None,
                beta_by_mp=None,
                gamma_by_mp=None,
                theta_jn=incl,
                alpha0=0.0,
                phi_aligned=phi_ref,
                zeta_pol=0.0,
                modes_j=ALIGNED_22_MODES,
                approximant=self.approximant,
                chip=0.0,
                alpha_offset_mode="none",
            )

        if self.approximant in ALIGNED_HM_APPROXIMANTS:
            fv = self._make_fvec(freqs_arr)
            chi1z, chi2z = s1[2], s2[2]
            cp_raw = np.empty((len(COPREC_MODES_XPHM), n_f), dtype=np.complex128)
            for idx, (ell, mp) in enumerate(COPREC_MODES_XPHM):
                arr = ls.SimIMRPhenomXHMFrequencySequenceOneMode(
                    fv,
                    m1_si,
                    m2_si,
                    chi1z,
                    chi2z,
                    ell,
                    -mp,
                    dist_si,
                    0.0,
                    f_ref,
                    self._base_dict,
                )
                cp_raw[idx] = ((-1j) ** mp) * arr.data.data
            amp = np.abs(cp_raw)
            phase = np.empty_like(amp)
            for idx in range(len(COPREC_MODES_XPHM)):
                valid = amp[idx] > 0.0
                ph = np.zeros(n_f, dtype=np.float64)
                if np.any(valid):
                    ph[valid] = np.unwrap(np.angle(cp_raw[idx, valid]))
                phase[idx] = ph
            return SmoothModeData(
                freqs=freqs_arr,
                coprec_modes=COPREC_MODES_XPHM,
                cp_amp=amp,
                cp_phase=phase,
                alpha=None,
                beta=None,
                gamma=None,
                alpha_by_mp=None,
                beta_by_mp=None,
                gamma_by_mp=None,
                theta_jn=incl,
                alpha0=0.0,
                phi_aligned=phi_ref,
                zeta_pol=0.0,
                modes_j=COPREC_MODES_XPHM,
                approximant=self.approximant,
                chip=0.0,
                alpha_offset_mode="none",
            )

        if self.approximant in PREC_HM_APPROXIMANTS:
            _, _, chip, theta_jn, alpha0, phi_al, zeta_pol = (
                ls.SimIMRPhenomXPCalculateModelParametersFromSourceFrame(
                    m1_si, m2_si, f_ref, phi_ref, incl, *s1, *s2, self._base_dict
                )
            )
            h_cp = self._extract_xphm_coprec(
                freqs_arr, m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2
            )
            al4, be4, ga4, off_mode = self._extract_xphm_angles(
                freqs_arr,
                m1_si,
                m2_si,
                dist_si,
                incl,
                phi_ref,
                f_ref,
                s1,
                s2,
                chip,
                theta_jn,
            )
            amp = np.abs(h_cp)
            phase = np.empty_like(amp)
            for idx in range(len(self.coprec_modes)):
                valid = amp[idx] > 1e-60
                ph = np.zeros(n_f, dtype=np.float64)
                if np.any(valid):
                    ph[valid] = np.unwrap(np.angle(h_cp[idx, valid]))
                phase[idx] = ph
            return SmoothModeData(
                freqs=freqs_arr,
                coprec_modes=self.coprec_modes,
                cp_amp=amp,
                cp_phase=phase,
                alpha=al4[1],
                beta=be4[1],
                gamma=ga4[1],
                alpha_by_mp=al4,
                beta_by_mp=be4,
                gamma_by_mp=ga4,
                theta_jn=float(theta_jn),
                alpha0=float(alpha0),
                phi_aligned=float(phi_al),
                zeta_pol=float(zeta_pol),
                modes_j=J_MODES_ALL,
                approximant=self.approximant,
                chip=float(chip),
                alpha_offset_mode=off_mode,
            )

        raise ValueError(
            f"extract_smooth_modes does not decompose approximant {self.approximant}"
        )

    def _extract_pv2_modes(self, freqs_arr, params):
        m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2 = self._extract_params_si(
            params
        )
        is_tidal = "NRTidalv2" in self.approximant
        pv_enum = ls.IMRPhenomPv2NRTidal_V if is_tidal else ls.IMRPhenomPv2_V
        nrt_ver = ls.NRTidalv2_V if is_tidal else ls.NoNRT_V
        chi1_l, chi2_l, chip, theta_j, alpha0, phic, zeta_pol = (
            ls.SimIMRPhenomPCalculateModelParametersFromSourceFrame(
                m1_si, m2_si, f_ref, phi_ref, incl, *s1, *s2, pv_enum
            )
        )
        lam1 = float(params.get("lambda1", 0.0))
        lam2 = float(params.get("lambda2", 0.0))

        fv = self._make_fvec(freqs_arr)
        n_f = len(freqs_arr)
        h_p_samples = np.empty((5, n_f), dtype=np.complex128)
        h_n_conj_samples = np.empty((5, n_f), dtype=np.complex128)
        for r, th in enumerate(_PV2_THETA_SOLVE):
            # SimIMRPhenomPFrequencySequence mutates extraParams under NRTidalv2
            extra = lal.CreateDict()
            if is_tidal:
                ls.SimInspiralWaveformParamsInsertTidalLambda1(extra, lam1)
                ls.SimInspiralWaveformParamsInsertTidalLambda2(extra, lam2)
            hp_r, hc_r = ls.SimIMRPhenomPFrequencySequence(
                fv,
                chi1_l,
                chi2_l,
                chip,
                float(th),
                m1_si,
                m2_si,
                dist_si,
                alpha0,
                phic,
                f_ref,
                pv_enum,
                nrt_ver,
                extra,
            )
            hpr = hp_r.data.data
            hcr = hc_r.data.data
            h_p_samples[r] = hpr - 1j * hcr
            h_n_conj_samples[r] = hpr + 1j * hcr

        h_pos = self._pv2_solve_mat_inv @ h_p_samples
        h_neg_conj = self._pv2_solve_mat_inv @ h_n_conj_samples

        return JModeWaveform(
            freqs=freqs_arr,
            modes=J_MODES_L2,
            h_pos=h_pos,
            h_neg_conj=h_neg_conj,
            theta_jn=float(theta_j),
            alpha0=float(alpha0),
            phi_aligned=float(phic),
            zeta_pol=float(zeta_pol),
            approximant=self.approximant,
            chip=float(chip),
            is_aligned_single_stream=False,
        )

    def extract_modes(self, freqs, params, split_coprec=False):
        """Fast direct extraction of complex J-frame mode streams on freqs."""
        freqs_arr = np.ascontiguousarray(freqs, dtype=np.float64)
        n_f = len(freqs_arr)

        if self.approximant in PREC_22_APPROXIMANTS:
            return self._extract_pv2_modes(freqs_arr, params)

        m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2 = self._extract_params_si(
            params
        )

        if self.approximant in ALIGNED_22_APPROXIMANTS:
            wf_kw = dict(params)
            wf_kw["approximant"] = self.approximant
            wf_kw["inclination"] = 0.0
            wf_kw["coa_phase"] = 0.0
            wf_kw["f_ref"] = float(
                params.get("f_ref", 0.0 if self.f_ref is None else self.f_ref)
            )
            hp0, _ = get_fd_waveform_sequence(sample_points=freqs_arr, **wf_kw)
            norm_y22 = math.sqrt(5.0 / (4.0 * math.pi))
            h0 = (2.0 / norm_y22) * np.asarray(hp0.data, dtype=np.complex128)
            h_pos = h0[None, :]
            h_neg_conj = h_pos.copy()
            return JModeWaveform(
                freqs=freqs_arr,
                modes=ALIGNED_22_MODES,
                h_pos=h_pos,
                h_neg_conj=h_neg_conj,
                theta_jn=incl,
                alpha0=0.0,
                phi_aligned=phi_ref,
                zeta_pol=0.0,
                approximant=self.approximant,
                chip=0.0,
                is_aligned_single_stream=True,
            )

        if self.approximant in ALIGNED_HM_APPROXIMANTS:
            fv = self._make_fvec(freqs_arr)
            chi1z, chi2z = s1[2], s2[2]
            h_pos = np.empty((len(COPREC_MODES_XPHM), n_f), dtype=np.complex128)
            h_neg_conj = np.empty_like(h_pos)
            for idx, (ell, mp) in enumerate(COPREC_MODES_XPHM):
                arr = ((-1j) ** mp) * ls.SimIMRPhenomXHMFrequencySequenceOneMode(
                    fv,
                    m1_si,
                    m2_si,
                    chi1z,
                    chi2z,
                    ell,
                    -mp,
                    dist_si,
                    0.0,
                    f_ref,
                    self._base_dict,
                ).data.data
                h_pos[idx] = arr
                h_neg_conj[idx] = ((-1) ** ell) * arr
            return JModeWaveform(
                freqs=freqs_arr,
                modes=COPREC_MODES_XPHM,
                h_pos=h_pos,
                h_neg_conj=h_neg_conj,
                theta_jn=incl,
                alpha0=0.0,
                phi_aligned=phi_ref,
                zeta_pol=0.0,
                approximant=self.approximant,
                chip=0.0,
                is_aligned_single_stream=True,
            )

        if self.approximant in PREC_HM_APPROXIMANTS:
            _, _, chip, theta_jn, alpha0, phi_al, zeta_pol = (
                ls.SimIMRPhenomXPCalculateModelParametersFromSourceFrame(
                    m1_si, m2_si, f_ref, phi_ref, incl, *s1, *s2, self._base_dict
                )
            )
            h_cp_all = self._extract_xphm_coprec(
                freqs_arr, m1_si, m2_si, dist_si, incl, phi_ref, f_ref, s1, s2
            )
            al4, be4, ga4, off_mode = self._extract_xphm_angles(
                freqs_arr,
                m1_si,
                m2_si,
                dist_si,
                incl,
                phi_ref,
                f_ref,
                s1,
                s2,
                chip,
                theta_jn,
            )
            if off_mode == "xphm_pi_minus_alpha0":
                off_angle = math.pi - alpha0
            elif off_mode == "xphm_minus_alpha0":
                off_angle = -alpha0
            else:
                off_angle = 0.0

            h_pos, h_neg_conj, out_modes, out_cp = _twist_coprec_arrays(
                h_cp_all,
                self.coprec_modes,
                J_MODES_ALL,
                al4,
                be4,
                ga4,
                off_angle,
                split_coprec=split_coprec,
            )

            return JModeWaveform(
                freqs=freqs_arr,
                modes=out_modes,
                h_pos=h_pos,
                h_neg_conj=h_neg_conj,
                theta_jn=float(theta_jn),
                alpha0=float(alpha0),
                phi_aligned=float(phi_al),
                zeta_pol=float(zeta_pol),
                approximant=self.approximant,
                chip=float(chip),
                is_aligned_single_stream=False,
                coprec_indices=out_cp,
            )

        raise ValueError(f"Unsupported approximant: {self.approximant}")


def prune_modes_by_snr(jmodes, target_snr=30.0, tol_nats=1e-4, psd_weights=None):
    """Prune modes whose maximum possible log-likelihood contribution < tol_nats.

    Uses the conservative Cauchy-Schwarz upper bound: if mode k has norm fraction
    w_k = ||h_k|| / max_j ||h_j||, dropping it changes logL by at most
    ~0.5 * (target_snr * w_k)^2 (plus cross-term <= target_snr^2 * w_k).
    We prune mode k only if (target_snr^2 * w_k) < tol_nats.
    """
    n_modes = len(jmodes.modes)
    if n_modes <= 1:
        return np.ones(n_modes, dtype=bool)
    if psd_weights is None:
        p_norm = np.sum(
            np.abs(jmodes.h_pos) ** 2 + np.abs(jmodes.h_neg_conj) ** 2, axis=1
        )
    else:
        p_norm = np.sum(
            (np.abs(jmodes.h_pos) ** 2 + np.abs(jmodes.h_neg_conj) ** 2)
            * psd_weights[None, :],
            axis=1,
        )
    amps = np.sqrt(p_norm)
    max_amp = float(np.max(amps))
    if max_amp <= 0.0:
        return np.ones(n_modes, dtype=bool)
    frac = amps / max_amp
    snr2 = float(target_snr) ** 2
    keep = (snr2 * frac) >= float(tol_nats)
    if not np.any(keep):
        keep[int(np.argmax(amps))] = True
    return keep
