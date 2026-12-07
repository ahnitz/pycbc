"""Unit tests for sparse J-frame mode extraction and mode-by-mode relative binning."""

import math
import time
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import logsumexp

from pycbc.detector import Detector
from pycbc.inference.models.marg_fast import marginalize_phase_distance_fft
from pycbc.inference.models.relbin import Relative
from pycbc.psd import aLIGOZeroDetHighPower
from pycbc.types import Array, FrequencySeries
from pycbc.waveform import get_fd_waveform, get_fd_waveform_sequence
from pycbc.waveform.waveform_modes import (
    get_fd_waveform_mode_sequence,
    prune_modes_by_snr,
    reconstruct_pols,
    twist_smooth_modes_to_j,
)


def _make_network_data(
    approximant,
    inj_params,
    f_lower,
    f_upper,
    duration,
    snr_target,
    dets=("H1", "L1"),
    ra=1.95,
    dec=-1.27,
    pol=0.82,
    tc=0.05,
):
    """Synthesize noiseless network FrequencySeries data and exact reference logL."""
    df = 1.0 / duration
    n_len = round(f_upper / df) + 1
    psd_arr = aLIGOZeroDetHighPower(n_len, df, f_lower).numpy()
    freqs = np.arange(n_len, dtype=np.float64) * df
    mask = (
        (freqs >= f_lower) & (freqs < f_upper) & (psd_arr > 0.0) & np.isfinite(psd_arr)
    )

    wf_kw = dict(inj_params)
    wf_kw.update(
        approximant=approximant,
        sample_points=Array(freqs[mask]),
        f_lower=f_lower,
        distance=1.0,
    )
    hp1, hc1 = get_fd_waveform_sequence(**wf_kw)
    hp1_arr = np.zeros(n_len, dtype=np.complex128)
    hc1_arr = np.zeros(n_len, dtype=np.complex128)
    hp1_arr[mask] = hp1.numpy()
    hc1_arr[mask] = hc1.numpy()

    h_sq = 0.0
    for det_name in dets:
        det = Detector(det_name)
        fp, fc = det.antenna_pattern(ra, dec, pol, tc)
        dt_det = det.time_delay_from_earth_center(ra, dec, tc)
        t_shift = tc + dt_det
        h_det = (fp * hp1_arr + fc * hc1_arr) * np.exp(-2j * np.pi * freqs * t_shift)
        h_sq += 4.0 * df * float(np.sum(np.abs(h_det[mask]) ** 2 / psd_arr[mask]))
    dist_true = float(np.sqrt(h_sq) / snr_target)

    hp_arr = hp1_arr / dist_true
    hc_arr = hc1_arr / dist_true

    data_fs = {}
    psd_fs = {}
    sh_exact = 0.0
    hh_exact = 0.0
    for det_name in dets:
        det = Detector(det_name)
        fp, fc = det.antenna_pattern(ra, dec, pol, tc)
        dt_det = det.time_delay_from_earth_center(ra, dec, tc)
        t_shift = tc + dt_det
        h_det = (fp * hp_arr + fc * hc_arr) * np.exp(-2j * np.pi * freqs * t_shift)
        data_fs[det_name] = FrequencySeries(h_det, delta_f=df, epoch=0.0)
        psd_fs[det_name] = FrequencySeries(psd_arr, delta_f=df, epoch=0.0)
        sh_exact += (
            4.0
            * df
            * float(np.real(np.sum(np.conj(h_det[mask]) * h_det[mask] / psd_arr[mask])))
        )
        hh_exact += (
            4.0 * df * float(np.real(np.sum(np.abs(h_det[mask]) ** 2 / psd_arr[mask])))
        )

    eval_params = dict(inj_params)
    eval_params.update(
        distance=dist_true,
        ra=ra,
        dec=dec,
        polarization=pol,
        tc=tc,
    )
    ll_exact = sh_exact - 0.5 * hh_exact
    return data_fs, psd_fs, eval_params, ll_exact, freqs, mask


class TestJModeGenerator(unittest.TestCase):
    """Verify exact J-frame mode extraction and smooth-mode decomposition."""

    def _assert_reconstruct_matches(
        self, approximant, params, tol=1e-12, prec_version=None
    ):
        freqs = np.geomspace(22.0, 480.0, 180)
        wf_kw = dict(params)
        wf_kw["approximant"] = approximant
        wf_kw.setdefault("f_ref", 20.0)
        if prec_version is not None:
            wf_kw["phenomx_prec_version"] = prec_version
        hp_ref, hc_ref = get_fd_waveform_sequence(sample_points=freqs, **wf_kw)

        jm = get_fd_waveform_mode_sequence(sample_points=freqs, **wf_kw)
        phi0 = jm.phi_aligned if jm.is_aligned_single_stream else 0.0
        hp_rec, hc_rec = reconstruct_pols(jm, phi0=phi0)

        err_p = float(
            np.linalg.norm(hp_rec - hp_ref.data) / np.linalg.norm(hp_ref.data)
        )
        err_c = float(
            np.linalg.norm(hc_rec - hc_ref.data) / np.linalg.norm(hc_ref.data)
        )
        self.assertLess(err_p, tol, f"{approximant} hp rel_err={err_p:.3e}")
        self.assertLess(err_c, tol, f"{approximant} hc rel_err={err_c:.3e}")
        return jm

    def test_aligned_22_and_hm_reconstruction(self):
        base = {
            "mass1": 18.0,
            "mass2": 7.5,
            "spin1z": 0.35,
            "spin2z": -0.25,
            "inclination": 0.72,
            "coa_phase": 1.15,
            "distance": 250.0,
        }
        for app in ("TaylorF2", "IMRPhenomD", "IMRPhenomXAS"):
            self._assert_reconstruct_matches(app, base, tol=1e-12)
        # OneMode evaluates exact modes without ChooseFD multibanding
        self._assert_reconstruct_matches("IMRPhenomXHM", base, tol=1e-7)
        import lal
        import lalsimulation as ls

        freqs = np.geomspace(22.0, 480.0, 180)
        fv = lal.CreateREAL8Vector(len(freqs))
        fv.data = freqs
        lp = lal.CreateDict()
        hp_hm, hc_hm = ls.SimIMRPhenomXHMFrequencySequence(
            fv,
            base["mass1"] * lal.MSUN_SI,
            base["mass2"] * lal.MSUN_SI,
            base["spin1z"],
            base["spin2z"],
            base["distance"] * 1e6 * lal.PC_SI,
            base["inclination"],
            base["coa_phase"],
            20.0,
            lp,
        )
        jm_hm = get_fd_waveform_mode_sequence(
            approximant="IMRPhenomXHM", sample_points=freqs, **dict(base, f_ref=20.0)
        )
        hp_r, hc_r = reconstruct_pols(jm_hm, phi0=jm_hm.phi_aligned)
        self.assertLess(
            float(
                np.linalg.norm(hp_r - hp_hm.data.data) / np.linalg.norm(hp_hm.data.data)
            ),
            1e-7,
        )
        self.assertLess(
            float(
                np.linalg.norm(hc_r - hc_hm.data.data) / np.linalg.norm(hc_hm.data.data)
            ),
            1e-7,
        )

        # Verify TaylorF2 also matches get_fd_waveform when f_ref is omitted
        p_no_fref = {
            "mass1": 1.4,
            "mass2": 1.35,
            "spin1z": 0.02,
            "spin2z": -0.01,
            "inclination": 0.5,
            "coa_phase": 0.7,
            "distance": 100.0,
            "f_lower": 20.0,
            "f_final": 512.0,
            "delta_f": 1.0,
        }
        hp_fd, hc_fd = get_fd_waveform(approximant="TaylorF2", **p_no_fref)
        f_fd = hp_fd.sample_frequencies.numpy()
        m_fd = (f_fd >= 20.0) & (f_fd < 512.0)
        jm_tf2 = get_fd_waveform_mode_sequence(
            approximant="TaylorF2", sample_points=f_fd[m_fd], **p_no_fref
        )
        hp_r, hc_r = reconstruct_pols(jm_tf2, phi0=jm_tf2.phi_aligned)
        self.assertLess(
            np.linalg.norm(hp_r - hp_fd.numpy()[m_fd])
            / np.linalg.norm(hp_fd.numpy()[m_fd]),
            1e-12,
        )
        self.assertLess(
            np.linalg.norm(hc_r - hc_fd.numpy()[m_fd])
            / np.linalg.norm(hc_fd.numpy()[m_fd]),
            1e-12,
        )

    def test_precessing_pv2_and_nrtidalv2(self):
        p_pv2 = {
            "mass1": 12.0,
            "mass2": 5.0,
            "spin1x": 0.3,
            "spin1y": -0.2,
            "spin1z": 0.4,
            "spin2x": -0.1,
            "spin2y": 0.25,
            "spin2z": -0.15,
            "inclination": 0.85,
            "coa_phase": 0.9,
            "distance": 300.0,
            "f_ref": 20.0,
        }
        self._assert_reconstruct_matches("IMRPhenomPv2", p_pv2, tol=1e-12)

        p_nrt = {
            "mass1": 1.42,
            "mass2": 1.33,
            "spin1x": 0.03,
            "spin1y": -0.02,
            "spin1z": 0.02,
            "spin2x": -0.01,
            "spin2y": 0.02,
            "spin2z": -0.01,
            "lambda1": 320.0,
            "lambda2": 410.0,
            "inclination": 0.65,
            "coa_phase": 1.4,
            "distance": 120.0,
            "f_ref": 20.0,
        }
        self._assert_reconstruct_matches("IMRPhenomPv2_NRTidalv2", p_nrt, tol=1e-11)

    def test_xphm_all_prec_versions_and_extremes(self):
        strong_prec = {
            "mass1": 35.0,
            "mass2": 20.0,
            "spin1x": 0.5,
            "spin1y": 0.3,
            "spin1z": 0.2,
            "spin2x": -0.3,
            "spin2y": 0.4,
            "spin2z": -0.2,
            "inclination": 0.95,
            "coa_phase": 1.1,
            "distance": 400.0,
            "f_ref": 20.0,
        }
        # Compare PrecVersion=300 vs ChooseFD sequence (with LAL multibanding)
        self._assert_reconstruct_matches(
            "IMRPhenomXPHM", strong_prec, tol=1e-6, prec_version=300
        )

        # Direct LAL verification across PrecVersion 300, 223, 102, and extremes
        import lal
        import lalsimulation as ls

        freqs = np.geomspace(22.0, 480.0, 160)
        fv = lal.CreateREAL8Vector(len(freqs))
        fv.data = freqs

        cases = [
            ("pv300_strong", 300, strong_prec, 1e-12),
            ("pv223_strong", 223, strong_prec, 1e-12),
            ("pv102_nnlo", 102, strong_prec, 1e-12),
            (
                "beta_zero_aligned",
                300,
                dict(
                    strong_prec,
                    spin1x=0.0,
                    spin1y=0.0,
                    spin1z=0.6,
                    spin2x=0.0,
                    spin2y=0.0,
                    spin2z=-0.4,
                ),
                1e-11,
            ),
            (
                "beta_pi_anti_aligned",
                300,
                dict(
                    strong_prec,
                    mass1=25.0,
                    mass2=20.0,
                    spin1x=0.0,
                    spin1y=0.0,
                    spin1z=-0.95,
                    spin2x=0.0,
                    spin2y=0.0,
                    spin2z=-0.9,
                ),
                1e-5,
            ),
            (
                "q8_high_spin",
                300,
                dict(
                    strong_prec,
                    mass1=40.0,
                    mass2=5.0,
                    spin1x=0.7,
                    spin1y=0.4,
                    spin1z=0.55,
                    spin2x=-0.3,
                    spin2y=0.2,
                    spin2z=0.1,
                ),
                1e-11,
            ),
        ]
        for label, pv, p, tol in cases:
            lp = lal.CreateDict()
            ls.SimInspiralWaveformParamsInsertPhenomXPrecVersion(lp, pv)
            hp_lal, hc_lal = ls.SimIMRPhenomXPHMFrequencySequence(
                fv,
                p["mass1"] * lal.MSUN_SI,
                p["mass2"] * lal.MSUN_SI,
                p["spin1x"],
                p["spin1y"],
                p["spin1z"],
                p["spin2x"],
                p["spin2y"],
                p["spin2z"],
                p["distance"] * 1e6 * lal.PC_SI,
                p["inclination"],
                p["coa_phase"],
                p["f_ref"],
                lp,
            )
            jm = get_fd_waveform_mode_sequence(
                approximant="IMRPhenomXPHM",
                sample_points=freqs,
                phenomx_prec_version=pv,
                **p,
            )
            hp_r, hc_r = reconstruct_pols(jm, phi0=0.0)
            ep = float(
                np.linalg.norm(hp_r - hp_lal.data.data)
                / np.linalg.norm(hp_lal.data.data)
            )
            ec = float(
                np.linalg.norm(hc_r - hc_lal.data.data)
                / np.linalg.norm(hc_lal.data.data)
            )
            self.assertLess(ep, tol, f"{label} hp rel_err={ep:.3e}")
            self.assertLess(ec, tol, f"{label} hc rel_err={ec:.3e}")

    def test_smooth_modes_roundtrip_and_pruning(self):
        freqs = np.geomspace(22.0, 480.0, 150)
        p_xphm = {
            "mass1": 35.0,
            "mass2": 22.0,
            "spin1x": 0.4,
            "spin1y": 0.25,
            "spin1z": 0.3,
            "spin2x": -0.2,
            "spin2y": 0.3,
            "spin2z": -0.1,
            "inclination": 0.85,
            "coa_phase": 1.1,
            "distance": 300.0,
            "f_ref": 20.0,
        }
        p_al = dict(
            p_xphm,
            spin1x=0.0,
            spin1y=0.0,
            spin1z=0.3,
            spin2x=0.0,
            spin2y=0.0,
            spin2z=-0.1,
        )
        for app, pv, p_use in (
            ("TaylorF2", None, p_al),
            ("IMRPhenomXAS", None, p_al),
            ("IMRPhenomXHM", None, p_al),
            ("IMRPhenomXPHM", 300, p_xphm),
            ("IMRPhenomXPHM", 223, p_xphm),
        ):
            kw_sm = dict(p_use, approximant=app, sample_points=freqs)
            if pv is not None:
                kw_sm["phenomx_prec_version"] = pv
            jm_direct = get_fd_waveform_mode_sequence(**kw_sm)
            sm = get_fd_waveform_mode_sequence(smooth=True, **kw_sm)
            jm_tw = twist_smooth_modes_to_j(sm)
            err_p = float(
                np.linalg.norm(jm_tw.h_pos - jm_direct.h_pos)
                / np.linalg.norm(jm_direct.h_pos)
            )
            err_n = float(
                np.linalg.norm(jm_tw.h_neg_conj - jm_direct.h_neg_conj)
                / np.linalg.norm(jm_direct.h_neg_conj)
            )
            self.assertLess(
                err_p, 1e-12, f"{app} pv={pv} smooth->J h_pos diff={err_p:.3e}"
            )
            self.assertLess(
                err_n, 1e-12, f"{app} pv={pv} smooth->J h_neg diff={err_n:.3e}"
            )

        # Verify SNR mode pruning drops negligible aligned/edge modes
        jm_al = get_fd_waveform_mode_sequence(
            approximant="IMRPhenomXPHM", sample_points=freqs, **p_al
        )
        keep = prune_modes_by_snr(jm_al, target_snr=20.0, tol_nats=1e-4)
        self.assertTrue(np.any(keep))
        self.assertLess(int(np.sum(keep)), len(jm_al.modes))


def _make_mode_relative(
    data_fs,
    psd_fs,
    fid_params,
    approximant,
    f_lower,
    f_upper,
    eps,
    max_bin_df=8.0,
    prune_modes=False,
    tc_center=0.0,
):
    vparams = [
        "mass1",
        "mass2",
        "tc",
        "ra",
        "dec",
        "polarization",
        "inclination",
        "coa_phase",
        "distance",
    ]
    return Relative(
        vparams,
        data_fs,
        low_frequency_cutoff=dict.fromkeys(data_fs, f_lower),
        high_frequency_cutoff=dict.fromkeys(data_fs, f_upper),
        psds=psd_fs,
        static_params={"approximant": approximant},
        fiducial_params=fid_params,
        epsilon=eps,
        mode_decomposition=True,
        max_bin_df=max_bin_df,
        prune_modes=prune_modes,
        tc_center=tc_center,
        reference_distance=100.0,
        marginalize_phase=False,
    )


def _eval_relbin_loglr(rb, params):
    rb.update(**params)
    return float(rb.loglr)


class TestModeRelBin(unittest.TestCase):
    """Verify < 1e-3 nats logL accuracy, < 1 s setup, and 1-core speed."""

    def _run_relbin_case(
        self,
        label,
        approximant,
        inj_params,
        fid_params,
        f_lower,
        f_upper,
        duration,
        snr_target,
        tc=0.05,
        eps=0.05,
        max_bin_df=6.0,
        prune_modes=False,
        tol_nats=1e-3,
    ):
        data_fs, psd_fs, eval_p, ll_exact, _, _ = _make_network_data(
            approximant,
            inj_params,
            f_lower,
            f_upper,
            duration,
            snr_target,
            tc=tc,
        )
        t0 = time.perf_counter()
        rb = _make_mode_relative(
            data_fs,
            psd_fs,
            fid_params,
            approximant=approximant,
            f_lower=f_lower,
            f_upper=f_upper,
            eps=eps,
            max_bin_df=max_bin_df,
            prune_modes=prune_modes,
        )
        setup_ms = (time.perf_counter() - t0) * 1000.0
        self.assertLess(setup_ms, 1000.0, f"{label} setup={setup_ms:.1f}ms >= 1000ms")

        ll_rb = _eval_relbin_loglr(rb, eval_p)
        err = abs(ll_rb - ll_exact)
        self.assertLess(err, tol_nats, f"{label} ll_err={err:.3e} >= {tol_nats}")

        # 1-core timing breakdown
        ra = eval_p["ra"]
        dec = eval_p["dec"]
        pol = eval_p["polarization"]
        n_rep = 50
        t1 = time.perf_counter()
        for _ in range(n_rep):
            rb._extract_jmodes(rb.f_edges, eval_p)
        mg_ms = (time.perf_counter() - t1) * 1000.0 / n_rep

        t1 = time.perf_counter()
        for _ in range(n_rep):
            rb.evaluate_harmonics(eval_p, ra, dec, pol, tc)
        tot_ms = (time.perf_counter() - t1) * 1000.0 / n_rep
        rb_ms = tot_ms - mg_ms
        print(
            f"[Relative(mode_decomposition)] {label}: bins={rb.n_bins}, "
            f"active={rb.n_active_modes}, setup={setup_ms:.1f}ms, mg={mg_ms:.3f}ms, "
            f"rb={rb_ms:.3f}ms, tot={tot_ms:.3f}ms, |err|={err:.3e} nats"
        )
        return rb, eval_p

    def test_class_a_bns_taylorf2_and_pv2_nrtidalv2(self):
        inj_tf2 = {
            "mass1": 1.4,
            "mass2": 1.35,
            "spin1z": 0.02,
            "spin2z": -0.01,
            "inclination": 0.5,
            "coa_phase": 0.7,
        }
        fid_tf2 = dict(inj_tf2, mass1=1.4005, mass2=1.3495)
        self._run_relbin_case(
            "ClassA_TF2_256s",
            "TaylorF2",
            inj_tf2,
            fid_tf2,
            20.0,
            2048.0,
            256.0,
            20.0,
            tc=0.07,
            eps=0.05,
            max_bin_df=6.0,
        )

        inj_nrt = {
            "mass1": 1.4,
            "mass2": 1.35,
            "spin1x": 0.02,
            "spin1y": 0.01,
            "spin1z": 0.02,
            "spin2x": -0.01,
            "spin2y": 0.02,
            "spin2z": -0.01,
            "lambda1": 300.0,
            "lambda2": 350.0,
            "inclination": 0.6,
            "coa_phase": 0.7,
        }
        fid_nrt = dict(inj_nrt, mass1=1.4005, mass2=1.3495)
        self._run_relbin_case(
            "ClassA_Pv2NRT2_128s",
            "IMRPhenomPv2_NRTidalv2",
            inj_nrt,
            fid_nrt,
            20.0,
            2048.0,
            128.0,
            20.0,
            tc=-0.09,
            eps=0.05,
            max_bin_df=6.0,
        )

    def test_class_b_nsbh_xhm_and_xphm(self):
        inj_xhm = {
            "mass1": 12.0,
            "mass2": 1.5,
            "spin1z": 0.4,
            "spin2z": 0.0,
            "inclination": 0.8,
            "coa_phase": 1.1,
        }
        fid_xhm = dict(inj_xhm, mass1=11.98, mass2=1.502, spin1z=0.38)
        self._run_relbin_case(
            "ClassB_XHM_NSBH_32s",
            "IMRPhenomXHM",
            inj_xhm,
            fid_xhm,
            20.0,
            1024.0,
            32.0,
            20.0,
            tc=-0.08,
            eps=0.04,
            max_bin_df=6.0,
        )

        inj_xphm = {
            "mass1": 12.0,
            "mass2": 1.5,
            "spin1x": 0.3,
            "spin1y": 0.2,
            "spin1z": 0.3,
            "spin2x": 0.0,
            "spin2y": 0.0,
            "spin2z": 0.0,
            "inclination": 0.8,
            "coa_phase": 1.1,
        }
        fid_xphm = dict(inj_xphm, mass1=11.99, mass2=1.501, spin1x=0.28)
        self._run_relbin_case(
            "ClassB_XPHM_NSBH_32s",
            "IMRPhenomXPHM",
            inj_xphm,
            fid_xphm,
            20.0,
            1024.0,
            32.0,
            20.0,
            tc=0.12,
            eps=0.04,
            max_bin_df=6.0,
        )

    def test_class_c_bbh_xphm_snr_sweep_nulls_and_pruning(self):
        inj_bbh = {
            "mass1": 35.0,
            "mass2": 25.0,
            "spin1x": 0.4,
            "spin1y": 0.2,
            "spin1z": 0.3,
            "spin2x": -0.2,
            "spin2y": 0.3,
            "spin2z": -0.1,
            "inclination": 0.9,
            "coa_phase": 1.2,
        }
        fid_bbh = {
            "mass1": 35.5,
            "mass2": 24.7,
            "spin1x": 0.35,
            "spin1y": 0.2,
            "spin1z": 0.3,
            "spin2x": -0.2,
            "spin2y": 0.3,
            "spin2z": -0.1,
            "inclination": 0.9,
            "coa_phase": 1.2,
        }
        for snr, eps, mdf in ((12.0, 0.08, 8.0), (30.0, 0.08, 8.0), (100.0, 0.03, 4.0)):
            self._run_relbin_case(
                f"ClassC_XPHM_SNR{int(snr)}",
                "IMRPhenomXPHM",
                inj_bbh,
                fid_bbh,
                20.0,
                1024.0,
                8.0,
                snr,
                tc=0.11,
                eps=eps,
                max_bin_df=mdf,
            )

        # Verify inclination null (0.0 and pi/2) + mode pruning toggle
        for incl in (0.0, 0.5 * math.pi):
            inj_null = dict(inj_bbh, inclination=incl)
            fid_null = dict(fid_bbh, inclination=incl)
            for prune in (False, True):
                self._run_relbin_case(
                    f"ClassC_incl{incl:.2f}_prune{int(prune)}",
                    "IMRPhenomXPHM",
                    inj_null,
                    fid_null,
                    20.0,
                    1024.0,
                    8.0,
                    30.0,
                    tc=-0.14,
                    eps=0.06,
                    max_bin_df=8.0,
                    prune_modes=prune,
                )

    def test_tc_grid_and_end_to_end_marg_fast(self):
        inj_bbh = {
            "mass1": 35.0,
            "mass2": 25.0,
            "spin1x": 0.4,
            "spin1y": 0.2,
            "spin1z": 0.3,
            "spin2x": -0.2,
            "spin2y": 0.3,
            "spin2z": -0.1,
            "inclination": 0.9,
            "coa_phase": 1.2,
        }
        fid_bbh = dict(inj_bbh, mass1=35.5, mass2=24.7, spin1x=0.35)
        data_fs, psd_fs, eval_p, ll_exact, _freqs, _mask = _make_network_data(
            "IMRPhenomXPHM",
            inj_bbh,
            20.0,
            1024.0,
            8.0,
            30.0,
            tc=0.04,
        )
        rb = _make_mode_relative(
            data_fs,
            psd_fs,
            fid_bbh,
            approximant="IMRPhenomXPHM",
            f_lower=20.0,
            f_upper=1024.0,
            eps=0.08,
            max_bin_df=8.0,
        )
        ra, dec, pol = eval_p["ra"], eval_p["dec"], eval_p["polarization"]

        # Verify evaluate_harmonics across the full +/-0.15s tc window
        for tc_test in (-0.15, -0.05, 0.04, 0.15):
            data_tc, psd_tc, eval_tc, ll_ex_tc, _, _ = _make_network_data(
                "IMRPhenomXPHM",
                inj_bbh,
                20.0,
                1024.0,
                8.0,
                25.0,
                tc=tc_test,
            )
            rb_tc = _make_mode_relative(
                data_tc,
                psd_tc,
                fid_bbh,
                approximant="IMRPhenomXPHM",
                f_lower=20.0,
                f_upper=1024.0,
                eps=0.08,
                max_bin_df=8.0,
            )
            self.assertLess(abs(_eval_relbin_loglr(rb_tc, eval_tc) - ll_ex_tc), 1e-3)

        # Verify batched tc grid at center point
        tcs = np.array([-0.15, -0.05, 0.04, 0.09, 0.15])
        c_grid, q_g = rb.evaluate_harmonics_tc_grid(eval_p, ra, dec, pol, tcs)
        c_mid, q_mid = rb.evaluate_harmonics(eval_p, ra, dec, pol, 0.04)
        self.assertLess(float(np.max(np.abs(c_grid[2] - c_mid))), 1e-10)
        self.assertLess(float(np.max(np.abs(q_g - q_mid))), 1e-9)

        # Verify end-to-end marginalize_phase_distance_fft vs dense phi0 x quad d_L
        c_n, q_n = rb.evaluate_harmonics(eval_p, ra, dec, pol, 0.04)
        d_min, d_max = 10.0, 2000.0
        norm_v = d_max**3 - d_min**3
        log_norm = math.log(3.0 / norm_v)

        def log_prior(d):
            d_arr = np.asarray(d, dtype=np.float64)
            out = np.full_like(d_arr, -np.inf)
            ok = (d_arr >= d_min) & (d_arr <= d_max)
            out[ok] = log_norm + 2.0 * np.log(d_arr[ok])
            return out

        logl_marg = marginalize_phase_distance_fft(
            c_n, q_n, dref=100.0, dmin=d_min, dmax=d_max, dist_prior=log_prior
        )
        n_phi = 2048
        phis = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
        ll_phi = np.empty(n_phi, dtype=np.float64)
        for idx_p, ph in enumerate(phis):
            s_v, h_v = rb.sh_hh_at_phase(c_n, q_n, ph)
            ll_pk = 0.5 * (s_v * s_v) / h_v if (s_v > 0 and h_v > 0) else 0.0

            def integ(d, sv=s_v, hv=h_v, pk=ll_pk):
                u = 100.0 / d
                return (3.0 * d * d / norm_v) * math.exp(u * sv - 0.5 * u * u * hv - pk)

            d_p = 100.0 * h_v / s_v if s_v > 1e-12 else d_max
            pts = [x for x in (d_p * 0.5, d_p, d_p * 1.5) if d_min < x < d_max]
            val, _ = quad(
                integ, d_min, d_max, points=pts, epsabs=1e-13, epsrel=1e-12, limit=200
            )
            ll_phi[idx_p] = ll_pk + math.log(max(val, 1e-300))
        logl_bf = float(logsumexp(ll_phi) - math.log(n_phi))
        self.assertLess(abs(logl_marg - logl_bf), 1e-4)
        self.assertLess(abs(_eval_relbin_loglr(rb, eval_p) - ll_exact), 1e-3)

        # Verify evaluate_harmonics* raises RuntimeError when mode_decomposition=False
        rb_plain = Relative(
            [
                "mass1",
                "mass2",
                "spin1x",
                "spin1z",
                "spin2z",
                "tc",
                "ra",
                "dec",
                "polarization",
                "inclination",
                "coa_phase",
                "distance",
            ],
            data_fs,
            low_frequency_cutoff=dict.fromkeys(data_fs, 20.0),
            high_frequency_cutoff=dict.fromkeys(data_fs, 1024.0),
            psds=psd_fs,
            static_params={"approximant": "IMRPhenomXPHM"},
            fiducial_params=dict(eval_p, **fid_bbh),
            epsilon=0.08,
            mode_decomposition=False,
        )
        with self.assertRaises(RuntimeError):
            rb_plain.evaluate_harmonics(eval_p, ra, dec, pol, 0.04)
        with self.assertRaises(RuntimeError):
            rb_plain.evaluate_harmonics_tc_grid(eval_p, ra, dec, pol, tcs)


if __name__ == "__main__":
    unittest.main()
