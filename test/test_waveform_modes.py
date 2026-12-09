"""Unit tests for pycbc.waveform.waveform_modes sparse-mode & plugin upgrade."""

import math
import unittest

import numpy as np

from pycbc import pnutils
from pycbc.waveform import (
    JModeWaveform,
    SmoothModeData,
    fd_waveform_mode_sequence_approximants,
    get_fd_waveform_mode_sequence,
    get_fd_waveform_sequence,
    smooth_fd_mode_sequence_approximants,
    td_waveform_to_fd_waveform,
)
from pycbc.waveform.plugin import add_custom_waveform, add_custom_waveform_modes
from pycbc.waveform.waveform_modes import (
    ALIGNED_22_MODES,
    get_smooth_mode_carriers,
    get_td_waveform_modes,
    j_to_source_frame,
    reconstruct_pols,
    rescale_smooth_modes_to_mass,
    source_to_j_frame,
    sum_modes,
    twist_smooth_modes_to_j,
)


class TestWaveformModeSequence(unittest.TestCase):
    """Verify 4-tier dispatch, plugins, smooth-mode roundtrip, and M-scaling."""

    def _assert_matches_fd_seq(self, approximant, params, tol=1e-12):
        freqs = np.geomspace(22.0, 480.0, 140)
        kw = dict(params, approximant=approximant, f_ref=params.get("f_ref", 20.0))
        hp_ref, hc_ref = get_fd_waveform_sequence(sample_points=freqs, **kw)
        jm = get_fd_waveform_mode_sequence(sample_points=freqs, **kw)
        phi0 = jm.phi_aligned if jm.is_aligned_single_stream else 0.0
        hp_r, hc_r = reconstruct_pols(jm, phi0=phi0)
        ep = float(np.linalg.norm(hp_r - hp_ref.data) / np.linalg.norm(hp_ref.data))
        ec = float(np.linalg.norm(hc_r - hc_ref.data) / np.linalg.norm(hc_ref.data))
        self.assertLess(ep, tol, f"{approximant} hp err={ep:.3e}")
        self.assertLess(ec, tol, f"{approximant} hc err={ec:.3e}")
        return jm

    def test_registered_handlers_and_tier2_aligned(self):
        p_al = {
            "mass1": 18.0,
            "mass2": 7.5,
            "spin1z": 0.35,
            "spin2z": -0.25,
            "inclination": 0.72,
            "coa_phase": 1.15,
            "distance": 250.0,
            "f_ref": 20.0,
        }
        p_prec = {
            "mass1": 35.0,
            "mass2": 22.0,
            "spin1x": 0.35,
            "spin1y": -0.2,
            "spin1z": 0.3,
            "spin2x": -0.15,
            "spin2y": 0.25,
            "spin2z": -0.2,
            "inclination": 0.85,
            "coa_phase": 1.1,
            "distance": 300.0,
            "f_ref": 20.0,
        }
        p_bns = {
            "mass1": 1.45,
            "mass2": 1.35,
            "spin1x": 0.05,
            "spin1y": 0.02,
            "spin1z": 0.03,
            "spin2x": -0.03,
            "spin2y": 0.04,
            "spin2z": -0.02,
            "lambda1": 400.0,
            "lambda2": 500.0,
            "inclination": 0.6,
            "coa_phase": 0.8,
            "distance": 100.0,
            "f_ref": 20.0,
        }
        self.assertIn("IMRPhenomXPHM", fd_waveform_mode_sequence_approximants())
        self.assertIn("IMRPhenomXPHM", smooth_fd_mode_sequence_approximants())

        self._assert_matches_fd_seq("TaylorF2", p_al, tol=1e-12)
        self._assert_matches_fd_seq("IMRPhenomXHM", p_al, tol=1e-5)
        self._assert_matches_fd_seq("IMRPhenomPv2", p_prec, tol=1e-12)
        self._assert_matches_fd_seq("IMRPhenomPv2_NRTidalv2", p_bns, tol=1e-11)
        self._assert_matches_fd_seq(
            "IMRPhenomXPHM", dict(p_prec, phenomx_prec_version=300), tol=1e-5
        )
        self._assert_matches_fd_seq(
            "IMRPhenomXPHM", dict(p_prec, phenomx_prec_version=223), tol=1e-5
        )
        self._assert_matches_fd_seq("IMRPhenomXPHM-SpinTaylor", p_prec, tol=5e-5)

        # Verify exact match against direct un-multibanded LAL XPHM Sequence
        import lal
        import lalsimulation as ls

        freqs = np.geomspace(22.0, 480.0, 140)
        fv = lal.CreateREAL8Vector(len(freqs))
        fv.data = freqs
        for pv in (300, 223):
            lp = lal.CreateDict()
            ls.SimInspiralWaveformParamsInsertPhenomXPrecVersion(lp, pv)
            hp_lal, hc_lal = ls.SimIMRPhenomXPHMFrequencySequence(
                fv,
                p_prec["mass1"] * lal.MSUN_SI,
                p_prec["mass2"] * lal.MSUN_SI,
                p_prec["spin1x"],
                p_prec["spin1y"],
                p_prec["spin1z"],
                p_prec["spin2x"],
                p_prec["spin2y"],
                p_prec["spin2z"],
                p_prec["distance"] * 1e6 * lal.PC_SI,
                p_prec["inclination"],
                p_prec["coa_phase"],
                p_prec["f_ref"],
                lp,
            )
            jm = get_fd_waveform_mode_sequence(
                approximant="IMRPhenomXPHM",
                sample_points=freqs,
                phenomx_prec_version=pv,
                **p_prec,
            )
            hp_r, hc_r = reconstruct_pols(jm, phi0=0.0)
            self.assertLess(
                np.linalg.norm(hp_r - hp_lal.data.data)
                / np.linalg.norm(hp_lal.data.data),
                1e-12,
            )
            self.assertLess(
                np.linalg.norm(hc_r - hc_lal.data.data)
                / np.linalg.norm(hc_lal.data.data),
                1e-12,
            )

    def test_tier3_generic_td_mode_fallback(self):
        p_tp = {
            "mass1": 35.0,
            "mass2": 22.0,
            "spin1x": 0.3,
            "spin1y": -0.2,
            "spin1z": 0.25,
            "spin2x": -0.1,
            "spin2y": 0.2,
            "spin2z": -0.15,
            "inclination": 0.85,
            "coa_phase": 1.1,
            "distance": 300.0,
            "f_lower": 20.0,
            "f_ref": 20.0,
            "delta_t": 1.0 / 2048.0,
        }
        hlms = get_td_waveform_modes(approximant="IMRPhenomTPHM", **p_tp)
        h_td = sum_modes(
            {k: u + 1j * v for k, (u, v) in hlms.items()},
            p_tp["inclination"],
            p_tp["coa_phase"],
        )
        flen = (
            pnutils.nearest_larger_binary_number(
                max(len(u) for u, _ in hlms.values()) + 1024
            )
            // 2
            + 1
        )
        hp_fd = td_waveform_to_fd_waveform(h_td.real().copy(), length=flen)
        hc_fd = td_waveform_to_fd_waveform((-h_td.imag()).copy(), length=flen)
        fg = hp_fd.sample_frequencies.data
        m_band = (fg >= 35.0) & (fg <= 320.0)
        freqs_exact = fg[m_band]
        jm = get_fd_waveform_mode_sequence(
            approximant="IMRPhenomTPHM", sample_points=freqs_exact, **p_tp
        )
        hp_r, hc_r = reconstruct_pols(jm, phi0=0.0)
        hp_ref = hp_fd.data[m_band]
        hc_ref = hc_fd.data[m_band]
        self.assertLess(np.linalg.norm(hp_r - hp_ref) / np.linalg.norm(hp_ref), 1e-12)
        self.assertLess(np.linalg.norm(hc_r - hc_ref) / np.linalg.norm(hc_ref), 1e-12)

    def test_custom_plugin_registration_and_tier4_fallback(self):
        def _mock_seq(**p):
            f = p["sample_points"].data
            h0 = (1e-21 / f) * np.exp(1j * 0.05 * f)
            return JModeWaveform(
                freqs=f,
                modes=ALIGNED_22_MODES,
                h_pos=h0[None, :],
                h_neg_conj=h0[None, :].copy(),
                theta_jn=p["inclination"],
                alpha0=0.0,
                phi_aligned=p["coa_phase"],
                zeta_pol=0.0,
                approximant=p["approximant"],
                is_aligned_single_stream=True,
            )

        def _mock_smooth(**p):
            f = p["sample_points"].data
            return SmoothModeData(
                freqs=f,
                coprec_modes=ALIGNED_22_MODES,
                cp_amp=(1e-21 / f)[None, :],
                cp_phase=(0.05 * f)[None, :],
                alpha=None,
                beta=None,
                gamma=None,
                alpha_by_mp=None,
                beta_by_mp=None,
                gamma_by_mp=None,
                theta_jn=p["inclination"],
                alpha0=0.0,
                phi_aligned=p["coa_phase"],
                zeta_pol=0.0,
                modes_j=ALIGNED_22_MODES,
                approximant=p["approximant"],
                mtotal=float(p["mass1"]) + float(p["mass2"]),
            )

        def _mock_pol(**p):
            from pycbc.types import FrequencySeries

            df = float(p["delta_f"])
            n = round(float(p["f_final"]) / df) + 1
            f = np.arange(n, dtype=np.float64) * df
            hp = np.where(f >= p["f_lower"], 1e-21 / np.maximum(f, 1.0), 0.0 + 0j)
            hc = 0.5j * hp
            return FrequencySeries(hp, delta_f=df), FrequencySeries(hc, delta_f=df)

        add_custom_waveform_modes(
            "MockPluginSeq", _mock_seq, "frequency", force=True, sequence=True
        )
        add_custom_waveform_modes(
            "MockPluginSeq", _mock_smooth, "frequency", force=True, smooth=True
        )
        add_custom_waveform("MockPolOnly", _mock_pol, "frequency", force=True)

        freqs = np.geomspace(25.0, 250.0, 40)
        p_kw = {
            "mass1": 10.0,
            "mass2": 10.0,
            "inclination": 0.4,
            "coa_phase": 0.9,
            "distance": 100.0,
        }
        jm = get_fd_waveform_mode_sequence(
            approximant="MockPluginSeq", sample_points=freqs, **p_kw
        )
        sm = get_fd_waveform_mode_sequence(
            approximant="MockPluginSeq", smooth=True, sample_points=freqs, **p_kw
        )
        jm_tw = twist_smooth_modes_to_j(sm)
        self.assertLess(
            np.linalg.norm(jm_tw.h_pos - jm.h_pos) / np.linalg.norm(jm.h_pos), 1e-14
        )
        carriers, c_modes = get_smooth_mode_carriers(
            freqs, dict(p_kw, approximant="MockPluginSeq")
        )
        self.assertEqual(carriers.shape, (1, len(freqs)))
        self.assertEqual(c_modes, ALIGNED_22_MODES)

        jm4 = get_fd_waveform_mode_sequence(
            approximant="MockPolOnly", sample_points=freqs, **p_kw
        )
        hp4, hc4 = reconstruct_pols(jm4, phi0=0.0)
        self.assertLess(
            np.linalg.norm(hp4 - 1e-21 / freqs) / np.linalg.norm(1e-21 / freqs), 1e-8
        )
        self.assertLess(
            np.linalg.norm(hc4 - 0.5j * (1e-21 / freqs)) / np.linalg.norm(hc4), 1e-8
        )

    def test_smooth_roundtrip_mass_rescaling_and_frame_map(self):
        p_ref = {
            "mass1": 30.0,
            "mass2": 20.0,
            "spin1x": 0.35,
            "spin1y": -0.15,
            "spin1z": 0.3,
            "spin2x": -0.2,
            "spin2y": 0.25,
            "spin2z": -0.1,
            "inclination": 0.85,
            "coa_phase": 1.1,
            "distance": 300.0,
            "f_ref": 20.0,
        }
        f_dense = np.geomspace(15.0, 900.0, 1200)
        sm = get_fd_waveform_mode_sequence(
            approximant="IMRPhenomXPHM",
            smooth=True,
            sample_points=f_dense,
            phenomx_prec_version=223,
            **p_ref,
        )
        jm_tw = twist_smooth_modes_to_j(sm)
        jm_dir = get_fd_waveform_mode_sequence(
            approximant="IMRPhenomXPHM",
            sample_points=f_dense,
            phenomx_prec_version=223,
            **p_ref,
        )
        self.assertLess(
            np.linalg.norm(jm_tw.h_pos - jm_dir.h_pos) / np.linalg.norm(jm_dir.h_pos),
            1e-12,
        )

        # GR M-scaling test with fixed M * f_ref
        scale = 1.35
        f_out = np.geomspace(22.0, 400.0, 120)
        sm_scaled = rescale_smooth_modes_to_mass(
            sm, (p_ref["mass1"] + p_ref["mass2"]) * scale, f_out
        )
        jm_scaled = twist_smooth_modes_to_j(sm_scaled)
        p_target = dict(
            p_ref,
            mass1=p_ref["mass1"] * scale,
            mass2=p_ref["mass2"] * scale,
            f_ref=p_ref["f_ref"] / scale,
        )
        jm_exact = get_fd_waveform_mode_sequence(
            approximant="IMRPhenomXPHM",
            sample_points=f_out,
            phenomx_prec_version=223,
            **p_target,
        )
        self.assertLess(
            np.linalg.norm(jm_scaled.h_pos - jm_exact.h_pos)
            / np.linalg.norm(jm_exact.h_pos),
            1e-5,
        )

        # source_to_j_frame <-> j_to_source_frame roundtrip
        _, _, _, _th0, a0_0, _, _ = source_to_j_frame(
            dict(p_ref, inclination=0.0, coa_phase=0.0), approximant="IMRPhenomXPHM"
        )
        _, _, _, th_j, a0_j, _ph_al, z_j = source_to_j_frame(
            p_ref, approximant="IMRPhenomXPHM"
        )
        pol_true = 0.82
        psi_j = (pol_true - z_j) % math.pi
        phi0_rel = -(a0_j - a0_0)
        inc_r, phr_r, pol_r = j_to_source_frame(
            p_ref, th_j, phi0_rel, psi_j, alpha0_ref=a0_0, approximant="IMRPhenomXPHM"
        )
        self.assertAlmostEqual(inc_r, p_ref["inclination"], places=11)
        self.assertAlmostEqual(phr_r, p_ref["coa_phase"], places=11)
        self.assertAlmostEqual(pol_r, pol_true, places=11)

        # PhenomPv2 / PhenomPv2_NRTidalv2 J-frame roundtrip & waveform parity
        p_pv2 = {
            "mass1": 1.65,
            "mass2": 1.15,
            "spin1x": 0.04,
            "spin1y": -0.03,
            "spin1z": 0.02,
            "spin2x": -0.02,
            "spin2y": 0.04,
            "spin2z": -0.01,
            "lambda1": 350.0,
            "lambda2": 650.0,
            "distance": 120.0,
            "f_ref": 20.0,
        }
        f_pv2 = np.geomspace(22.0, 480.0, 100)
        for app_p, ex_k in (
            ("IMRPhenomPv2", ("lambda1", "lambda2")),
            ("IMRPhenomPv2_NRTidalv2", ()),
        ):
            base_p = {k: v for k, v in p_pv2.items() if k not in ex_k}
            p0 = dict(base_p, inclination=0.0, coa_phase=0.0)
            jm0 = get_fd_waveform_mode_sequence(
                approximant=app_p, sample_points=f_pv2, **p0
            )
            _, _, _, _, a0_p0, _, _ = source_to_j_frame(p0, approximant=app_p)
            for inc_v, phr_v, pol_v in (
                (0.65, 1.2, 0.8),
                (1.47, 4.1, 2.3),
                (2.4, 0.3, 1.9),
            ):
                p_cur = dict(base_p, inclination=inc_v, coa_phase=phr_v)
                _, _, _, th_p, a0_p, _, z_p = source_to_j_frame(
                    p_cur, approximant=app_p
                )
                psi_p = (pol_v - z_p) % math.pi
                ir, pr_a, plr = j_to_source_frame(
                    p0,
                    th_p,
                    -(a0_p - a0_p0),
                    psi_p,
                    alpha0_ref=a0_p0,
                    approximant=app_p,
                )
                self.assertAlmostEqual(ir, inc_v, places=10)
                self.assertAlmostEqual(pr_a, phr_v, places=10)
                self.assertAlmostEqual(plr, pol_v, places=10)
            for th_j, ph0_rel, psi_j in ((0.65, 1.2, 0.8), (2.4, 0.3, 1.9)):
                hp_z, hc_z = reconstruct_pols(jm0, incl=th_j, phi0=ph0_rel)
                obs_j = np.exp(-2j * (psi_j + jm0.zeta_pol)) * (hp_z - 1j * hc_z)
                inc_s, phr_s, pol_s = j_to_source_frame(
                    p0, th_j, ph0_rel, psi_j, alpha0_ref=jm0.alpha0, approximant=app_p
                )
                hp_s, hc_s = get_fd_waveform_sequence(
                    approximant=app_p,
                    sample_points=f_pv2,
                    **base_p,
                    inclination=inc_s,
                    coa_phase=phr_s,
                )
                obs_s = np.exp(-2j * pol_s) * (hp_s.data - 1j * hc_s.data)
                err = np.linalg.norm(obs_j - obs_s) / np.linalg.norm(obs_s)
                self.assertLess(err, 1e-10)


if __name__ == "__main__":
    unittest.main()
