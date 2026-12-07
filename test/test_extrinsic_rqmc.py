# Copyright (C) 2026  Alex Nitz
"""Unit tests for Joint 3D Coherent RQMC Extrinsic Marginalization."""

import math
import tempfile
import time
import unittest

import numpy as np
from test_relbin_modes import _make_network_data

from pycbc.distributions import (
    CosAngle,
    JointDistribution,
    SinAngle,
    Uniform,
    UniformAngle,
    UniformPowerLaw,
)
from pycbc.inference.io import PosteriorFile
from pycbc.inference.models import Relative
from pycbc.types import FrequencySeries
from pycbc.waveform.waveform_modes import source_to_j_frame
from pycbc.workflow import WorkflowConfigParser


def _full_prior(tc_b=(-0.05, 0.15), d_b=(20.0, 2000.0), incl=True, phase=True):
    dists = [
        Uniform(mass1=(1.0, 60.0), mass2=(1.0, 60.0)),
        Uniform(tc=tc_b),
        UniformAngle(ra=(0.0, 2.0 * math.pi)),
        UniformAngle(polarization=(0.0, math.pi)),
        CosAngle(dec=(-0.5 * math.pi, 0.5 * math.pi)),
        UniformPowerLaw(dim=3, distance=d_b),
    ]
    if incl:
        dists.append(SinAngle(inclination=(0.0, math.pi)))
    if phase:
        dists.append(UniformAngle(coa_phase=(0.0, 2.0 * math.pi)))
    vargs = [p for d in dists for p in d.params]
    return JointDistribution(vargs, *dists)


def _make_rqmc_model(
    app,
    inj,
    fid,
    f_lo,
    f_hi,
    dur,
    snr,
    dets=("H1", "L1", "V1"),
    ra=1.95,
    dec=-0.45,
    pol=0.82,
    tc=0.05,
    n_rqmc=64,
    mp=False,
    zero=False,
    d_b=(20.0, 3000.0),
):
    data_fs, psd_fs, ev_p, _, _, _ = _make_network_data(
        app, inj, f_lo, f_hi, dur, snr, dets=dets, ra=ra, dec=dec, pol=pol, tc=tc
    )
    if zero:
        data_fs = {
            k: FrequencySeries(np.zeros_like(v.data), delta_f=v.delta_f, epoch=v.epoch)
            for k, v in data_fs.items()
        }
    tc_b = (tc - 0.10, tc + 0.10)
    prior = _full_prior(tc_b=tc_b, d_b=d_b)
    rb = Relative(
        list(prior.variable_args),
        data_fs,
        low_frequency_cutoff=dict.fromkeys(dets, f_lo),
        high_frequency_cutoff=dict.fromkeys(dets, f_hi),
        psds=psd_fs,
        static_params={"approximant": app},
        fiducial_params=fid,
        prior=prior,
        epsilon=0.05,
        max_bin_df=6.0,
        reference_distance=100.0,
        marginalize_phase=mp,
        marginalize_extrinsic_rqmc=True,
        extrinsic_rqmc_samples=n_rqmc,
        extrinsic_rqmc_seed=202601,
        marginalize_reconstruct="phase",
    )
    return rb, ev_p


class TestExtrinsicRQMC(unittest.TestCase):
    """Accuracy, vESS, unbiasedness, reconstruction, and INI/HDF5 tests."""

    def _ref_and_scrambles(self, rb, ev_p, n_scr=32, m_ref=1024, k_ref=4, z_int=None):
        em = rb.extrinsic_marg
        m_orig = em.n_rqmc
        # Unbiased dense reference via independent RQMC batches
        from pycbc.inference.models.extrinsic_rqmc import JointExtrinsicMarginalizer

        ref_em = JointExtrinsicMarginalizer(
            rb,
            tc_bounds=(em.tc_min, em.tc_max),
            d_bounds=(em.dmin, em.dmax),
            dist_prior=rb.marginalized_extrinsic_priors.get("distance"),
            ra_bounds=(em.ra_min, em.ra_max),
            dec_bounds=(em.dec_min, em.dec_max),
            incl_bounds=(0.0, math.pi),
            pol_bounds=(0.0, math.pi),
            marginalize_phase=em.marginalize_phase,
            n_rqmc=m_ref,
            seed=9991,
        )
        ref_em._cond_active = em._cond_active
        ref_em._cond_mu_int = em._cond_mu_int
        ref_em._cond_mu_ext = em._cond_mu_ext
        ref_em._cond_b = em._cond_b
        ref_em._cond_sig_c = em._cond_sig_c
        refs = [ref_em.marginalize(ev_p, z_int=z_int)[0] for _ in range(k_ref)]
        l_ref = float(np.mean(refs))

        vals, vess_l = [], []
        t0 = time.perf_counter()
        for _ in range(n_scr):
            lv, info = em.marginalize(ev_p, z_int=z_int)
            vals.append(lv)
            vess_l.append(info["vess"])
        ms = (time.perf_counter() - t0) * 1000.0 / n_scr
        vals = np.asarray(vals, float)
        bias = float(np.mean(vals) - l_ref)
        se = float(np.std(vals, ddof=1) / math.sqrt(n_scr))
        sd = float(np.std(vals, ddof=1))
        em.n_rqmc = m_orig
        return l_ref, bias, se, sd, float(np.mean(vess_l)), float(np.min(vess_l)), ms

    def test_d3_d2_d1_bias_and_vess_taylorf2(self):
        rng = np.random.default_rng(19)
        inj = {
            "mass1": 1.4,
            "mass2": 1.35,
            "spin1z": 0.02,
            "spin2z": -0.01,
            "inclination": 0.45,
            "coa_phase": 0.7,
        }
        fid = dict(inj, mass1=1.4005, mass2=1.3495)
        cth_t = math.cos(inj["inclination"])
        for label, dets, mp, cond in (
            ("D3_TF2_mp1", ("H1", "L1", "V1"), True, True),
            ("D3_TF2_mp0", ("H1", "L1", "V1"), False, True),
            ("D2_TF2_mp1", ("H1", "L1"), True, True),
            ("D1_TF2_mp1", ("H1",), True, False),
        ):
            rb, ev_p = _make_rqmc_model(
                "TaylorF2",
                inj,
                fid,
                20.0,
                2048.0,
                128.0,
                25.0,
                dets=dets,
                n_rqmc=128,
                mp=mp,
            )
            z_ev = None
            if cond:
                z_i = rng.normal(0.0, 0.1, size=(64, 2))
                z_e = np.clip(
                    cth_t + 0.15 * z_i[:, :1] + rng.normal(0.0, 0.09, (64, 1)),
                    -0.995,
                    0.995,
                )
                rb.extrinsic_marg.update_conditional_proposal(z_i, z_e, np.zeros(64))
                z_ev = np.zeros(2)
            _, bias, se, sd, vm, vmin, ms = self._ref_and_scrambles(
                rb, ev_p, n_scr=32, m_ref=512, k_ref=4, z_int=z_ev
            )
            print(
                f"[{label}] eval={ms:.2f}ms bias={bias:+.4f}(se={se:.4f}) "
                f"sd={sd:.4f} vESS={vm:.1f}(min={vmin:.1f})"
            )
            self.assertLess(abs(bias), max(0.01, 3.5 * se), f"{label} bias={bias:.4f}")
            if label != "D2_TF2_mp1":
                self.assertLess(sd, 0.06, f"{label} sd={sd:.4f}")
                self.assertGreaterEqual(vm, 50.0, f"{label} vESS={vm:.1f}")
            else:
                self.assertGreaterEqual(vm, 20.0, f"{label} vESS={vm:.1f}")

    def test_xphm_face_and_edge_conditional_vess(self):
        rng = np.random.default_rng(77)
        cases = (
            ("XPHM_face25", 25.0, 0.28, 0.045, 45.0),
            ("XPHM_face100", 100.0, 0.25, 0.012, 45.0),
            ("XPHM_edge100", 100.0, 1.50, 0.003, 35.0),
        )
        for label, snr, incl, sc_in, v_req in cases:
            inj = {
                "mass1": 35.0,
                "mass2": 22.0,
                "spin1x": 0.35,
                "spin1y": -0.2,
                "spin1z": 0.3,
                "spin2x": -0.15,
                "spin2y": 0.25,
                "spin2z": -0.1,
                "inclination": incl,
                "coa_phase": 0.9,
                "f_ref": 20.0,
            }
            fid = dict(inj, mass1=35.4, mass2=21.7)
            rb, ev_p = _make_rqmc_model(
                "IMRPhenomXPHM",
                inj,
                fid,
                20.0,
                1024.0,
                8.0,
                snr,
                dets=("H1", "L1", "V1"),
                n_rqmc=128,
            )
            th_true = source_to_j_frame(
                dict(ev_p, f_ref=20.0), approximant="IMRPhenomXPHM"
            )[3]
            cth_t = math.cos(th_true)
            z_i = rng.normal(0.0, 0.1, size=(64, 2))
            z_e = np.clip(
                cth_t + 0.15 * z_i[:, :1] + rng.normal(0.0, sc_in, (64, 1)),
                -0.995,
                0.995,
            )
            rb.extrinsic_marg.update_conditional_proposal(z_i, z_e, np.zeros(64))
            z_eval = np.zeros(2)
            _, cache = rb.extrinsic_marg.marginalize(
                ev_p, z_int=z_eval, return_cache=True
            )
            ratio = float(np.mean(np.exp(cache.log_pi3 - cache.log_q3)))
            lref, bias, se, sd, vm, vmin, ms = self._ref_and_scrambles(
                rb, ev_p, n_scr=16, m_ref=512, k_ref=4, z_int=z_eval
            )
            print(
                f"[{label}] eval={ms:.2f}ms E[pi3/q3]={ratio:.3f} "
                f"bias={bias:+.4f}(se={se:.4f}) sd={sd:.4f} "
                f"vESS={vm:.1f}(min={vmin:.1f}) lref={lref:.2f}"
            )
            self.assertLess(abs(bias), max(0.025, 3.5 * se), f"{label} bias={bias:.4f}")
            self.assertGreaterEqual(vm, v_req, f"{label} vESS={vm:.1f}")
            if "face" in label:
                self.assertLess(sd, 0.055, f"{label} sd={sd:.4f}")

    def test_reconstruct_null_guard_and_ini_hdf5(self):
        inj = {
            "mass1": 35.0,
            "mass2": 22.0,
            "spin1x": 0.3,
            "spin1y": 0.1,
            "spin1z": 0.25,
            "spin2z": -0.1,
            "inclination": 0.65,
            "coa_phase": 1.1,
            "f_ref": 20.0,
        }
        fid = dict(inj, mass1=35.3, mass2=21.8)
        # 1) Guard against marginalize_phase=True on HM/precessing
        with self.assertRaises(ValueError):
            _make_rqmc_model(
                "IMRPhenomXPHM", inj, fid, 20.0, 1024.0, 8.0, 20.0, mp=True
            )

        # 2) Zero-signal null test (at far distance <h|h> << 1 -> logL ~ 0)
        rb_z, ev_z = _make_rqmc_model(
            "TaylorF2",
            {"mass1": 1.4, "mass2": 1.35, "inclination": 0.5, "coa_phase": 0.7},
            {"mass1": 1.4, "mass2": 1.35},
            20.0,
            1024.0,
            32.0,
            20.0,
            n_rqmc=64,
            mp=True,
            zero=True,
            d_b=(1e5, 2e5),
        )
        lz = float(
            np.mean([rb_z.extrinsic_marg.marginalize(ev_z)[0] for _ in range(16)])
        )
        self.assertLess(abs(lz), 0.01, f"far zero-signal logL={lz:.4f}")

        # 3) Inline reconstruction & exact logLR self-consistency
        rb, ev_p = _make_rqmc_model(
            "IMRPhenomXPHM", inj, fid, 20.0, 1024.0, 8.0, 25.0, n_rqmc=64
        )
        rb.update(**ev_p)
        _ = rb.loglr
        rec = rb.reconstruct(seed=12)
        rb_exact = Relative(
            [
                "mass1",
                "mass2",
                "tc",
                "ra",
                "dec",
                "polarization",
                "inclination",
                "coa_phase",
                "distance",
            ],
            rb.data,
            low_frequency_cutoff=dict.fromkeys(rb.ifos, 20.0),
            high_frequency_cutoff=dict.fromkeys(rb.ifos, 1024.0),
            psds=rb.psds,
            static_params={"approximant": "IMRPhenomXPHM", "f_ref": 20.0},
            fiducial_params=dict(
                fid,
                tc=rec["tc"],
                ra=rec["ra"],
                dec=rec["dec"],
                polarization=rec["polarization"],
            ),
            epsilon=0.05,
            max_bin_df=6.0,
            reference_distance=100.0,
            marginalize_phase=False,
        )
        ev_rec = dict(ev_p)
        for k in (
            "tc",
            "ra",
            "dec",
            "polarization",
            "inclination",
            "coa_phase",
            "distance",
        ):
            ev_rec[k] = rec[k]
        rb_exact.update(**ev_rec)
        self.assertLess(abs(rec["loglr"] - float(rb_exact.loglr)), 0.15)
        self.assertFalse(rb.distance_marginalization)
        self.assertIn("distance", rb.reconstruct_stats)
        self.assertIn("distance", rb.current_stats)
        self.assertTrue(20.0 <= float(rb.current_stats["distance"]) <= 3000.0)
        self.assertAlmostEqual(
            float(rb.current_stats["vess"]), rb._last_rqmc_cache.vess, places=6
        )

        # 4) INI extra_args_from_config + write_metadata + HDF5 roundtrip
        ini = """[model]
name = relative
mode_decomposition = auto
marginalize_extrinsic_rqmc = True
extrinsic_rqmc_samples = 64
epsilon = 0.05
max_bin_df = 6.0
mass1_ref = 35.3
mass2_ref = 21.8
"""
        cp = WorkflowConfigParser()
        cp.read_string(ini)
        ex = Relative.extra_args_from_config(cp, "model", skip_args=["name"])
        rb_ini = Relative(
            list(_full_prior(tc_b=(0.0, 0.1)).variable_args),
            rb.data,
            low_frequency_cutoff=dict.fromkeys(rb.ifos, 20.0),
            high_frequency_cutoff=dict.fromkeys(rb.ifos, 1024.0),
            psds=rb.psds,
            static_params={"approximant": "IMRPhenomXPHM", "f_ref": 20.0},
            prior=_full_prior(tc_b=(0.0, 0.1)),
            **ex,
        )
        self.assertTrue(rb_ini.marginalize_extrinsic_rqmc)
        self.assertEqual(rb_ini.extrinsic_marg.n_rqmc, 64)
        with tempfile.TemporaryDirectory() as td:
            fp_path = f"{td}/test_meta.hdf"
            with PosteriorFile(fp_path, "w") as fp:
                rb_ini.write_metadata(fp)
            with PosteriorFile(fp_path, "r") as fp:
                self.assertEqual(float(fp.attrs["mass1_ref"]), 35.3)

        # 5) Extreme >2000-nat single-bin psi spike / underflow guard
        from pycbc.inference.models.relbin_cpu import sample_psi_marg_phi_dist_c

        z9 = np.zeros((1, 9), np.complex128)
        for amp in (100.0, 0.0):
            cp, cn = np.zeros((1, 5), np.complex128), np.zeros((1, 5), np.complex128)
            q0 = z9.copy()
            cp[0, 2], q0[0, 4] = amp, 1.0
            out, pa, lqa = sample_psi_marg_phi_dist_c(
                cp,
                cn,
                q0,
                z9,
                z9,
                np.array([0.5]),
                np.array([0.0]),
                100.0,
                10.0,
                1000.0,
                10.0,
                1,
                1,
                0.0,
                2.0,
                np.zeros(16),
                math.log(10.0),
                1.0,
            )
            self.assertTrue(
                np.all(np.isfinite(out))
                and np.all(np.isfinite(pa))
                and np.all(np.isfinite(lqa))
            )


if __name__ == "__main__":
    unittest.main()
