"""Unit tests for PR 4: hierarchical_bank_scan, EIM-ROQ, and GamesNextSampler."""

import math  # noqa: E401
import tempfile
import time
import unittest

import numpy as np
from scipy.special import logsumexp
from utils import parse_args_cpu_only, simple_exit

from pycbc.detector import Detector
from pycbc.distributions import JointDistribution, Uniform
from pycbc.distributions import constraints as dc
from pycbc.filter import hierarchical_bank_scan
from pycbc.inference import models, sampler
from pycbc.inference.io.dynesty import DynestyFile
from pycbc.inference.io.overlap_dag import OverlapDAG, build_overlap_dag, cut_dag
from pycbc.inference.models.base import BaseModel, SamplingTransforms
from pycbc.inference.sampler import games_next as gn
from pycbc.noise.gaussian import frequency_noise_from_psd
from pycbc.psd.analytical import aLIGOZeroDetHighPower
from pycbc.transforms import Mass1Mass2ToMchirpDelta as MM
from pycbc.types import FrequencySeries
from pycbc.waveform import get_fd_waveform, get_fd_waveform_sequence
from pycbc.workflow import WorkflowConfigParser

parse_args_cpu_only("GamesNextSampler")


class TwoModeBananaModel(BaseModel):
    name, exact_logz = "two_mode_banana_test", -math.log(100.0)

    def _loglikelihood(self):
        x, y = float(self.current_params["x"]), float(self.current_params["y"])
        a = ((x + 1.8) / 0.35) ** 2 + ((y - 0.3 * (x + 1.8) ** 2) / 0.28) ** 2
        b = ((x - 1.8) / 0.35) ** 2 + ((y + 0.3 * (x - 1.8) ** 2) / 0.28) ** 2
        return float(logsumexp([-0.5 * a, -0.5 * b]) - math.log(0.392 * math.pi))

    def eval_tier0_loglr(self, p):
        x, y = float(p["x"]), float(p["y"])
        qs = [-0.5 * (((x + s) / 0.45) ** 2 + (y / 0.45) ** 2) for s in (1.8, -1.8)]
        return float(logsumexp(qs))


def _bbh_cfg(with_st=True):
    psd0 = aLIGOZeroDetHighPower(2049, 0.25, 30.0)
    inj = {"approximant": "IMRPhenomXPHM", "mass1": 36, "mass2": 29, "spin1z": 0.15}
    inj.update(spin2z=-0.1, inclination=0.5, coa_phase=0.8, polarization=0.7)
    inj.update(ra=1.2, dec=0.35, tc=0.02, distance=420, f_lower=30, f_ref=30)
    hp, hc = (x.resize(2049) or x.numpy() for x in get_fd_waveform(delta_f=0.25, **inj))
    data, psds, freqs = {}, {}, np.arange(2049, dtype=float) * 0.25
    for i, ifo in enumerate(("H1", "L1")):
        fp, fc, dt = Detector(ifo).antenna_pattern_and_delay(1.2, 0.35, 0.7, 0.02)
        sig = (fp * hp + fc * hc) * np.exp(-2j * np.pi * freqs * (2.02 + dt))
        n = frequency_noise_from_psd(psd0, seed=7 + i).numpy()
        data[ifo], psds[ifo] = FrequencySeries(sig + n, 0.25, -2.0), psd0.copy()
    (cp := WorkflowConfigParser()).remove_section("environment")
    rk = "mass1 mass2 tc ra dec polarization inclination coa_phase distance".split()
    ap = "H1:aLIGOZeroDetHighPower L1:aLIGOZeroDetHighPower"
    u, ua = "name=uniform", "name=uniform_angle"
    rf, vp = "; ".join(f"{k}_ref={inj[k]}" for k in rk), "; ".join(f"{k}=" for k in rk)
    cfg = (
        "[data]; instruments=H1 L1; trigger-time=0; analysis-start-time=-2; "
        f"analysis-end-time=2; psd-model={ap}; fake-strain={ap}; "
        "sample-rate=H1:1024 L1:1024; channel-name=H1:STRAIN L1:STRAIN; [model]; "
        "name=relative; mode_decomposition=True; marginalize_extrinsic_rqmc=True; "
        "reference_distance=100; extrinsic_rqmc_samples=32; extrinsic_rqmc_seed=5; "
        "marginalize_reconstruct=phase; low-frequency-cutoff=H1:30 L1:30; "
        f"high-frequency-cutoff=H1:480 L1:480; {rf}; [variable_params]; {vp}; "
        "[static_params]; approximant=IMRPhenomXPHM; spin1z=0.15; spin2z=-0.1; "
        f"f_ref=30; [prior-mass1]; {u}; min-mass1=33; max-mass1=39; [prior-mass2]; "
        f"{u}; min-mass2=26; max-mass2=32; [prior-tc]; {u}; min-tc=-0.1; max-tc=0.1; "
        f"[prior-ra]; {ua}; [prior-dec]; name=cos_angle; [prior-polarization]; {ua}; "
        f"[prior-inclination]; name=sin_angle; [prior-coa_phase]; {ua}; "
        f"[prior-distance]; {u}_power_law; dim=3; min-distance=50; max-distance=2000; "
        "[sampler]; name=games_next; n_amis_rounds=1; n_amis_samples=32; "
        "n_prod_samples=64; n_scrambles=4; exact_verify_audit_samples=24"
    )
    if with_st:
        cfg += "; [sampling_params]; mass1,mass2=mchirp,delta"
        cfg += "; [sampling_transforms-mchirp+delta]; name=mass1_mass2_to_mchirp_delta"
    cp.read_string(cfg.replace("; ", "\n"))
    return cp, data, psds, inj


class TestGamesNext(unittest.TestCase):
    def test_analytic_multimodal_rr_and_rqmc_vrf(self):
        np.random.seed(11)
        pr = JointDistribution(["x", "y"], Uniform(x=(-5, 5)), Uniform(y=(-5, 5)))
        m = TwoModeBananaModel(["x", "y"], prior=pr)
        kw = dict(n_amis_rounds=4, n_amis_samples=256, n_prod_samples=1024, n_mix=8)
        (smp := gn.GamesNextSampler(m, seed=11, **kw)).run()
        t, rng = smp._telemetry, np.random.default_rng
        self.assertTrue(t["n_tier0_evals"] > 0 and t["pareto_k"] < 0.5)
        self.assertLess(abs(smp.log_evidence - m.exact_logz), 0.12)
        x0 = rng(11).uniform(-5.0, 5.0, (256, 2))
        lw0 = np.array([smp._eval_tier1(v)[0] for v in x0])
        mus, chs, wts = gn._fit_student_em(x0, lw0, 4, 4.0)
        re, me, rr = [], [], []
        rk = dict(n_amis_rounds=3, n_amis_samples=128, n_prod_samples=512)
        kn = dict(russian_roulette=False, **rk)
        for sd in range(4):
            np.random.seed(100 + sd)
            (sr := gn.GamesNextSampler(m, seed=100 + sd, **kn)).run()
            self.assertLess(abs(sr.log_evidence - m.exact_logz), 0.25)
            re.append(sr.log_evidence - m.exact_logz)
            xm = gn._sample_t_mix(mus, chs, wts, 4.0, rng(200 + sd).random((512, 4)))
            lqm = gn._t_logpdf_parts(xm, mus, chs, wts, 4.0)[2]
            lpi = np.array([sr._eval_tier1(v)[0] + m.logprior for v in xm])
            me.append(float(logsumexp(lpi - lqm) - math.log(512)) - m.exact_logz)
            np.random.seed(300 + sd)
            (srr := gn.GamesNextSampler(m, seed=300 + sd, **rk)).run()
            rr.append(srr.log_evidence)
        self.assertGreater(float(np.var(me)) / max(float(np.var(re)), 1e-12), 2.0)
        mu, se = float(np.mean(rr)), float(np.std(rr, ddof=1) * 0.5)
        self.assertLess(abs(mu - m.exact_logz), max(0.05, 2.5 * se))

    def test_hierarchical_bank_scan_both_backends(self):
        _, data, psds, _ = _bbh_cfg(with_st=False)
        f_sp = np.arange(120, 2049, dtype=float) * 0.25
        specs = np.zeros((3, 2049), complex)
        tl = [{"mass1": 22, "mass2": 18}, {"mass1": 52, "mass2": 40}]
        tl.insert(1, {"mass1": 36, "mass2": 29, "spin1z": 0.15, "spin2z": -0.1})
        wkw = dict(approximant="IMRPhenomXPHM", distance=1, inclination=0, coa_phase=0)
        for i, tp in enumerate(tl):
            args = dict(f_ref=30, sample_points=f_sp, **wkw, **tp)
            specs[i, 120:] = get_fd_waveform_sequence(**args)[0]
        ag = (data, psds, (tl, specs), 30.0, 480.0, (-0.15, 0.15))
        r_mf = hierarchical_bank_scan(*ag, k_seeds=3, k_sky=64, use_matchedfilter=True)
        r_np = hierarchical_bank_scan(*ag, k_seeds=3, k_sky=64, use_matchedfilter=False)
        self.assertEqual((r_mf["backend"], r_np["backend"]), ("matchedfilter", "numpy"))
        self.assertEqual((r_mf["best_template_idx"], r_np["best_template_idx"]), (1, 1))
        self.assertLess(np.max(np.abs(r_mf["z_peaks"] - r_np["z_peaks"])), 1e-2)
        self.assertAlmostEqual(float(np.sum(r_mf["sky_probs"])), 1.0, places=6)
        ok_c = r_mf["cos_theta_peak"] > 0 and r_np["cos_theta_peak"] > 0
        self.assertTrue(len(r_mf["fiducial_anchors"]) >= 2 and ok_c)

    def test_eim_roq_and_mode_b_fallback(self):
        cp, data, psds, inj = _bbh_cfg(with_st=False)
        rb = models.read_from_config(cp, data=data, psds=psds)
        p_t, ab = dict(mass1=35.7, mass2=29.2), (-1, -0.3, 0.3, 1)
        cal = [{"mass1": 36 + a, "mass2": 29 + b} for a in ab for b in (-0.8, 0.0, 0.8)]
        self.assertTrue(np.isfinite(rb.eval_tier0_loglr(p_t)))
        self.assertTrue(rb.build_eim_roq(cal, max_rank=48, tol=1e-6))
        self.assertIsNone(rb.prepare_intrinsic(p_t, False, True).r0)
        self.assertIsNotNone(rb.prepare_intrinsic(dict(p_t, mass1=45), False, True).r0)
        u = rb.reference_distance / inj["distance"]
        ex = (p_t, inj["ra"], inj["dec"], inj["polarization"], inj["tc"])
        rs, res = rb.extrinsic_marg._rng.bit_generator.state, []
        for rb._eim_active in (True, False):
            s, h = rb.sh_hh_at_phase(*rb.evaluate_harmonics(*ex), inj["coa_phase"])
            rb.extrinsic_marg._rng.bit_generator.state = rs
            res.append((u * s - 0.5 * u * u * h, rb.eval_extrinsic_marg(p_t)[0]))
        self.assertTrue(all(abs(res[0][i] - res[1][i]) < 1e-3 for i in (0, 1)))
        orig_b = rb.build_eim_roq
        rb.build_eim_roq = lambda c, **kw: (orig_b(c, **kw), rb._b_roq.__imul__(25))[0]
        skw = dict(n_amis_rounds=1, n_amis_samples=32, n_prod_samples=64, n_scrambles=4)
        (smp := gn.GamesNextSampler(rb, use_matchedfilter_scan=0, seed=7, **skw)).run()
        self.assertTrue(smp._telemetry["fallback_to_mode_a"] and not rb._eim_active)

    def test_overlap_dag_dual_mode_and_cut(self):
        rng, pc, pf = (
            np.random.default_rng(3),
            np.full((8, 3), 4, "f4"),
            np.full((16, 3), 4, "f4"),
        )
        pc[0] = pf[0] = [0.0, 0.0, 0.0]
        pf[1], ti = [5.0, 0.0, 0.0], np.tril_indices(3)
        tr = np.broadcast_to(np.eye(3)[None], (16, 3, 3))[:, ti[0], ti[1]]
        l0 = dict(f_low_eval=20.0, match_threshold=0.7, descent_radius=0.7, params=pc)
        l1 = dict(f_low_eval=20.0, match_threshold=0.9, descent_radius=0.9, params=pf)
        l1["parents"] = np.repeat(np.arange(8, dtype="u4"), 2)
        l1["parent_offset"] = np.arange(17, dtype="u8")
        nm = ["alpha", "beta", "gamma"]
        kw = dict(param_names=nm, approximant="None", f_lower=20.0, f_high=500.0)
        kw.update(levels=[l0, l1], leaf_mu=pf.astype(float), leaf_L_tril=np.float32(tr))
        kw.update(leaf_prior_mass=np.full(16, 1 / 16))
        kw["leaf_neighbors"] = np.array([1], "u4")
        kw["leaf_neighbor_offset"] = np.array([0] + [1] * 16, "u8")
        pts = (np.repeat(pf, 20, 0) + 0.05 * rng.normal(size=(320, 3))).astype("f4")
        with tempfile.TemporaryDirectory() as td:
            d0 = OverlapDAG.load(OverlapDAG(**kw).save(f"{td}/pf.hdf"))
            self.assertEqual((d0.has_leaf_points, d0.param_names), (False, nm))
            self.assertTrue(np.allclose(d0.unpack_leaf_chol([0, 3])[0], np.eye(3)))
            kw.update(leaf_points=pts, leaf_point_offset=np.arange(0, 340, 20, "u8"))
            d1 = OverlapDAG.load(OverlapDAG(**kw).save(f"{td}/c.hdf"))
            t0 = time.perf_counter()
            got = d1.read_leaf_points([0, 5])
            self.assertTrue(d1.has_leaf_points and time.perf_counter() - t0 < 0.05)
            self.assertTrue(np.allclose(got, np.vstack([pts[:20], pts[100:120]])))

            def _ev(pd, _f):
                return -2 * np.sum(np.c_[[pd[k] for k in d1.param_names]].T ** 2, 1)

            cut = cut_dag(d1, _ev, loglr_region=5.0, dag_cull=True, neighbor_hops=1)
            self.assertTrue({0, 1} <= set(cut.halo_idx) and cut.n_eval_cut <= 24)

    def test_config_sampling_transforms_and_hdf5_roundtrip(self):
        cp, data, psds, _ = _bbh_cfg(with_st=True)
        m = models.read_from_config(cp, data=data, psds=psds)
        lv, dk = [(30, 0.7, 12), (30, 0.85, 24)], {"n_stream": 120, "seed": 5}
        dk["sampling_transforms"] = m.sampling_transforms
        dk.update(static_params=m.static_params, store_leaf_points=True)
        args = (m.prior_distribution, ["mchirp", "delta"], "IMRPhenomXPHM", 30, 480)
        dag = build_overlap_dag(*args, psds["H1"], lv, **dk)
        with tempfile.TemporaryDirectory() as td:
            for k, v in (
                ("dag_file", dag.save(f"{td}/b.hdf")),
                ("extrinsic_mode", "3d"),
                ("k_ext", "4"),
            ):
                cp.set("sampler", k, v)
            s = sampler.load_from_config(cp, m, output_file=f"{td}/gn.hdf")
            s.run()
            s.finalize()
            with DynestyFile(s.checkpoint_file, "r") as fp:
                a = fp.attrs
                ks = "ess pareto_k n_likelihood_evals wall_sampling_s dag_cut_s "
                ks += "dag_io_ms vess_ext_med mode_a_fallback mode_b_max_dl"
                ok = np.isfinite(a["log_evidence"]) and all(k in a for k in ks.split())
                self.assertTrue(ok)
                self.assertTrue(float(a["wall_sampling_s"]) >= float(a["wall_time_s"]))
                cols = "mass1 mass2 mchirp delta tc ra dec polarization "
                cols += "inclination coa_phase distance"
                p = fp.read_raw_samples(cols.split(), seed=1)
                self.assertTrue(len(p["mass1"]) and np.all(np.isfinite(p["tc"])))

    def test_zero_logl_mirror_mchirp_delta_parity(self):
        class ZM(BaseModel):
            name, _loglikelihood = "flat_zero_test", lambda _self: 0.0

        p2, u = ["mass1", "mass2"], (Uniform(mass1=(5, 40)), Uniform(mass2=(5, 40)))
        pr = JointDistribution(p2, *u, constraints=[dc.Constraint("mass1>=mass2")])
        st = SamplingTransforms(p2, ["mchirp", "delta"], p2, [MM(mirror=True)])
        sk = dict(n_amis_rounds=2, n_amis_samples=256, n_prod_samples=1024)
        m = ZM(p2, prior=pr, sampling_transforms=st)
        (smp := gn.GamesNextSampler(m, seed=19, **sk)).run()
        self.assertLess(abs(smp.log_evidence), 0.05)
        self.assertLess(smp._telemetry["pareto_k"], 0.5)


if __name__ == "__main__":
    s = unittest.defaultTestLoader.loadTestsFromTestCase(TestGamesNext)
    simple_exit(unittest.TextTestRunner(verbosity=2).run(s))
