"""Unit tests for PR 4: OverlapDAG, EIM-ROQ, and GamesNextSampler."""

import json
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
from pycbc.inference import models, sampler
from pycbc.inference.io.dynesty import DynestyFile
from pycbc.inference.io.overlap_dag import (
    OverlapDAG,
    _match_rows,
    build_overlap_dag,
    cut_dag,
    make_non_aliased_tier0_scorer,
    resolve_params,
)
from pycbc.inference.models.base import BaseModel, SamplingTransforms
from pycbc.inference.sampler import games_next as gn
from pycbc.inference.sampler.games6 import FactorizedProposal, LocalCovarianceProposal
from pycbc.noise.gaussian import frequency_noise_from_psd
from pycbc.psd.analytical import aLIGOZeroDetHighPower
from pycbc.transforms import Mass1Mass2ToMchirpDelta as MM
from pycbc.transforms import read_transforms_from_config
from pycbc.types import FrequencySeries
from pycbc.waveform import get_fd_waveform
from pycbc.workflow import WorkflowConfigParser

parse_args_cpu_only("GamesNextSampler")


class TwoModeBananaModel(BaseModel):
    name, exact_logz = "two_mode_banana_test", -math.log(100.0)

    def _loglikelihood(self):
        x, y = float(self.current_params["x"]), float(self.current_params["y"])
        a = ((x + 1.8) / 0.35) ** 2 + ((y - 0.3 * (x + 1.8) ** 2) / 0.28) ** 2
        b = ((x - 1.8) / 0.35) ** 2 + ((y + 0.3 * (x - 1.8) ** 2) / 0.28) ** 2
        return float(logsumexp([-0.5 * a, -0.5 * b]) - math.log(0.392 * math.pi))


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
    def test_analytic_multimodal_and_rqmc_vrf(self):
        np.random.seed(11)
        pr = JointDistribution(
            ["x", "y", "z_u"],
            Uniform(x=(-5, 5)),
            Uniform(y=(-5, 5)),
            Uniform(z_u=(-1, 1)),
        )
        m = TwoModeBananaModel(["x", "y", "z_u"], prior=pr)
        self.assertEqual(
            (gn.GamesNextSampler(m).k_local, gn.GamesNextSampler(m).max_centres),
            (160, 4000),
        )
        kw = dict(n_amis_rounds=4, n_amis_samples=256, n_prod_samples=1024)
        (smp := gn.GamesNextSampler(m, seed=11, **kw)).run()
        self.assertLess(smp._telemetry["pareto_k"], 0.5)
        self.assertLess(abs(smp.log_evidence - m.exact_logz), 0.12)
        self.assertIsNone(make_non_aliased_tier0_scorer(m))
        x0 = np.random.default_rng(11).uniform([-5, -5, -1], [5, 5, 1], (512, 3))
        lw0 = np.array([smp._eval_point(v)[0] for v in x0])
        pi = LocalCovarianceProposal(
            x0[:, :2],
            np.random.default_rng(12),
            k=64,
            scale=1.45,
            weights=np.exp(lw0 - logsumexp(lw0)),
            bounds=(np.full(2, -5.0), np.full(2, 5.0)),
        )
        fp = FactorizedProposal(
            pi,
            [0, 1],
            [2],
            lambda s: np.random.default_rng(13).uniform(-1, 1, (s, 1)),
            3,
            lambda xd: np.full(len(xd), -math.log(2.0)),
        )
        self.assertEqual(fp.sample(4).shape, (4, 3))
        m2 = TwoModeBananaModel(
            ["x", "y"],
            prior=JointDistribution(["x", "y"], Uniform(x=(-5, 5)), Uniform(y=(-5, 5))),
        )
        x2 = np.random.default_rng(11).uniform(-5.0, 5.0, (512, 2))
        lw2 = np.array([gn.GamesNextSampler(m2)._eval_point(v)[0] for v in x2])
        p2 = LocalCovarianceProposal(
            x2,
            np.random.default_rng(14),
            k=48,
            scale=1.45,
            weights=np.exp(lw2 - logsumexp(lw2)),
            bounds=(np.full(2, -5.0), np.full(2, 5.0)),
        )
        re, me = [], []
        for sd in range(6):
            np.random.seed(100 + sd)
            (
                sr := gn.GamesNextSampler(
                    m2,
                    seed=100 + sd,
                    n_amis_rounds=4,
                    n_amis_samples=256,
                    n_prod_samples=512,
                )
            ).run()
            self.assertLess(abs(sr.log_evidence - m2.exact_logz), 0.20)
            re.append(sr.log_evidence - m2.exact_logz)
            xm = p2.sample(512)
            lpi = np.array([sr._eval_point(v)[0] + m2.logprior for v in xm])
            me.append(
                float(logsumexp(lpi - p2.logpdf(xm)) - math.log(512)) - m2.exact_logz
            )
        self.assertGreater(float(np.var(me)) / max(float(np.var(re)), 1e-12), 2.0)

    def test_eim_roq_and_mode_b_fallback(self):
        cp, data, psds, inj = _bbh_cfg(with_st=False)
        rb = models.read_from_config(cp, data=data, psds=psds)
        p_t, ab = dict(mass1=35.7, mass2=29.2), (-1, -0.3, 0.3, 1)
        cal = [{"mass1": 36 + a, "mass2": 29 + b} for a in ab for b in (-0.8, 0.0, 0.8)]
        self.assertTrue(np.isfinite(rb.eval_tier0_loglr(p_t)))
        self.assertTrue(rb.build_eim_roq(cal, max_rank=48, tol=1e-6))
        self.assertIsNone(rb.prepare_intrinsic(p_t, False, True).r0)
        self.assertIsNotNone(rb.prepare_intrinsic(dict(p_t, mass1=45), False, True).r0)
        u, u5, res = rb.reference_distance / inj["distance"], gn._sob(5, 32, 5), []
        ex = (p_t, inj["ra"], inj["dec"], inj["polarization"], inj["tc"])
        for rb._eim_active in (True, False):
            s, h = rb.sh_hh_at_phase(*rb.evaluate_harmonics(*ex), inj["coa_phase"])
            res.append(
                (u * s - 0.5 * u * u * h, rb.eval_extrinsic_marg(p_t, fixed_u=u5)[0])
            )
        self.assertTrue(all(abs(res[0][i] - res[1][i]) < 1e-3 for i in (0, 1)))
        skw = dict(n_amis_rounds=1, n_amis_samples=32, n_prod_samples=64, n_scrambles=4)
        (smp_ok := gn.GamesNextSampler(rb, seed=7, **skw)).run()
        self.assertFalse(smp_ok._telemetry["mode_a_fallback"])
        self.assertLess(smp_ok._telemetry["mode_b_max_dl"], 0.5)
        orig_b = rb.build_eim_roq
        rb.build_eim_roq = lambda c, **kw: (orig_b(c, **kw), rb._b_roq.__imul__(25))[0]
        (smp := gn.GamesNextSampler(rb, seed=7, **skw)).run()
        self.assertTrue(smp._telemetry["mode_a_fallback"] and not rb._eim_active)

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

            cut = cut_dag(
                d1,
                _ev,
                loglr_region=5.0,
                dag_cull=True,
                neighbor_hops=1,
                hm_allowance=0.16,
            )
            self.assertTrue({0, 1} <= set(cut.halo_idx) and cut.n_eval_cut <= 24)
            cut_0 = cut_dag(
                d1,
                lambda pd, _f: np.where(
                    np.abs(pd["alpha"]) < 0.1,
                    150.0,
                    np.where(np.abs(pd["alpha"] - 5.0) < 0.1, 110.0, 0.0),
                ),
                loglr_region=1.0,
                dag_cull=False,
                neighbor_hops=0,
                hm_allowance=0.0,
            )
            cut_hm = cut_dag(
                d1,
                lambda pd, _f: np.where(
                    np.abs(pd["alpha"]) < 0.1,
                    150.0,
                    np.where(np.abs(pd["alpha"] - 5.0) < 0.1, 110.0, 0.0),
                ),
                loglr_region=1.0,
                dag_cull=False,
                neighbor_hops=0,
                hm_allowance=0.20,
            )
            self.assertGreater(len(cut_hm.halo_idx), len(cut_0.halo_idx))
            vr = np.array([[0.0j, 1.0], [1.0 + 0j, 0.0]])
            t0 = np.zeros(2)
            got = _match_rows(vr[1:2], t0[:1], vr, t0, np.ones((2, 1)), 1.0, 2.0)
            self.assertEqual(got, [[1]])

    def test_config_sampling_transforms_and_hdf5_roundtrip(self):
        cp, data, psds, inj = _bbh_cfg(with_st=True)
        m = models.read_from_config(cp, data=data, psds=psds)
        sc = make_non_aliased_tier0_scorer(m)
        self.assertIsNotNone(sc)
        ll_sc, r2_sc, _ = sc(
            {"mass1": np.array([inj["mass1"]]), "mass2": np.array([inj["mass2"]])}, 30.0
        )
        self.assertGreater(float(r2_sc[0]), 40.0)
        self.assertAlmostEqual(
            float(ll_sc[0]),
            0.5 * float(r2_sc[0])
            - 4.0 * math.log(max(math.sqrt(float(r2_sc[0])), 1.0)),
            places=10,
        )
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
            self.assertIn("deferred_params", s._telemetry)
            self.assertIsInstance(json.loads(s._telemetry["deferred_params"]), list)
            sd_tr, _ = s._sampling_prior_stats({})
            self.assertTrue(np.all(sd_tr > 0.0))
            v3 = m.sampling_transforms.apply(dict(inj), inverse=False)
            u4 = np.full((4, 4), 0.5)
            ll3_p = s._eval_point(
                np.array([v3[p] for p in s.sampling_params]),
                use_3d=True,
                u_ext=u4,
                use_eim=False,
            )[0]
            em = m.extrinsic_marg
            ra, dec = np.full(4, 0.5 * (em.ra_min + em.ra_max)), np.full(4, 0.0)
            ex3 = float(
                logsumexp(
                    m.eval_3d_marg(
                        s._wp(),
                        ra,
                        dec,
                        np.zeros(4),
                        np.full(4, 0.5 * em.pol_period),
                        use_eim=False,
                    )
                )
                - math.log(4)
            ) + float(m.lognl)
            self.assertAlmostEqual(ll3_p, ex3, places=6)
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
            cp2, d2, p2, _ = _bbh_cfg(with_st=False)
            for opt in ("mass1", "mass2"):
                cp2.remove_option("variable_params", opt)
                cp2.remove_section(f"prior-{opt}")
            cp2.set("variable_params", "mchirp", "")
            cp2.set("variable_params", "q", "")
            cp2.read_string(
                "[prior-mchirp]\nname = uniform\nmin-mchirp = 20.0\nmax-mchirp = 40.0\n"
                "[prior-q]\nname = uniform\nmin-q = 1.0\nmax-q = 3.0\n"
                "[waveform_transforms-mass1+mass2]\nname = mchirp_q_to_mass1_mass2\n"
            )
            m_mc = models.read_from_config(cp2, data=d2, psds=p2)
            dag_mc = build_overlap_dag(
                m_mc.prior_distribution,
                ["mchirp", "q"],
                "IMRPhenomXPHM",
                30,
                480,
                p2["H1"],
                [(30, 0.7, 12), (30, 0.85, 24)],
                n_stream=120,
                seed=6,
                static_params=m_mc.static_params,
                waveform_transforms=m_mc.waveform_transforms,
            )
            smp_mc = gn.GamesNextSampler(
                m_mc, dag_file=dag_mc.save(f"{td}/mcq.hdf"), n_amis_samples=32, seed=9
            )
            res_mc, cut_mc, _, _ = smp_mc._seed_from_dag()
            self.assertGreater(float(np.max(cut_mc.leaf_ll)), 15.0)
            self.assertGreater(len(np.unique(res_mc[:, 0])), 1)

            for s1 in ("spin1x", "spin1y", "spin1z", "spin1_z", "spin1_t"):
                if cp2.has_option("static_params", s1):
                    cp2.remove_option("static_params", s1)
            cp2.set("variable_params", "spin1_a", "")
            cp2.set("variable_params", "spin1_polar", "")
            cp2.set("variable_params", "spin1_azimuthal", "")
            cp2.read_string(
                "[prior-spin1_a]\nname = uniform\n"
                "min-spin1_a = 0.0\nmax-spin1_a = 0.99\n"
                "[prior-spin1_polar]\nname = sin_angle\n"
                "[prior-spin1_azimuthal]\nname = uniform_angle\n"
                "[waveform_transforms-spin1x+spin1y+spin1z]\n"
                "name = spherical_spin_1_to_cartesian_spin_1\n"
                "[sampling_params]\nspin1_a = spin1_z\nspin1_polar = spin1_t\n"
                "[sampling_transforms-spin1_z+spin1_t]\n"
                "name = spherical_spin_to_aligned_log_mag\n"
            )
            m_sp = models.read_from_config(cp2, data=d2, psds=p2)
            dag_sp = build_overlap_dag(
                m_sp.prior_distribution,
                ["mchirp", "q", "spin1_a", "spin1_polar"],
                "IMRPhenomXPHM",
                30,
                480,
                p2["H1"],
                [(30, 0.7, 12), (30, 0.85, 24)],
                n_stream=120,
                seed=11,
                static_params=m_sp.static_params,
                waveform_transforms=m_sp.waveform_transforms,
            )
            smp_sp = gn.GamesNextSampler(
                m_sp,
                dag_file=dag_sp.save(f"{td}/sp.hdf"),
                n_amis_samples=96,
                n_amis_rounds=3,
                n_prod_samples=192,
                seed=13,
            )
            res_sp, cut_sp, _, lq_sp = smp_sp._seed_from_dag()
            self.assertGreater(float(np.max(cut_sp.leaf_ll)), 15.0)
            self.assertEqual(lq_sp[0], "rel")
            self.assertGreater(int(np.count_nonzero(np.isfinite(lq_sp[1]))), 16)
            self.assertIn("spin1_z", smp_sp.sampling_params)
            self.assertIn("spin1_t", smp_sp.sampling_params)
            self.assertIn("spin1_azimuthal", smp_sp.sampling_params)
            smp_sp.run()
            self.assertTrue(np.isfinite(smp_sp.log_evidence))
            self.assertGreater(smp_sp._telemetry["ess"], 5.0)
            self.assertIn("deferred_params", smp_sp._telemetry)
            self.assertIsInstance(
                json.loads(smp_sp._telemetry["deferred_params"]), list
            )
            iu_sp = {
                k: tuple(map(float, b))
                for tr in getattr(m_sp.sampling_transforms, "sampling_transforms", ())
                for k, b in getattr(tr, "independent_uniform_bounds", {}).items()
            }
            sd_sp, _ = smp_sp._sampling_prior_stats(iu_sp)
            self.assertTrue(np.all(sd_sp > 0.0))

    def test_zero_logl_mirror_and_bounds_parity(self):
        class ZM(BaseModel):
            name, _loglikelihood = "flat_zero_test", lambda _self: 0.0

        p2, u = ["mass1", "mass2"], (Uniform(mass1=(5, 40)), Uniform(mass2=(5, 40)))
        pr = JointDistribution(p2, *u, constraints=[dc.Constraint("mass1>=mass2")])
        st_f = SamplingTransforms(p2, ["mchirp", "delta"], p2, [MM(mirror=False)])
        self.assertIsNone(
            gn.GamesNextSampler(ZM(p2, prior=pr, sampling_transforms=st_f))._box_spec()[
                1
            ]
        )
        st_m = SamplingTransforms(p2, ["mchirp", "delta"], p2, [MM(mirror=True)])
        sk = dict(n_amis_rounds=2, n_amis_samples=256, n_prod_samples=1024)
        m = ZM(p2, prior=pr, sampling_transforms=st_m)
        (smp := gn.GamesNextSampler(m, seed=19, **sk)).run()
        self.assertLess(abs(smp.log_evidence), 0.05)
        self.assertLess(smp._telemetry["pareto_k"], 0.5)

    def test_pool_first_pi_map_reweight_and_defer_decide(self):
        from unittest.mock import patch

        rng = np.random.default_rng(29)
        n_lf = 10
        xs = np.linspace(-4.5, 4.5, n_lf)
        centers = np.column_stack([xs, np.zeros(n_lf)]).astype("f4")
        pts = np.vstack(
            [
                np.column_stack(
                    [
                        rng.uniform(xs[i] - 0.5, xs[i] + 0.5, 300),
                        rng.uniform(-5.0, 5.0, 300),
                    ]
                )
                for i in range(n_lf)
            ]
        ).astype("f4")
        offs = np.arange(0, 300 * (n_lf + 1), 300, dtype="u8")
        l0 = {"f_low_eval": 20.0, "match_threshold": 0.7, "descent_radius": 0.7}
        l0["params"] = centers[:1]
        l1 = {
            "f_low_eval": 20.0,
            "match_threshold": 0.9,
            "descent_radius": 0.9,
            "params": centers,
            "parents": np.zeros(n_lf, "u4"),
            "parent_offset": np.arange(n_lf + 1, dtype="u8"),
        }
        map_ini = (
            "[variable_params]\nx =\ny =\nz_unused =\n"
            "[prior-x]\nname = uniform\nmin-x = -5\nmax-x = 5\n"
            "[prior-y]\nname = uniform\nmin-y = -5\nmax-y = 5\n"
            "[prior-z_unused]\nname = uniform\nmin-z_unused = 0\nmax-z_unused = 1\n"
        )
        dag = OverlapDAG(
            param_names=["x", "y"],
            approximant="None",
            f_lower=20.0,
            f_high=500.0,
            levels=[l0, l1],
            leaf_prior_mass=np.full(n_lf, 1.0 / n_lf),
            leaf_neighbors=np.zeros(1, "u4"),
            leaf_neighbor_offset=np.zeros(n_lf + 1, "u8"),
            leaf_points=pts,
            leaf_point_offset=offs,
            map_prior_ini=map_ini,
        )
        cut_mock = gn.odag.DAGCutResult(
            np.arange(n_lf, dtype="i8"),
            np.zeros(n_lf),
            np.zeros(n_lf),
            dag.leaf_prior_mass,
            centers.astype(float),
            np.broadcast_to(np.eye(2), (n_lf, 2, 2)),
            centers,
            n_lf,
            n_lf,
            n_lf,
            n_lf,
            None,
            None,
            None,
            0.0,
        )
        # Narrower shifted model prior [-4, 4]^2 x [-1, 1] inside [-5, 5]^2 map
        pr = JointDistribution(
            ["x", "y", "z_u"],
            Uniform(x=(-4, 4)),
            Uniform(y=(-4, 4)),
            Uniform(z_u=(-1, 1)),
        )

        class _ShiftedModel(TwoModeBananaModel):
            exact_logz = -math.log(64.0)

        m = _ShiftedModel(["x", "y", "z_u"], prior=pr)
        with tempfile.TemporaryDirectory() as td:
            dfile = dag.save(f"{td}/map_rw.hdf")
            smp = gn.GamesNextSampler(
                m,
                dag_file=dfile,
                n_amis_rounds=4,
                n_amis_samples=256,
                n_prod_samples=1024,
                n_scrambles=4,
                gen_switch_ess=80.0,
                seed=31,
            )
            with patch.object(gn.odag, "cut_dag", return_value=cut_mock):
                pool = smp._setup_dag_pool()
                self.assertIsNotNone(pool.map_prior)
                res, _, _, lp_v = pool.draw_round(pool.init_weights(), 400, rng)
                # Edge points |x| > 4 must be rejected by lp_v before likelihood calls
                self.assertTrue(np.any(~np.isfinite(lp_v[np.abs(res[:, 0]) > 4.0])))
                smp.run()
            self.assertLess(abs(smp.log_evidence - m.exact_logz), 0.12)
            self.assertLess(smp._telemetry["pareto_k"], 0.5)
            self.assertIn("z_u", json.loads(smp._telemetry["deferred_params"]))

        # Test measured-efficiency _defer_decide: trial, keep on gain, revert+freeze
        pr4 = JointDistribution(
            ["x", "y", "w", "z_u"],
            Uniform(x=(-4, 4)),
            Uniform(y=(-4, 4)),
            Uniform(w=(-4, 4)),
            Uniform(z_u=(-1, 1)),
        )
        smp_d = gn.GamesNextSampler(
            TwoModeBananaModel(["x", "y", "w", "z_u"], prior=pr4), seed=33
        )
        smp_d._dag_dep = {"x", "y", "w"}
        smp_d._deferred, smp_d._defer_trial = set(), None
        smp_d._defer_eff_before, smp_d._defer_frozen = None, False
        cands = [[(0, "x")], [(1, "y")], [(2, "w")], [(3, "z_u")]]
        load = np.array([0.8, 0.05, 0.7, 0.01])
        d0 = smp_d._defer_decide(load, cands, [0.10, 0.09], pool_eff=0.30)
        self.assertEqual(set(d0), {1, 3})
        # Trial paid off (0.09 -> 0.15 > 1.1 * 0.09) -> keeps y
        d1 = smp_d._defer_decide(load, cands, [0.10, 0.09, 0.15], pool_eff=0.30)
        self.assertEqual(set(d1), {1, 3})
        # Trial on x fails (0.08 -> 0.08 <= 1.1 * 0.08) -> reverts x and freezes
        smp_d._deferred, smp_d._defer_trial = {3}, None
        smp_d._defer_decide(
            np.array([0.05, 0.8, 0.7, 0.01]), cands, [0.09, 0.08], 0.30
        )
        self.assertIn(0, smp_d._deferred)
        d2 = smp_d._defer_decide(load, cands, [0.09, 0.08, 0.08], 0.30)
        self.assertTrue(smp_d._defer_frozen and 0 not in d2)
        # tau < 1.0 must never start/blocklist a trial, but batch-defers nuisance
        smp_d._deferred, smp_d._defer_trial = set(), None
        smp_d._defer_blocked, smp_d._defer_frozen = set(), False
        cands_t = [[(0, "x")], [(1, "y")], [(2, "spin1_azimuthal")], [(3, "z_u")]]
        d_low = smp_d._defer_decide(
            np.array([0.8, 0.12, 0.11, 0.12]),
            cands_t,
            [0.05, 0.04],
            0.30,
            tau=0.3,
            indep_u={"z_u": (-1.0, 1.0)},
        )
        self.assertEqual(set(d_low), {2, 3})
        self.assertIsNone(smp_d._defer_trial)
        self.assertEqual(smp_d._defer_blocked, set())
        # (a) indep_u param (spin1_t) is batch-deferred even when in _dag_dep
        smp_d._dag_dep = {"x", "y", "spin1_t"}
        smp_d._deferred, smp_d._defer_trial = set(), None
        smp_d._defer_blocked, smp_d._defer_frozen = set(), False
        cands_iu = [[(0, "x")], [(1, "y")], [(2, "spin1_t")], [(3, "z_u")]]
        d_iu = smp_d._defer_decide(
            np.array([0.8, 0.7, 0.12, 0.10]),
            cands_iu,
            [0.05, 0.05],
            0.30,
            tau=0.4,
            indep_u={"spin1_t": (0.0, 1.0), "z_u": (-1.0, 1.0)},
            var_ratio=np.array([0.2, 0.2, 0.9, 0.9]),
            eff_w=80.0,
        )
        self.assertEqual(set(d_iu), {2, 3})
        # (b) Safety hysteresis un-defers once at tau=1.0 when var_ratio < 0.45
        d_hy = smp_d._defer_decide(
            np.array([0.8, 0.7, 0.05, 0.10]),
            cands_iu,
            [0.05, 0.05],
            0.30,
            tau=1.0,
            indep_u={"spin1_t": (0.0, 1.0), "z_u": (-1.0, 1.0)},
            var_ratio=np.array([0.2, 0.2, 0.30, 0.9]),
            eff_w=80.0,
        )
        self.assertNotIn(2, d_hy)
        self.assertIn(frozenset({2}), smp_d._defer_blocked)
        # (c) m_keep trimming + Marchenko-Pastur lam_cut inside _fit_prop
        pts_fp = rng.uniform(-3.5, 3.5, size=(120, 4))
        lw_fp = np.full(120, -30.0)
        lw_fp[:40] = -0.1 * (pts_fp[:40, 0] ** 2 + pts_fp[:40, 1] ** 2)
        st_fp = {"x": pts_fp, "logw": lw_fp, "loglr": lw_fp}
        smp_d._deferred, smp_d._defer_trial = set(), None
        smp_d._defer_blocked, smp_d._defer_frozen = set(), False
        smp_d._dag_dep = {"x", "y"}
        prop_fp = smp_d._fit_prop(
            [st_fp],
            (np.full(4, -4.0), np.full(4, 4.0), ()),
            None,
            np.array([8.0 / math.sqrt(12.0)] * 3 + [2.0 / math.sqrt(12.0)]),
            tau=1.0,
            indep_u={"z_u": (-1.0, 1.0)},
            cand_groups=cands,
            gen_eff=[0.1, 0.1],
            pool_eff=0.3,
        )
        self.assertIsNotNone(prop_fp)

    def test_precessing_hm_2pol_leaf_rescorer(self):
        cp, data, psds, inj = _bbh_cfg(with_st=False)
        m = models.read_from_config(cp, data=data, psds=psds)
        sc = make_non_aliased_tier0_scorer(m)
        self.assertIsNotNone(getattr(sc, "leaf_rescore_fn", None))
        lv_p = np.column_stack(
            [np.linspace(26.0, 46.0, 150), np.linspace(22.0, 34.0, 150)]
        ).astype("f4")
        lv_p[0] = [inj["mass1"], inj["mass2"]]
        l0 = {"f_low_eval": 30.0, "match_threshold": 0.7, "descent_radius": 0.7}
        l0["params"] = lv_p[:1]
        l1 = {
            "f_low_eval": 30.0,
            "match_threshold": 0.9,
            "descent_radius": 0.9,
            "params": lv_p,
            "parents": np.zeros(150, "u4"),
            "parent_offset": np.arange(151, dtype="u8"),
        }
        dag = OverlapDAG(
            param_names=["mass1", "mass2"],
            approximant="IMRPhenomXPHM",
            f_lower=30.0,
            f_high=480.0,
            levels=[l0, l1],
            leaf_prior_mass=np.full(150, 1.0 / 150.0),
            leaf_neighbors=np.zeros(1, "u4"),
            leaf_neighbor_offset=np.zeros(151, "u8"),
        )
        t0 = time.perf_counter()
        cut = cut_dag(dag, sc, loglr_region=12.0, dag_cull=False, hm_allowance=0.36)
        self.assertLess(time.perf_counter() - t0, 5.0)
        cut_1pol = cut_dag(
            dag,
            lambda pd, fl: sc(pd, fl),
            loglr_region=12.0,
            dag_cull=False,
            hm_allowance=0.36,
            leaf_rescore_fn=None,
        )
        self.assertIn(0, cut.halo_idx)
        self.assertLess(len(cut.halo_idx), len(cut_1pol.halo_idx))

    def test_resolve_params_custom_transforms(self):
        cp = WorkflowConfigParser()
        cp.read_string(
            "[waveform_transforms-mass1+mass2]\n"
            "name = custom\n"
            "inputs = mchirp, q\n"
            "mass1 = mass1_from_mchirp_q(mchirp, q)\n"
            "mass2 = mass2_from_mchirp_q(mchirp, q)\n"
            "[waveform_transforms-spin1x+spin1y+spin1z]\n"
            "name = custom\n"
            "inputs = spin1_a, spin1_polar, spin1_azimuthal\n"
            "spin1x = spin1_a * sin(spin1_polar) * cos(spin1_azimuthal)\n"
            "spin1y = spin1_a * sin(spin1_polar) * sin(spin1_azimuthal)\n"
            "spin1z = spin1_a * cos(spin1_polar)\n"
        )
        wtr = read_transforms_from_config(cp, "waveform_transforms")
        pd = {
            "mchirp": np.array([3.5]),
            "q": np.array([4.0]),
            "spin1_a": np.array([0.7]),
            "spin1_polar": np.array([0.5]),
            "spin1_azimuthal": np.array([0.3]),
        }
        res = resolve_params(pd, None, wtr)
        self.assertGreater(float(res["mass1"][0]), float(res["mass2"][0]))
        self.assertNotAlmostEqual(float(res["spin1z"][0]), 0.0, places=3)
        self.assertNotAlmostEqual(float(res["spin1x"][0]), 0.0, places=3)
        res_inv = resolve_params(
            {"mass1": np.array([8.4]), "mass2": np.array([2.1])}, None, wtr
        )
        self.assertIn("mass1", res_inv)
        pr_sph = JointDistribution(
            ["mchirp", "q", "spin1_a", "spin1_polar", "spin1_azimuthal"],
            Uniform(mchirp=(20.0, 35.0)),
            Uniform(q=(1.0, 3.0)),
            Uniform(spin1_a=(0.0, 0.9)),
            Uniform(spin1_polar=(0.1, 3.0)),
            Uniform(spin1_azimuthal=(0.0, 2.0 * math.pi)),
        )
        dag_al = build_overlap_dag(
            pr_sph,
            ["mchirp", "q", "spin1_a", "spin1_polar"],
            "IMRPhenomXAS",
            30.0,
            480.0,
            aLIGOZeroDetHighPower(2049, 0.25, 30.0),
            [(30.0, 0.7, 10), (30.0, 0.85, 20)],
            n_stream=40,
            seed=9,
            waveform_transforms=wtr,
        )
        self.assertGreater(len(dag_al.levels[-1]["params"]), 0)

    def test_candb_gmm4_point_free_roundtrip_and_sampler(self):
        from unittest.mock import patch

        pr = JointDistribution(["x", "y"], Uniform(x=(-5, 5)), Uniform(y=(-5, 5)))
        centers = np.column_stack(
            [np.linspace(-4.2, 4.2, 8), np.zeros(8)]
        ).astype("f4")
        rng = np.random.default_rng(41)
        gmm_w, gmm_mu, gmm_lt = (
            np.zeros((8, 4), "f4"),
            np.zeros((8, 4, 2), "f4"),
            np.zeros((8, 4, 3), "f4"),
        )
        for i in range(8):
            pts_i = np.column_stack(
                [
                    rng.uniform(centers[i, 0] - 0.7, centers[i, 0] + 0.7, 160),
                    rng.uniform(-4.5, 4.5, 160),
                ]
            )
            gmm_w[i], gmm_mu[i], gmm_lt[i] = gn.odag._fit_leaf_gmm(pts_i, 4, rng)
        l0 = {"f_low_eval": 20.0, "match_threshold": 0.7, "descent_radius": 0.7}
        l0["params"] = centers[:1]
        l1 = {
            "f_low_eval": 20.0,
            "match_threshold": 0.9,
            "descent_radius": 0.9,
            "params": centers,
            "parents": np.zeros(8, "u4"),
            "parent_offset": np.arange(9, dtype="u8"),
        }
        dag = OverlapDAG(
            param_names=["x", "y"],
            approximant="None",
            f_lower=20.0,
            f_high=500.0,
            levels=[l0, l1],
            leaf_prior_mass=np.full(8, 1.0 / 8.0),
            leaf_neighbors=np.zeros(1, "u4"),
            leaf_neighbor_offset=np.zeros(9, "u8"),
            leaf_gmm_w=gmm_w,
            leaf_gmm_mu=gmm_mu,
            leaf_gmm_L_tril=gmm_lt,
        )
        m = TwoModeBananaModel(["x", "y"], prior=pr)
        cut_mock = gn.odag.DAGCutResult(
            np.arange(8, dtype="i8"),
            np.zeros(8),
            np.zeros(8),
            dag.leaf_prior_mass,
            centers.astype(float),
            np.broadcast_to(np.eye(2), (8, 2, 2)),
            centers,
            8,
            8,
            8,
            8,
            None,
            None,
            None,
            0.0,
        )
        with tempfile.TemporaryDirectory() as td:
            d1 = OverlapDAG.load(dag.save(f"{td}/gmm4.hdf"))
            self.assertIsNotNone(d1.leaf_gmm_w)
            self.assertFalse(d1.has_leaf_points)
            dag_b = build_overlap_dag(
                JointDistribution(
                    ["mass1", "mass2"], Uniform(mass1=(25, 35)), Uniform(mass2=(15, 25))
                ),
                ["mass1", "mass2"],
                "IMRPhenomXAS",
                30.0,
                480.0,
                aLIGOZeroDetHighPower(2049, 0.25, 30.0),
                [(30.0, 0.7, 12), (30.0, 0.85, 24)],
                n_stream=120,
                seed=7,
                store_leaf_points=False,
                gmm_components=4,
            )
            dag_b_rd = OverlapDAG.load(dag_b.save(f"{td}/gmm4_built.hdf"))
            self.assertIsNotNone(dag_b_rd.leaf_gmm_w)
            self.assertEqual(dag_b_rd.leaf_gmm_w.shape[1], 4)
            self.assertFalse(dag_b_rd.has_leaf_points)
            smp = gn.GamesNextSampler(
                m,
                dag_file=f"{td}/gmm4.hdf",
                n_amis_rounds=4,
                n_amis_samples=256,
                n_prod_samples=1024,
                n_scrambles=4,
                gen_switch_ess=80.0,
                seed=43,
            )
            with patch.object(gn.odag, "cut_dag", return_value=cut_mock):
                pool = smp._setup_dag_pool()
                self.assertTrue(pool.has_gmm)
                _, _, (_, dlq), lpv = pool.draw_round(pool.init_weights(), 16384, rng)
                ok = np.isfinite(lpv)
                log_q = dlq[ok] - math.log(100.0)
                log_int = float(logsumexp(-log_q) - math.log(16384) - math.log(100.0))
                self.assertLess(abs(log_int), 0.05)
                smp.run()
            self.assertLess(abs(smp.log_evidence - m.exact_logz), 0.12)
            self.assertLess(smp._telemetry["pareto_k"], 0.5)


if __name__ == "__main__":
    s = unittest.defaultTestLoader.loadTestsFromTestCase(TestGamesNext)
    simple_exit(unittest.TextTestRunner(verbosity=2).run(s))
