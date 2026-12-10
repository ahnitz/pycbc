# Copyright (C) 2026  Alex Nitz
"""Unit tests for Joint 3D Coherent RQMC Extrinsic Marginalization."""

import math  # noqa: E401
import tempfile
import time
import unittest

import numpy as np
from test_relbin_modes import _make_network_data

import pycbc.distributions as pd
from pycbc.inference.io import PosteriorFile
from pycbc.inference.models import Relative
from pycbc.inference.models.extrinsic_rqmc import JointExtrinsicMarginalizer
from pycbc.inference.models.relbin_cpu import sample_psi_marg_phi_dist_c
from pycbc.types import FrequencySeries
from pycbc.waveform.waveform_modes import source_to_j_frame
from pycbc.workflow import WorkflowConfigParser


def _full_prior(tc_b=(-0.05, 0.15), d_b=(20.0, 2000.0)):
    p = math.pi
    ds = (
        pd.Uniform(mass1=(1.0, 60.0), mass2=(1.0, 60.0)),
        pd.Uniform(tc=tc_b),
        *(
            pd.UniformAngle(**{k: (0.0, s * p)})
            for k, s in (("ra", 2), ("polarization", 1), ("coa_phase", 2))
        ),
        pd.CosAngle(dec=(-0.5 * p, 0.5 * p)),
        pd.SinAngle(inclination=(0.0, p)),
        pd.UniformPowerLaw(dim=3, distance=d_b),
    )
    return pd.JointDistribution([x for d in ds for x in d.params], *ds)


def _rq(app, inj, fid, fl, fh, dur, snr, dets=("H1", "L1", "V1"), **o):
    ra, dec = o.pop("ra", 1.95), o.pop("dec", -0.45)
    nq, mp = o.pop("n_rqmc", 64), o.pop("mp", False)
    zero, db = o.pop("zero", False), o.pop("d_b", (20.0, 3000.0))
    dfs, psds, ev_p, _, _, _ = _make_network_data(
        app, inj, fl, fh, dur, snr, dets=dets, ra=ra, dec=dec, pol=0.82, tc=0.05
    )
    if zero:
        dfs = {
            k: FrequencySeries(0 * v.data, v.delta_f, v.epoch) for k, v in dfs.items()
        }
    pr, lc, hc = _full_prior(d_b=db), dict.fromkeys(dets, fl), dict.fromkeys(dets, fh)
    kw = dict(
        low_frequency_cutoff=lc,
        high_frequency_cutoff=hc,
        psds=psds,
        static_params={"approximant": app},
        fiducial_params=fid,
        prior=pr,
        epsilon=0.05,
        max_bin_df=6.0,
        reference_distance=100.0,
        marginalize_phase=mp,
        marginalize_extrinsic_rqmc=True,
        extrinsic_rqmc_samples=nq,
        extrinsic_rqmc_seed=202601,
        marginalize_reconstruct="phase",
    )
    return Relative(list(pr.variable_args), dfs, **kw), ev_p


class TestExtrinsicRQMC(unittest.TestCase):
    """Accuracy, vESS, unbiasedness, reconstruction, and INI/HDF5 tests."""

    def _ref(self, rb, ev_p, n_scr=32, m_ref=1024, k_ref=4, zi=None):
        em, pr = rb.extrinsic_marg, rb.marginalized_extrinsic_priors.get("distance")
        kw = dict(dist_prior=pr, marginalize_phase=em.marginalize_phase, n_rqmc=m_ref)
        ref = JointExtrinsicMarginalizer(
            rb, (em.tc_min, em.tc_max), (em.dmin, em.dmax), **kw, seed=9991
        )
        for k in "_cond_active _cond_mu_int _cond_mu_ext _cond_b _cond_sig_c".split():
            setattr(ref, k, getattr(em, k))
        lr = float(np.mean([ref.marginalize(ev_p, z_int=zi)[0] for _ in range(k_ref)]))
        t0, vs, ve = time.perf_counter(), [], []
        for _ in range(n_scr):
            lv, info = em.marginalize(ev_p, z_int=zi)
            vs.append(lv)
            ve.append(info["vess"])
        ms, va = (time.perf_counter() - t0) * 1e3 / n_scr, np.asarray(vs, float)
        sd = float(np.std(va, ddof=1))
        return (
            lr,
            float(np.mean(va) - lr),
            sd / math.sqrt(n_scr),
            sd,
            float(np.mean(ve)),
            ms,
        )

    def test_d3_d2_d1_bias_and_vess_taylorf2(self):
        rng = np.random.default_rng(19)
        inj = {"mass1": 1.4, "mass2": 1.35, "spin1z": 0.02, "spin2z": -0.01}
        inj.update(inclination=0.45, coa_phase=0.7)
        fid, ct = dict(inj, mass1=1.4005, mass2=1.3495), math.cos(0.45)
        cfgs = (
            ("D3_TF2_mp1", ("H1", "L1", "V1"), True, True),
            ("D3_TF2_mp0", ("H1", "L1", "V1"), False, True),
            ("D2_TF2_mp1", ("H1", "L1"), True, True),
            ("D1_TF2_mp1", ("H1",), True, False),
        )
        for lbl, dets, mp, cond in cfgs:
            ag = ("TaylorF2", inj, fid, 20.0, 2048.0, 128.0, 25.0, dets)
            rb, ev = _rq(*ag, n_rqmc=128, mp=mp)
            zv = None
            if cond:
                zi = rng.normal(0.0, 0.1, (64, 2))
                ns = rng.normal(0.0, 0.09, (64, 1))
                ze = np.clip(ct + 0.15 * zi[:, :1] + ns, -0.995, 0.995)
                rb.extrinsic_marg.update_conditional_proposal(zi, ze, np.zeros(64))
                zv = np.zeros(2)
            _, bias, se, sd, vm, ms = self._ref(rb, ev, 32, 512, 4, zv)
            print(
                f"[{lbl}] {ms:.2f}ms bias={bias:+.4f}({se:.4f}) sd={sd:.4f} v={vm:.1f}"
            )
            self.assertLess(abs(bias), max(0.01, 3.5 * se), lbl)
            if lbl != "D2_TF2_mp1":
                self.assertLess(sd, 0.06, lbl)
                self.assertGreaterEqual(vm, 50.0, lbl)
            else:
                self.assertGreaterEqual(vm, 20.0, lbl)

    def test_xphm_face_and_edge_conditional_vess(self):
        rng = np.random.default_rng(77)
        base = dict(mass1=35.0, mass2=22.0, spin1x=0.35, spin1y=-0.2, spin1z=0.3)
        base.update(spin2x=-0.15, spin2y=0.25, spin2z=-0.1, coa_phase=0.9, f_ref=20.0)
        for lbl, snr, inc, sc, vr in (
            ("XPHM_face25", 25.0, 0.28, 0.045, 45.0),
            ("XPHM_face100", 100.0, 0.25, 0.012, 45.0),
            ("XPHM_edge100", 100.0, 1.50, 0.003, 35.0),
        ):
            inj = dict(base, inclination=inc)
            fid = dict(inj, mass1=35.4, mass2=21.7)
            rb, ev = _rq("IMRPhenomXPHM", inj, fid, 20.0, 1024.0, 8.0, snr, n_rqmc=128)
            stf = source_to_j_frame(dict(ev, f_ref=20.0), approximant="IMRPhenomXPHM")
            ct, zi = math.cos(stf[3]), rng.normal(0.0, 0.1, (64, 2))
            ns = rng.normal(0.0, sc, (64, 1))
            ze = np.clip(ct + 0.15 * zi[:, :1] + ns, -0.995, 0.995)
            rb.extrinsic_marg.update_conditional_proposal(zi, ze, np.zeros(64))
            zv = np.zeros(2)
            _, c = rb.extrinsic_marg.marginalize(ev, z_int=zv, return_cache=True)
            rat = float(np.mean(np.exp(c.log_pi3 - c.log_q3)))
            lr, bias, se, sd, vm, ms = self._ref(rb, ev, 16, 512, 4, zv)
            print(
                f"[{lbl}] {ms:.2f}ms r={rat:.3f} b={bias:+.4f} sd={sd:.4f} v={vm:.1f}"
            )
            self.assertLess(abs(bias), max(0.025, 3.5 * se), lbl)
            self.assertGreaterEqual(vm, vr, lbl)
            if "face" in lbl:
                self.assertLess(sd, 0.055, lbl)

    def test_low_snr_third_ifo_falls_back_to_ring(self):
        inj = dict(mass1=36.0, mass2=29.0, spin1z=0.1, spin2z=-0.05)
        inj.update(inclination=0.5, coa_phase=0.8, f_ref=20.0)
        fid = dict(inj, mass1=36.2, mass2=28.8)
        ag = ("IMRPhenomXPHM", inj, fid, 20.0, 1024.0, 8.0, 8.7)
        rb, ev = _rq(*ag, ra=0.3, dec=0.5, n_rqmc=64)
        _, bias, se, sd, vm, ms = self._ref(rb, ev, 24, 1024, 4)
        print(f"[D3_lowSNR_V1] {ms:.2f}ms bias={bias:+.4f}({se:.4f}) v={vm:.1f}")
        self.assertLess(abs(bias), max(0.12, 3.5 * se))
        self.assertGreaterEqual(vm, 6.0)
        st, em, ep = rb.prepare_intrinsic(ev), rb.extrinsic_marg, rb.data_epochs
        tl = em.tc_min - 0.045 - max(ep.values())
        tw = em.tc_max + 0.045 - min(ep.values())
        tpk, sigt, r2pk = rb.dominant_snr_peaks(st, tl, tw)
        tpk_clean = dict(tpk)
        tpk["V1"], u = tpk["H1"] + 0.08, em._next_sobol()
        fo = dict.fromkeys(rb.ifos, 1 / 3)
        ag_d3 = (u[:, 0], u[:, 1], ["H1", "L1", "V1"], tpk, sigt, r2pk, fo)
        nh, lq, nh_pk, mc = em._draw_sky_d3(*ag_d3, 100.0, None, st)
        self.assertTrue(mc is None and nh_pk.ndim == 2 and np.all(np.isfinite(lq)))
        dte = em._wt(nh[:, :8])[1]
        tc_bad, _ = em._tc_center_width(dte, tpk, sigt, r2pk)
        tc_ok, _ = em._tc_center_width(dte, tpk_clean, sigt, dict(r2pk, V1=0.0))
        self.assertLess(float(np.max(np.abs(tc_bad - tc_ok))), 1e-6)

    def test_reconstruct_null_guard_and_ini_hdf5(self):
        inj = dict(mass1=35.0, mass2=22.0, spin1x=0.3, spin1y=0.1, spin1z=0.25)
        inj.update(spin2z=-0.1, inclination=0.65, coa_phase=1.1, f_ref=20.0)
        fid = dict(inj, mass1=35.3, mass2=21.8)
        with self.assertRaises(ValueError):
            _rq("IMRPhenomXPHM", inj, fid, 20.0, 1024.0, 8.0, 20.0, mp=True)
        ti = dict(mass1=1.4, mass2=1.35, inclination=0.5, coa_phase=0.7)
        z_a = ("TaylorF2", ti, ti, 20.0, 1024.0, 32.0, 20.0)
        rz, ez = _rq(*z_a, mp=True, zero=True, d_b=(1e5, 2e5))
        zm = float(np.mean([rz.extrinsic_marg.marginalize(ez)[0] for _ in range(16)]))
        self.assertLess(abs(zm), 0.01)
        rb, ev = _rq("IMRPhenomXPHM", inj, fid, 20.0, 1024.0, 8.0, 25.0)
        rb.update(**ev)
        rec = (rb.loglr, rb.reconstruct(seed=12))[1]
        ek = "tc ra dec polarization inclination coa_phase distance".split()
        ck = dict(
            low_frequency_cutoff=rb.low_frequency_cutoff,
            high_frequency_cutoff=rb.high_frequency_cutoff,
            psds=rb.psds,
            static_params=rb.static_params,
            epsilon=0.05,
            max_bin_df=6.0,
            reference_distance=100.0,
        )
        rx = Relative(
            ["mass1", "mass2", *ek],
            rb.data,
            **ck,
            fiducial_params=dict(fid, **{k: rec[k] for k in ek[:4]}),
            mode_decomposition="auto",
            marginalize_phase=False,
        )
        rx.update(**dict(ev, **{k: rec[k] for k in ek}))
        self.assertLess(abs(rec["loglr"] - float(rx.loglr)), 0.15)
        self.assertFalse(rb.distance_marginalization)
        d_s = float(rb.current_stats["distance"])
        self.assertTrue("distance" in rb.reconstruct_stats and 20.0 <= d_s <= 3e3)
        self.assertAlmostEqual(
            float(rb.current_stats["vess"]), rb._last_rqmc_cache.vess, places=6
        )
        ini = (
            "[model]\nname=relative\nmode_decomposition=auto\nmass1_ref=35.3\n"
            "marginalize_extrinsic_rqmc=True\nextrinsic_rqmc_samples=64\n"
            "epsilon=0.05\nmax_bin_df=6.0\nmass2_ref=21.8\n"
        )
        (cp := WorkflowConfigParser()).read_string(ini)
        ex = Relative.extra_args_from_config(cp, "model", skip_args=["name"])
        pi = _full_prior(tc_b=(0.0, 0.1))
        ri = Relative(
            list(pi.variable_args),
            rb.data,
            **{k: ck[k] for k in list(ck)[:4]},
            prior=pi,
            **ex,
        )
        self.assertTrue(
            ri.marginalize_extrinsic_rqmc and ri.extrinsic_marg.n_rqmc == 64
        )
        with tempfile.TemporaryDirectory() as td:
            with PosteriorFile(fp_p := f"{td}/test_meta.hdf", "w") as fp:
                ri.write_metadata(fp)
            with PosteriorFile(fp_p, "r") as fp:
                self.assertEqual(float(fp.attrs["mass1_ref"]), 35.3)
        z9, c1 = np.zeros((1, 9), np.complex128), np.zeros((1, 5), np.complex128)
        c2, z16, a0 = c1.copy(), np.zeros(16), np.array([0.0])
        for amp in (100.0, 0.0):
            c1[0, 2], q0 = amp, z9.copy()
            q0[0, 4] = 1.0
            a = (c1, c2, q0, z9, z9, np.array([0.5]), a0, 100.0, 10.0, 1e3)
            b = (10.0, 1, 1, 0.0, 2.0, z16, math.log(10.0), 1.0)
            o, p, lq = sample_psi_marg_phi_dist_c(*a, *b)
            self.assertTrue(np.all(np.isfinite(o) & np.isfinite(p) & np.isfinite(lq)))

    def test_eval_3d_marg_accuracy_consistency_and_reconstruct(self):
        from scipy.special import logsumexp
        from scipy.stats import qmc

        from pycbc.inference.models.extrinsic_rqmc import _gl_rule
        from pycbc.inference.models.relbin_cpu import marg_tc_phi_dist_det_c

        bns = {
            "mass1": 1.4,
            "mass2": 1.35,
            "spin1z": 0.02,
            "spin2z": -0.01,
            "inclination": 0.45,
            "coa_phase": 0.7,
        }
        bbh = {
            "mass1": 35.0,
            "mass2": 28.0,
            "spin1x": 0.15,
            "spin1y": -0.05,
            "spin1z": 0.25,
            "spin2x": -0.1,
            "spin2y": 0.12,
            "spin2z": -0.15,
            "inclination": 0.85,
            "coa_phase": 1.1,
        }
        nsbh = {
            "mass1": 9.0,
            "mass2": 1.4,
            "spin1x": 0.15,
            "spin1y": -0.05,
            "spin1z": 0.25,
            "spin2z": 0.01,
            "inclination": 0.7,
            "coa_phase": 0.5,
        }
        xg, lwg = _gl_rule(12)

        def dense_3d(rb, p, ra, dec, cth, psi):
            em, ep, st = rb.extrinsic_marg, rb.data_epochs, rb.prepare_intrinsic(p)
            fs = [
                np.linspace(
                    max(em.tc_min, p["tc"] - w), min(em.tc_max, p["tc"] + w), 17
                )
                for w in (0.015, 0.002, 0.0004)
            ]
            e2 = np.unique(np.concatenate([np.linspace(em.tc_min, em.tc_max, 33), *fs]))
            mids, hvs = 0.5 * (e2[:-1] + e2[1:]), 0.5 * (e2[1:] - e2[:-1])
            ok = hvs > 1e-12
            mids, hvs = mids[ok], hvs[ok]
            tc_g = (mids[:, None] + hvs[:, None] * xg[None, :]).ravel()
            lw_g = (np.log(hvs / em.tc_span)[:, None] + lwg[None, :]).ravel()
            nh = np.array(
                [
                    math.cos(dec) * math.cos(ra - em.gmst),
                    math.cos(dec) * math.sin(ra - em.gmst),
                    math.sin(dec),
                ]
            )[:, None]
            wt, dte = em._wt(nh)
            za = rb.eval_z_at_times(
                st, {i: tc_g[None] + dte[i][:, None] - ep[i] for i in em.ifos}
            )
            cp, cn, q0, qpn, qnp = rb.harmonics_from_z(
                st, np.array([math.acos(cth)]), wt, za, True
            )
            ctg = np.ascontiguousarray
            l3, _ = marg_tc_phi_dist_det_c(
                ctg(cp[0], complex),
                ctg(cn[0], complex),
                ctg(q0, complex),
                ctg(qpn, complex),
                ctg(qnp, complex),
                np.array([psi]),
                lw_g[None, :],
                *em._mc0,
                *em._mc1,
                *em._mc2,
            )
            return float(l3[0])

        cases = [
            ("TF2_BNS_mp1", "TaylorF2", bns, 30.0, 16.0, 15.0, True, 0.0, 0.82),
            (
                "XPHM_face25",
                "IMRPhenomXPHM",
                dict(bbh, inclination=0.05),
                20.0,
                8.0,
                25.0,
                False,
                0.0,
                0.82,
            ),
            (
                "XPHM_face100",
                "IMRPhenomXPHM",
                dict(bbh, inclination=0.05),
                20.0,
                8.0,
                100.0,
                False,
                0.0,
                0.82,
            ),
            (
                "XPHM_edge100",
                "IMRPhenomXPHM",
                dict(bbh, inclination=1.5),
                20.0,
                8.0,
                100.0,
                False,
                0.0,
                0.93,
            ),
            ("XPHM_off_0.02", "IMRPhenomXPHM", bbh, 20.0, 8.0, 25.0, False, 0.02, 0.82),
            ("XPHM_low8.7", "IMRPhenomXPHM", bbh, 20.0, 8.0, 8.7, False, 0.0, 0.82),
            ("XPHM_NSBH", "IMRPhenomXPHM", nsbh, 25.0, 16.0, 18.0, False, 0.0, 0.82),
        ]
        models = {}
        for name, app, inj, fl, dur, snr, mp, dr, ps in cases:
            rb, ev = _rq(app, inj, dict(inj), fl, 512.0, dur, snr, mp=mp, n_rqmc=256)
            models[name] = (rb, ev, mp)
            ra, dec, cth = ev["ra"] + dr, ev["dec"], math.cos(ev["inclination"])
            v1 = float(rb.eval_3d_marg(ev, [ra], [dec], [cth], [ps])[0])
            v2 = float(rb.eval_3d_marg(ev, [ra], [dec], [cth], [ps])[0])
            self.assertEqual(v1, v2)
            self.assertLess(abs(v1 - dense_3d(rb, ev, ra, dec, cth, ps)), 1e-3, name)

        for name in ("TF2_BNS_mp1", "XPHM_low8.7"):
            rb, ev, mp = models[name]
            em, ep, st = rb.extrinsic_marg, rb.data_epochs, rb.prepare_intrinsic(ev)
            z7 = float(np.mean([em.marginalize(ev)[0] for _ in range(8)]))
            tpk, sigt, r2pk = rb.dominant_snr_peaks(
                st,
                em.tc_min - 0.045 - max(ep.values()),
                em.tc_max + 0.045 - min(ep.values()),
            )
            u = qmc.Sobol(4, scramble=True, seed=99).random_base2(10)
            ra, dec, _, cth, lpi3, lq3 = em._draw_3d_extrinsics(
                u[:, :3], tpk, sigt, r2pk, None, st
            )
            l3 = rb.eval_3d_marg(
                ev,
                ra,
                dec,
                cth,
                math.pi * u[:, 3],
                tpk=tpk,
                sigt=sigt,
                r2pk=r2pk,
                use_eim=False,
            )
            self.assertLess(
                abs(float(logsumexp(l3 + lpi3 - lq3) - math.log(len(ra))) - z7),
                0.05,
                name,
            )
            _, cache = rb.eval_3d_marg(
                ev,
                [ev["ra"]],
                [ev["dec"]],
                [math.cos(ev["inclination"])],
                [ev["polarization"]],
                return_cache=True,
            )
            rec = em.reconstruct_3d(ev, cache, 0, rng=np.random.default_rng(42))
            rb.marginalize_extrinsic_rqmc = rb.marginalize_phase = False
            rb.update(
                **{
                    **ev,
                    **{
                        k: rec[k]
                        for k in (
                            "tc",
                            "ra",
                            "dec",
                            "polarization",
                            "inclination",
                            "coa_phase",
                            "distance",
                        )
                    },
                }
            )
            exact = float(rb.loglr)
            rb.marginalize_extrinsic_rqmc, rb.marginalize_phase = True, mp
            self.assertLess(abs(rec["loglr"] - exact), 1e-5, name)

    def test_eval_extrinsic_marg_crn_fixed_costh_and_state(self):
        from scipy.special import logsumexp

        bbh = dict(mass1=35.0, mass2=28.0, spin1x=0.15, spin1y=-0.05, spin1z=0.25)
        bbh.update(spin2z=-0.15, inclination=0.65, coa_phase=1.1)
        rb, ev = _rq("IMRPhenomXPHM", bbh, dict(bbh), 20.0, 512.0, 8.0, 35.0)
        em, st = rb.extrinsic_marg, rb.prepare_intrinsic(ev)
        u = em._next_sobol(128)
        v1 = rb.eval_extrinsic_marg(ev, fixed_u=u)[0]
        self.assertEqual(v1, rb.eval_extrinsic_marg(None, state=st, fixed_u=u)[0])
        z7 = float(
            np.mean([rb.eval_extrinsic_marg(ev, n_rqmc=256)[0] for _ in range(4)])
        )
        cs, ws = np.polynomial.legendre.leggauss(16)
        kw = dict(state=st, n_rqmc=128)
        rs = [rb.eval_extrinsic_marg(ev, fixed_cos_theta_jn=float(c), **kw) for c in cs]
        l6 = np.array([r[0] for r in rs]) + np.log(0.5 * ws)
        self.assertGreater(
            min(r[1]["vess"] for c, r in zip(cs, rs, strict=True) if c > 0.5), 2.0
        )
        self.assertLess(abs(float(logsumexp(l6)) - z7), 0.05)
        em._sky_cache = None
        t6 = time.perf_counter()
        _, cc = rb.eval_extrinsic_marg(
            ev, fixed_cos_theta_jn=0.5, **kw, return_cache=True
        )
        dt6 = time.perf_counter() - t6
        em._sky_cache = None
        t7 = time.perf_counter()
        rb.eval_extrinsic_marg(ev, **kw)
        self.assertLess(dt6, time.perf_counter() - t7)
        rec = em.reconstruct_extrinsic(ev, cc, rng=np.random.default_rng(7))
        self.assertAlmostEqual(math.cos(rec["theta_jn"]), 0.5, places=6)

    def test_hybrid_b1_analytic_sky_jacobian_and_parity(self):
        from pycbc.inference.models.extrinsic_rqmc import _b1_geom, _trigfree_wt

        inj = dict(mass1=36.0, mass2=29.0, spin1z=0.1, spin2z=-0.05)
        inj.update(inclination=0.5, coa_phase=0.8, f_ref=20.0)
        rb, ev = _rq("IMRPhenomXPHM", inj, dict(inj), 20.0, 512.0, 8.0, 9.0, n_rqmc=64)
        em, st = rb.extrinsic_marg, rb.prepare_intrinsic(ev)
        gm2 = _b1_geom(em.loc, ("H1", "L1"))
        tpk, sigt, r2p = rb.dominant_snr_peaks(st, em.tc_min, em.tc_max)
        nh = em._draw_3d_extrinsics(em._next_sobol(128), tpk, sigt, r2p, state=st)[2]
        wt0, dt0 = em._wt(nh)
        wt1, dt1 = _trigfree_wt(em.dets, em.ifos, nh)
        self.assertLess(float(np.max(np.abs(wt0 - wt1))), 2e-4)
        for ifo in em.ifos:
            self.assertLess(float(np.max(np.abs(dt0[ifo] - dt1[ifo]))), 1e-9)
        self.assertAlmostEqual(
            4.0 * gm2["t12_max"] * gm2["c_j"] * math.pi**2 / (4.0 * math.pi),
            gm2["t12_max"] ** 2 * math.pi,
            places=10,
        )
        u = em._next_sobol(512)
        em.sky_mode = "b0"
        l0 = float(em.marginalize(ev, fixed_u=u, state=st)[0])
        em.sky_mode = "b1"
        l1, c1 = em.marginalize(ev, fixed_u=u, state=st, return_cache=True)
        self.assertLess(abs(float(l1) - l0), 0.15)
        rec = em.reconstruct_extrinsic(ev, c1, rng=np.random.default_rng(11))
        self.assertTrue(np.isfinite(rec["loglr"]))
        em.sky_mode = "hybrid"

    def test_precessing_weak_third_ifo_peak_and_d2_refinement(self):
        rng = np.random.default_rng(404)
        inj = dict(
            mass1=15.0,
            mass2=4.5,
            spin1x=0.45,
            spin1y=-0.3,
            spin1z=0.5,
            spin2z=-0.05,
            inclination=0.9,
            coa_phase=1.1,
            f_ref=20.0,
        )
        dfs, psds, ev, _, _, _ = _make_network_data(
            "IMRPhenomXPHM",
            inj,
            20.0,
            512.0,
            8.0,
            9.5,
            dets=("H1", "L1", "V1"),
            ra=5.6,
            dec=0.74,
            pol=1.56,
        )
        psds["V1"] = psds["V1"] * 9.0
        for det_k, fs in dfs.items():
            sig_std = np.sqrt(psds[det_k].numpy() / (4.0 * fs.delta_f))
            noise = (
                rng.standard_normal(len(fs)) + 1j * rng.standard_normal(len(fs))
            ) * sig_std
            noise[fs.sample_frequencies.numpy() < 20.0] = 0.0
            dfs[det_k] = FrequencySeries(fs.numpy() + noise, fs.delta_f, fs.epoch)
        pr = _full_prior()
        kw = dict(
            low_frequency_cutoff=dict.fromkeys(("H1", "L1", "V1"), 20.0),
            high_frequency_cutoff=dict.fromkeys(("H1", "L1", "V1"), 512.0),
            psds=psds,
            static_params={"approximant": "IMRPhenomXPHM"},
            fiducial_params=dict(inj),
            prior=pr,
            epsilon=0.05,
            max_bin_df=6.0,
            reference_distance=100.0,
            marginalize_phase=False,
            marginalize_extrinsic_rqmc=True,
            extrinsic_rqmc_samples=64,
            extrinsic_rqmc_seed=202607,
            marginalize_reconstruct="phase",
        )
        rb = Relative(list(pr.variable_args), dfs, **kw)
        em, st = rb.extrinsic_marg, rb.prepare_intrinsic(ev)
        tpk, _, r2pk = rb.dominant_snr_peaks(st, em.tc_min - 0.04, em.tc_max + 0.04)
        self.assertLess(r2pk["V1"], 16.0)
        self.assertFalse(em._use_b1_sky(r2pk, tpk))
        em.sky_mode = "hybrid"
        vals = [em.marginalize(ev, state=st, n_rqmc=64) for _ in range(12)]
        self.assertGreater(float(np.median([v[1]["vess"] for v in vals])), 4.0)
        l_hyb = float(em.marginalize(ev, state=st, n_rqmc=1024)[0])
        em.sky_mode = "b1"
        l_b1 = float(
            np.mean([em.marginalize(ev, state=st, n_rqmc=2048)[0] for _ in range(4)])
        )
        self.assertLess(abs(l_hyb - l_b1), 0.35)


if __name__ == "__main__":
    unittest.main()
