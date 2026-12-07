"""Unit tests for PR 4: hierarchical_bank_scan, EIM-ROQ, and GamesNextSampler."""

import json
import math
import os
import tempfile
import unittest

import numpy as np
from scipy.special import logsumexp
from utils import parse_args_cpu_only, simple_exit

from pycbc.detector import Detector
from pycbc.distributions import JointDistribution, Uniform
from pycbc.filter import hierarchical_bank_scan
from pycbc.inference import models, sampler
from pycbc.inference.io.dynesty import DynestyFile
from pycbc.inference.models import BaseModel
from pycbc.inference.sampler import games_next as gn
from pycbc.noise.gaussian import frequency_noise_from_psd
from pycbc.psd.analytical import aLIGOZeroDetHighPower
from pycbc.types import FrequencySeries
from pycbc.waveform import get_fd_waveform, get_fd_waveform_sequence
from pycbc.workflow import WorkflowConfigParser

parse_args_cpu_only("GamesNextSampler")


class TwoModeBananaModel(BaseModel):
    """Analytic 2-mode curved banana in [-5, 5]^2 with exact logZ = -log(100)."""

    name, exact_logz = "two_mode_banana_test", -math.log(100.0)

    def _loglikelihood(self):
        x, y = float(self.current_params["x"]), float(self.current_params["y"])
        bs = [
            -0.5
            * (
                ((x + s * 1.8) / 0.35) ** 2
                + ((y - s * 0.3 * (x + s * 1.8) ** 2) / 0.28) ** 2
            )
            for s in (1.0, -1.0)
        ]
        return float(logsumexp(bs) - math.log(4 * math.pi * 0.35 * 0.28))

    def eval_tier0_loglr(self, params):
        x, y = float(params["x"]), float(params["y"])
        gs = [-0.5 * (((x + s) / 0.45) ** 2 + (y / 0.45) ** 2) for s in (1.8, -1.8)]
        return float(logsumexp(gs))


def _bbh_cfg(with_st=True):
    df, flen, psd0 = 0.25, 2049, aLIGOZeroDetHighPower(2049, 0.25, 30.0)
    inj = json.loads(
        '{"approximant":"IMRPhenomXPHM","mass1":36.0,"mass2":29.0,"spin1z":0.15,'
        '"spin2z":-0.1,"inclination":0.5,"coa_phase":0.8,"polarization":0.7,'
        '"ra":1.2,"dec":0.35,"tc":0.02,"distance":420.0,"f_lower":30.0,"f_ref":30.0}'
    )
    hp, hc = (x.resize(flen) or x for x in get_fd_waveform(delta_f=df, **inj))
    data, psds, freqs = {}, {}, np.arange(flen, dtype=float) * df
    for ifo in ("H1", "L1"):
        fp, fc, dt = Detector(ifo).antenna_pattern_and_delay(1.2, 0.35, 0.7, 0.02)
        sig = (fp * hp.numpy() + fc * hc.numpy()) * np.exp(
            -2j * np.pi * freqs * (2.02 + dt)
        )
        n = frequency_noise_from_psd(psd0, seed=7 + (ifo == "L1")).numpy()
        data[ifo], psds[ifo] = FrequencySeries(sig + n, df, -2.0), psd0.copy()
    cp = WorkflowConfigParser()
    cp.remove_section("environment")
    rk = "mass1 mass2 tc ra dec polarization inclination coa_phase distance".split()
    st = (
        "; [sampling_params]; mass1,mass2=mchirp,delta; "
        "[sampling_transforms-mchirp+delta]; name=mass1_mass2_to_mchirp_delta"
    )
    ap = "H1:aLIGOZeroDetHighPower L1:aLIGOZeroDetHighPower"
    cfg = (
        f"[data]; instruments=H1 L1; trigger-time=0; analysis-start-time=-2; "
        f"analysis-end-time=2; psd-model={ap}; fake-strain={ap}; "
        "sample-rate=H1:1024 L1:1024; channel-name=H1:STRAIN L1:STRAIN; "
        "[model]; name=relative; mode_decomposition=True; "
        "marginalize_extrinsic_rqmc=True; reference_distance=100; "
        "extrinsic_rqmc_samples=32; extrinsic_rqmc_seed=5; "
        "marginalize_reconstruct=phase; low-frequency-cutoff=H1:30 L1:30; "
        "high-frequency-cutoff=H1:480 L1:480; "
        + "; ".join(f"{k}_ref={inj[k]}" for k in rk)
        + "; [variable_params]; "
        + "; ".join(f"{k}=" for k in rk)
        + "; [static_params]; approximant=IMRPhenomXPHM; spin1z=0.15; spin2z=-0.1; "
        "f_ref=30; [prior-mass1]; name=uniform; min-mass1=33; max-mass1=39; "
        "[prior-mass2]; name=uniform; min-mass2=26; max-mass2=32; [prior-tc]; "
        "name=uniform; min-tc=-0.1; max-tc=0.1; [prior-ra]; name=uniform_angle; "
        "[prior-dec]; name=cos_angle; [prior-polarization]; name=uniform_angle; "
        "min-polarization=0; max-polarization=3.14159; [prior-inclination]; "
        "name=sin_angle; [prior-coa_phase]; name=uniform_angle; [prior-distance]; "
        "name=uniform_power_law; dim=3; min-distance=50; max-distance=2000; "
        "[sampler]; name=games_next; n_amis_rounds=1; n_amis_samples=32; "
        "n_prod_samples=64; n_scrambles=4; exact_verify_audit_samples=24"
        + (st if with_st else "")
    ).replace("; ", "\n")
    cp.read_string(cfg)
    return cp, data, psds, inj


class TestGamesNext(unittest.TestCase):
    def test_analytic_multimodal_rr_and_rqmc_vrf(self):
        pr = JointDistribution(["x", "y"], Uniform(x=(-5, 5)), Uniform(y=(-5, 5)))
        m = TwoModeBananaModel(["x", "y"], prior=pr)
        kw = json.loads(
            '{"n_amis_rounds":4,"n_amis_samples":256,"n_prod_samples":1024,'
            '"n_scrambles":8,"n_mix":8,"russian_roulette":true,'
            '"exact_verify_mode":"none","seed":11}'
        )
        smp = gn.GamesNextSampler(m, **kw)
        smp.run()
        tel = smp._telemetry
        self.assertTrue(tel["n_tier0_evals"] > 0 and tel["pareto_k"] < 0.5)
        self.assertLess(abs(smp.log_evidence - m.exact_logz), 0.12)
        x0 = np.random.default_rng(11).uniform(-5.0, 5.0, (256, 2))
        lw0 = np.array([smp._eval_tier1(v)[0] for v in x0])
        mus, chs, wts = gn._fit_student_em(x0, lw0, 4, 4.0)
        re, me = [], []
        rk = json.loads(
            '{"n_amis_rounds":3,"n_amis_samples":128,"n_prod_samples":512,'
            '"n_scrambles":8,"russian_roulette":false,"exact_verify_mode":"none"}'
        )
        for sd in range(6):
            sr = gn.GamesNextSampler(m, seed=100 + sd, **rk)
            sr.run()
            self.assertLess(abs(sr.log_evidence - m.exact_logz), 0.25)
            re.append(sr.log_evidence - m.exact_logz)
            u = np.random.default_rng(200 + sd).random((512, 4))
            xm = gn._sample_t_mix(mus, chs, wts, 4.0, u)
            _, _, lqm = gn._t_logpdf_parts(xm, mus, chs, wts, 4.0)
            lpi = np.array([sr._eval_tier1(v)[0] + m.logprior for v in xm])
            me.append(float(logsumexp(lpi - lqm) - math.log(512)) - m.exact_logz)
        self.assertGreater(float(np.var(me)) / max(float(np.var(re)), 1e-12), 2.0)

    def test_hierarchical_bank_scan_both_backends(self):
        _, data, psds, _ = _bbh_cfg(with_st=False)
        f_sp = np.arange(120, 2049, dtype=float) * 0.25
        specs = np.zeros((3, 2049), complex)
        tl = json.loads(
            '[{"mass1":22,"mass2":18},{"mass1":36,"mass2":29,"spin1z":0.15,'
            '"spin2z":-0.1},{"mass1":52,"mass2":40}]'
        )
        wkw = json.loads(
            '{"approximant":"IMRPhenomXPHM","distance":1,"inclination":0,"coa_phase":0,"f_ref":30}'
        )
        wkw["sample_points"] = f_sp
        for i, tp in enumerate(tl):
            specs[i, 120:] = get_fd_waveform_sequence(**wkw, **tp)[0]
        ag = (data, psds, (tl, specs), 30.0, 480.0, (-0.15, 0.15))
        r_mf = hierarchical_bank_scan(*ag, k_seeds=3, k_sky=64, use_matchedfilter=True)
        r_np = hierarchical_bank_scan(*ag, k_seeds=3, k_sky=64, use_matchedfilter=False)
        self.assertEqual((r_mf["backend"], r_np["backend"]), ("matchedfilter", "numpy"))
        self.assertEqual((r_mf["best_template_idx"], r_np["best_template_idx"]), (1, 1))
        self.assertLess(np.max(np.abs(r_mf["z_peaks"] - r_np["z_peaks"])), 1e-2)
        self.assertAlmostEqual(float(np.sum(r_mf["sky_probs"])), 1.0, places=6)
        self.assertGreaterEqual(len(r_mf["fiducial_anchors"]), 2)

    def test_eim_roq_and_mode_b_fallback(self):
        cp, data, psds, inj = _bbh_cfg(with_st=False)
        rb = models.read_from_config(cp, data=data, psds=psds)
        p_t = dict(mass1=35.7, mass2=29.2)
        cal = [
            {"mass1": 36 + a, "mass2": 29 + b}
            for a in (-1, -0.3, 0.3, 1)
            for b in (-0.8, -0.25, 0.25, 0.8)
        ]
        ok_t0 = np.isfinite(rb.eval_tier0_loglr(p_t))
        self.assertTrue(ok_t0 and rb.build_eim_roq(cal, max_rank=48, tol=1e-6))
        u = rb.reference_distance / inj["distance"]
        ex = (p_t, inj["ra"], inj["dec"], inj["polarization"], inj["tc"])
        rb._eim_active = True
        s1, h1 = rb.sh_hh_at_phase(*rb.evaluate_harmonics(*ex), inj["coa_phase"])
        rb._eim_active = False
        s2, h2 = rb.sh_hh_at_phase(*rb.evaluate_harmonics(*ex), inj["coa_phase"])
        d_ex = (u * s1 - 0.5 * u * u * h1) - (u * s2 - 0.5 * u * u * h2)
        self.assertLess(abs(d_ex), 1e-3)
        rb._eim_active, rs = True, rb.extrinsic_marg._rng.bit_generator.state
        ll_r, _ = rb.eval_extrinsic_marg(p_t, use_eim=True)
        rb.extrinsic_marg._rng.bit_generator.state = rs
        ll_x, _ = rb.eval_extrinsic_marg(p_t, use_eim=False)
        self.assertLess(abs(ll_r - ll_x), 1e-3)
        orig_b = rb.build_eim_roq

        def _corrupt(cp_cal, **kw):
            ok = orig_b(cp_cal, **kw)
            rb._b_roq *= 25.0
            return ok

        rb.build_eim_roq = _corrupt
        skw = json.loads(
            '{"n_amis_rounds":1,"n_amis_samples":32,"n_prod_samples":64,'
            '"n_scrambles":4,"use_matchedfilter_scan":false,"exact_verify_audit_samples":32,"seed":7}'
        )
        smp = gn.GamesNextSampler(rb, **skw)
        smp.run()
        self.assertTrue(smp._telemetry["fallback_to_mode_a"] and not rb._eim_active)

    def test_config_sampling_transforms_and_hdf5_roundtrip(self):
        cp, data, psds, _ = _bbh_cfg(with_st=True)
        model = models.read_from_config(cp, data=data, psds=psds)
        with tempfile.TemporaryDirectory() as td:
            ofn = os.path.join(td, "gn.hdf")
            smp = sampler.load_from_config(cp, model, output_file=ofn)
            smp.run()
            smp.finalize()
            with DynestyFile(smp.checkpoint_file, "r") as fp:
                ks = (
                    "ess pareto_k n_likelihood_evals n_tier0_evals "
                    "exact_verify_mode wall_time_s fallback_to_mode_a"
                )
                ok_a = all(k in fp.attrs for k in ks.split())
                self.assertTrue(np.isfinite(fp.attrs["log_evidence"]) and ok_a)
                rks = "mass1 mass2 mchirp delta ra".split()
                post = fp.read_raw_samples(rks, seed=1)
                self.assertTrue(
                    len(post["mass1"]) > 0 and np.all(np.isfinite(post["ra"]))
                )


if __name__ == "__main__":
    s = unittest.defaultTestLoader.loadTestsFromTestCase(TestGamesNext)
    simple_exit(unittest.TextTestRunner(verbosity=2).run(s))
