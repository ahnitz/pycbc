# Copyright (C) 2017 Christopher M. Biwer
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation; either version 3 of the License, or (at your
# option) any later version.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
# Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.

import unittest
import warnings

import numpy
from utils import parse_args_cpu_only, simple_exit

from pycbc import distributions, transforms
from pycbc.inference import models, sampler
from pycbc.io.record import FieldArray
from pycbc.workflow import WorkflowConfigParser

# list of transforms without an inverse function and to ignore
IGNORE = [t.name for t in transforms.common_cbc_transforms if t.inverse is None]

# ranges to draw random numbers for each parameter
RANGES = {
    "mass1": (1.0, 100.0),
    "mass2": (1.0, 100.0),
    "mchirp": (1.0, 20.0),
    "q": (1.0, 10.0),
    "spin1_a": (0.0, 1.0),
    "spin1_polar": (0, numpy.pi),
    "spin1_azimuthal": (0.0, 2 * numpy.pi),
    "spin2_a": (0.0, 1.0),
    "spin2_polar": (0, numpy.pi),
    "spin2_azimuthal": (0.0, 2 * numpy.pi),
    "chi_eff": (-1.0, 1.0),
    "chi_a": (0.0, 1.0),
    "chi_p": (0.0, 1.0),
    "phi_s": (0.0, 2 * numpy.pi),
    "phi_a": (0.0, 2 * numpy.pi),
    "xi1": (0.0, 1.0),
    "xi2": (0.0, 1.0),
    "chirp_distance": (2.0, 10.0),
    "tc": (1126259462.43, 1526259462.43),
    "ra": (0.0, 2 * numpy.pi),
    "dec": (-numpy.pi / 2, numpy.pi / 2),
    "eclipticlongitude": (0.0, 2 * numpy.pi),
    "eclipticlatitude": (-numpy.pi / 2, numpy.pi / 2),
    "polarization": (0.0, 2 * numpy.pi),
}

# tests only need to happen on the CPU
parse_args_cpu_only("Transforms")


class TestTransforms(unittest.TestCase):
    def setUp(self):
        # set random seed
        numpy.random.seed(1024)

    def test_inverse(self):
        # set threshold how similar values must be
        threshold = 0.001

        # loop over forward CBC transforms
        for trans in transforms.common_cbc_forward_transforms:
            # check if inverse exists
            if trans.name in IGNORE:
                continue
            if trans.name == "spherical_to_cartesian":
                # spherical to cartesian requires the cartesian and spherical
                # parameter names to be specified, which we can get from
                # the inputs and outputs
                inv = trans.inverse(*trans._outputs + trans._inputs)
            else:
                inv = trans.inverse()

            # generate some random points
            in_map = {p: numpy.random.uniform(*RANGES[p]) for p in trans.inputs}

            # transforms to and back from inverse transform
            intermediate_map = trans.transform(in_map)
            out_map = inv.transform(intermediate_map)

            # check that input equals outputs to some threshold
            in_arr = numpy.array([in_map[p] for p in trans.inputs])
            out_arr = numpy.array([out_map[p] for p in trans.inputs])
            if not numpy.all(1.0 - in_arr / out_arr < threshold):
                raise ValueError(f"Transform {trans.name} does not map back to itself.")

    def test_logit_arrays(self):
        """
        Checks that the Logit transform and its jacobian take arrays.

        ``jacobian`` used to raise on an array with everything in bounds: its
        array branch only caught the out-of-bounds case, and the scalar branch
        it fell through to could not evaluate an array of booleans.
        """
        trans = transforms.Logit("x", "logitx", domain=(0.0, 1.0))
        values = numpy.linspace(0.01, 0.99, 5)
        for name in ("transform", "jacobian"):
            func = getattr(trans, name)
            array = numpy.atleast_1d(
                numpy.asarray(
                    func({"x": values})["logitx"]
                    if name == "transform"
                    else func({"x": values})
                )
            )
            self.assertEqual(array.shape, values.shape)
            for i, value in enumerate(values):
                one = (
                    func({"x": value})["logitx"]
                    if name == "transform"
                    else func({"x": value})
                )
                self.assertEqual(array[i], one)
        for bad in ({"x": numpy.array([0.5, 1.5])}, {"x": 1.5}):
            self.assertRaises(ValueError, trans.transform, bad)
            self.assertRaises(ValueError, trans.jacobian, bad)

    def test_bijective_transforms_and_jacobians(self):
        T, D, np = transforms, distributions, numpy
        TT, MM = T.Mass1Mass2ToTau0Tau3, T.Mass1Mass2ToMchirpDelta
        SB, PB = T.CartesianSpinToSphericalBall, T.PriorProbit

        def fd_det(tr, pt, eps=1e-6):
            mat = []
            for k in tr._inputs:
                h = eps * max(1.0, abs(pt[k]))
                fp = tr.transform({**pt, k: pt[k] + h})
                fm = tr.transform({**pt, k: pt[k] - h})
                mat.append([(fp[o] - fm[o]) / (2.0 * h) for o in tr._outputs])
            return float(np.linalg.det(np.transpose(mat)))

        sp = {"spin1x": 0.2, "spin1y": -0.3, "spin1z": 0.4}
        tz = D.Trapezoid(x=(0, 4), **{"semimin-x": 1.0, "semimax-x": 3.0})
        gs = D.Gaussian(x=(-5, 5), x_mean=0.5, x_var=1.2)
        cases = [
            (TT(20.0), {"mass1": 3.2, "mass2": 1.4}, {"mass1": -1.0, "mass2": 1.4}),
            (MM(False), {"mass1": 18.0, "mass2": 9.0}, {"mass1": 0.0, "mass2": 5.0}),
            (MM(True), {"mass1": 22.0, "mass2": 9.0}, None),
            (SB("chi3", 0.9), sp, {"spin1x": 0.9, "spin1y": 0.5, "spin1z": 0.0}),
            (SB("linear", 0.9), sp, {"spin1x": 0.9, "spin1y": 0.5, "spin1z": 0.0}),
            (SB("tanh", 0.9), sp, {"spin1x": 0.9, "spin1y": 0.0, "spin1z": 0.0}),
            (PB("x", "z", D.Uniform(x=(1, 5))), {"x": 2.7}, {"x": 0.5}),
            (PB("x", "z", D.UniformPowerLaw(dim=3, x=(10, 100))), {"x": 42.0}, None),
            (PB("x", "z", D.CosAngle(x=(-1.2, 1.2))), {"x": 0.35}, None),
            (PB("x", "z", D.UniformLog10(x=(1, 100))), {"x": 15.0}, None),
            (PB("x", "z", tz), {"x": 2.2}, None),
            (PB("x", "z", gs), {"x": 0.9}, None),
        ]
        ts = T.transforms
        for tr, sc, bad in cases:
            self.assertEqual((ts[tr.name], ts[tr.inverse.name]), (type(tr), tr.inverse))
            inv = tr.inverse_transform(tr.transform(sc))
            ok = all(isinstance(inv[k], float) for k in sc)
            self.assertTrue(ok and max(abs(inv[k] - v) for k, v in sc.items()) < 1e-12)
            arr = {k: np.array([v, v * 0.95]) for k, v in sc.items()}
            for box in (arr, FieldArray.from_arrays([*arr.values()], names=[*arr])):
                rec = tr.inverse_transform(tr.transform(box))
                self.assertTrue(max(abs(rec[k] - arr[k]).max() for k in arr) < 1e-12)
            self.assertIsInstance(tr.jacobian(arr), np.ndarray)
            if bad is not None:
                self.assertTrue(all(np.isnan(tr.transform(bad)[k]) for k in tr.outputs))
            jf, ji = tr.jacobian(sc), tr.inverse_jacobian(tr.transform(sc))
            dfd = fd_det(tr, sc) * (2.0 if getattr(tr, "mirror", False) else 1.0)
            d = abs(jf - dfd)
            self.assertTrue(d < 1e-9 * abs(dfd) and abs(jf * ji - 1) < 1e-12)
        for c, k in [(TT, {"f_lower": 0}), (MM, {"mirror": "x"}), (SB, {"rmax": 0})]:
            self.assertRaises(ValueError, c, **k)
        self.assertRaises(ValueError, SB, radial_mode="x")
        zs = np.linspace(-2.5, 2.5, 9)
        l2p = 0.5 * (zs * zs + np.log(2 * np.pi))
        for pr, _, _ in cases[6:]:
            xs = pr.inverse_transform({"z": zs})["x"]
            ij = np.abs(pr.inverse_jacobian({"z": zs}))
            err = np.asarray(pr._dist.logpdf(x=xs)) + np.log(ij) + l2p
            self.assertLess(np.max(np.abs(err)), 1e-10)
        for sb in (SB("chi3", 0.9), SB("linear", 0.9), SB("tanh", 0.9)):
            for ph in (-0.1, 2.0 * np.pi):
                b = {"spin1_u": 0.3, "spin1_costheta": 0.2, "spin1_phi": ph}
                bad = all(np.isnan(sb.inverse_transform(b)[k]) for k in sb.inputs)
                self.assertTrue(bad and np.isnan(sb.inverse_jacobian(b)))
        v3 = np.array([[0.1, 0.4, 0.8], [-0.5, 0.1, 0.7], [0.2, 2.1, 5.0]])
        ps = dict(zip((sbl := SB("linear", 0.9))._ko, v3, strict=True))
        c2 = sum(sbl.inverse_transform(ps)[k] ** 2 for k in sbl._ki)
        self.assertLess(np.ptp(np.abs(sbl.inverse_jacobian(ps)) / c2), 1e-12)
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always", RuntimeWarning)
            ok = np.isnan(cases[6][0].inverse_transform({"z": 50.0})["x"])
            ok = ok and np.isnan(cases[6][0].inverse_jacobian({"z": -50.0}))
            self.assertTrue(ok and not [w for w in ws if w.category is RuntimeWarning])
        tr, tr0, pm = MM(True), MM(False), {"mchirp": 15.0, "delta": 0.3}
        jm = abs(tr.inverse_jacobian({**pm, "delta": -0.3}))
        self.assertAlmostEqual(abs(tr.inverse_jacobian(pm)), jm, places=12)
        mc = np.linspace(10.0625, 19.9375, 40)[:, None]
        de = np.linspace(-0.49375, 0.49375, 40)
        v1 = np.sum(np.abs(tr.inverse_jacobian({"mchirp": mc, "delta": de})))
        v0 = np.sum(np.abs(tr0.inverse_jacobian({"mchirp": mc, "delta": de[de > 0]})))
        self.assertLess(abs(v1 / v0 - 1.0), 1e-12)
        jd = D.JointDistribution(["x", "y"], D.Uniform(x=(1, 3)), D.Uniform(y=(0, 2)))
        self.assertAlmostEqual(PB("y", "zy", jd).transform({"y": 1})["zy"], 0.0)

        def cp_p(t, h=True):
            c = WorkflowConfigParser()
            s = ("[model]; name=test_normal; [variable_params]; " if h else "") + t
            c.read_string(s.replace("; ", "\n"))
            return c

        c0 = "[prior-x]; name=uniform_log10; min-x=1; max-x=100; [t-z]; "
        c0 += "name=prior_probit; inputvar=x; outputvar=z"
        t1 = (rt := T.read_transforms_from_config)(cp_p(c0, False), "t")[0]
        rec = t1.inverse_transform(t1.transform({"x": 10}))["x"]
        self.assertLess(abs(rec - 10), 1e-12)
        cb = "[t-z]; name=prior_probit; inputvar=x; outputvar=z; min-x=1"
        self.assertRaises(ValueError, rt, cp_p(cb, False), "t")
        p = "[prior-{0}]; name=uniform; min-{0}={1}; max-{0}={2}; "
        ks = "mass1 mass2 spin1x spin1y spin1z".split()
        pr = "".join(p.format(k, *(k[0] == "m" and (5, 40) or (-1, 1))) for k in ks)
        c1 = "; ".join(f"{k}=" for k in ks) + f"; {pr}[sampling_params]; "
        c1 += "mass1,mass2=tau0,tau3; spin1x,spin1y,spin1z=spin1_u,"
        c1 += "spin1_costheta,spin1_phi; [sampling_transforms-tau0+tau3]; name="
        c1 += "mass1_mass2_to_tau0_tau3; [sampling_transforms-spin1_u+"
        c1 += "spin1_costheta+spin1_phi]; name=cartesian_spin_to_spherical_ball; "
        c1 += "rmax=1.8"
        m1 = models.read_from_config(cp_p(c1))
        st = m1.sampling_transforms.sampling_transforms
        pt = T.apply_transforms({"mass1": 20.0, "mass2": 15.0, **sp}, st)
        m1.update(**(pt := {k: pt[k] for k in m1.sampling_params}))
        j = T.compute_jacobian(pt, st, True)
        self.assertTrue(np.isfinite(m1.logposterior))
        self.assertAlmostEqual(m1.current_stats["logjacobian"], np.log(abs(j)), 12)
        c2 = "z=; [prior-z]; name=gaussian; min-z=-6; max-z=6; z_mean=0; "
        c2 += "z_var=1; [waveform_transforms-x]; name=probit_to_prior; "
        c2 += "inputvar=z; outputvar=x; min-x=10; max-x=30"
        m2 = models.read_from_config(cp_p(c2))
        kw = dict(extra_kwds={}, internal_kwds={}, maxcall=15)
        sampler.samplers["dynesty"](m2, 8, **kw).run()
        u_t = np.array([0.2, 0.7])
        x_tr = m2.waveform_transforms[0].transform(m2.prior_distribution.cdfinv(z=u_t))
        self.assertLess(np.max(np.abs(x_tr["x"] - (10.0 + 20.0 * u_t))), 1e-6)

        alm = T.SphericalSpinToAlignedLogMag(rmax=0.05)
        self.assertEqual(alm.independent_uniform_bounds, {"spin1_t": (0.0, 1.0)})
        rng_s = np.random.default_rng(13)
        a_v = rng_s.uniform(1e-4, 0.049, 256)
        p_v = np.arccos(rng_s.uniform(-0.98, 0.98, 256))
        zt = alm.transform({"spin1_a": a_v, "spin1_polar": p_v})
        rec = alm.inverse_transform(zt)
        self.assertLess(np.max(np.abs(rec["spin1_a"] - a_v)), 1e-12)
        self.assertLess(np.max(np.abs(rec["spin1_polar"] - p_v)), 1e-12)
        jf = alm.jacobian({"spin1_a": a_v, "spin1_polar": p_v})
        ji = alm.inverse_jacobian(zt)
        self.assertLess(np.max(np.abs(jf * ji - 1.0)), 1e-11)
        eps = 1e-7
        z0, t0 = zt["spin1_z"][0], zt["spin1_t"][0]
        ap = alm.inverse_transform({"spin1_z": z0 + eps, "spin1_t": t0})
        am = alm.inverse_transform({"spin1_z": z0 - eps, "spin1_t": t0})
        bp = alm.inverse_transform({"spin1_z": z0, "spin1_t": t0 + eps})
        bm = alm.inverse_transform({"spin1_z": z0, "spin1_t": t0 - eps})
        fd = (
            ((ap["spin1_a"] - am["spin1_a"]) * (bp["spin1_polar"] - bm["spin1_polar"]))
            - (
                (bp["spin1_a"] - bm["spin1_a"])
                * (ap["spin1_polar"] - am["spin1_polar"])
            )
        ) / (4.0 * eps * eps)
        self.assertLess(abs(abs(ji[0]) - abs(fd)), 1e-6)
        a_pr = rng_s.uniform(1e-5, 0.05, 8192)
        p_pr = np.arccos(rng_s.uniform(-1.0, 1.0, 8192))
        zt_pr = alm.transform({"spin1_a": a_pr, "spin1_polar": p_pr})
        self.assertLess(abs(float(np.mean(zt_pr["spin1_t"])) - 0.5), 0.02)
        self.assertLess(
            abs(float(np.corrcoef(zt_pr["spin1_z"], zt_pr["spin1_t"])[0, 1])), 0.04
        )
        lp_inv = np.log(np.sin(p_pr) / (2.0 * 0.05)) + np.log(
            np.abs(alm.inverse_jacobian(zt_pr))
        )
        lp_exp = np.log(np.log(0.05 / np.abs(zt_pr["spin1_z"])) / (2.0 * 0.05))
        self.assertLess(np.max(np.abs(lp_inv - lp_exp)), 1e-11)


suite = unittest.TestSuite()
suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestTransforms))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
