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

import io
import unittest

import numpy
from utils import parse_args_cpu_only, simple_exit

from pycbc import distributions, transforms
from pycbc.inference import models
from pycbc.inference.sampler import dynesty as dyn_samp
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
            ks, os = tr._inputs, tr._outputs
            mat = np.zeros((len(os), len(ks)))
            for j, k in enumerate(ks):
                h = eps * max(1.0, abs(pt[k]))
                fp = tr.transform({**pt, k: pt[k] + h})
                fm = tr.transform({**pt, k: pt[k] - h})
                mat[:, j] = [(fp[ok] - fm[ok]) / (2.0 * h) for ok in os]
            return float(np.linalg.det(mat))

        sp = {"spin1x": 0.2, "spin1y": -0.3, "spin1z": 0.4}
        tz = D.Trapezoid(x=(0, 4), **{"semimin-x": 1.0, "semimax-x": 3.0})
        gs = D.Gaussian(x=(-5, 5), x_mean=0.5, x_var=1.2)
        cases = [
            (TT(20.0), {"mass1": 3.2, "mass2": 1.4}, {"mass1": -1.0, "mass2": 1.4}),
            (MM(False), {"mass1": 18.0, "mass2": 9.0}, {"mass1": 0.0, "mass2": 5.0}),
            (MM(True), {"mass1": 22.0, "mass2": 9.0}, None),
            (SB("chi3", 0.9), sp, {"spin1x": 0.9, "spin1y": 0.5, "spin1z": 0.0}),
            (SB("tanh", 0.9), sp, {"spin1x": 0.9, "spin1y": 0.0, "spin1z": 0.0}),
            (PB("x", "z", D.Uniform(x=(1, 5))), {"x": 2.7}, {"x": 0.5}),
            (PB("x", "z", D.UniformPowerLaw(dim=3, x=(10, 100))), {"x": 42.0}, None),
            (PB("x", "z", D.CosAngle(x=(-1.2, 1.2))), {"x": 0.35}, None),
            (PB("x", "z", D.UniformLog10(x=(1, 100))), {"x": 15.0}, None),
            (PB("x", "z", tz), {"x": 2.2}, None),
            (PB("x", "z", gs), {"x": 0.9}, None),
        ]
        for tr, sc, bad in cases:
            self.assertIs(T.transforms[tr.name], type(tr))
            self.assertIs(T.transforms[tr.inverse.name], tr.inverse)
            inv = tr.inverse_transform(tr.transform(sc))
            self.assertTrue(all(isinstance(inv[k], float) for k in sc))
            self.assertLess(max(abs(inv[k] - v) for k, v in sc.items()), 1e-12)
            arr = {k: np.array([v, v * 0.95]) for k, v in sc.items()}
            fa = FieldArray.from_arrays(list(arr.values()), names=list(arr.keys()))
            for box in (arr, fa):
                rec = tr.inverse_transform(tr.transform(box))
                err = max(np.max(np.abs(rec[k] - arr[k])) for k in arr)
                self.assertLess(err, 1e-12)
            self.assertIsInstance(tr.jacobian(arr), np.ndarray)
            if bad is not None:
                self.assertTrue(all(np.isnan(tr.transform(bad)[k]) for k in tr.outputs))
            jf, ji = tr.jacobian(sc), tr.inverse_jacobian(tr.transform(sc))
            dfd = fd_det(tr, sc) * (2.0 if getattr(tr, "mirror", False) else 1.0)
            self.assertLess(abs(jf - dfd) / abs(dfd), 1e-9)
            self.assertLess(abs(jf * ji - 1.0), 1e-12)
        for c, kw in [(TT, {"f_lower": 0}), (MM, {"mirror": "x"}), (SB, {"rmax": 0})]:
            self.assertRaises(ValueError, c, **kw)
        self.assertRaises(ValueError, SB, radial_mode="x")
        zs = np.linspace(-2.5, 2.5, 9)
        for pr, _, _ in cases[5:]:
            xs = pr.inverse_transform({"z": zs})["x"]
            ij = np.abs(pr.inverse_jacobian({"z": zs}))
            lp = np.asarray(pr._dist.logpdf(x=xs)) + np.log(ij)
            err = lp + 0.5 * zs * zs + 0.5 * np.log(2 * np.pi)
            self.assertLess(np.max(np.abs(err)), 1e-10)
        # Mirror symmetry/measure, JointDistribution, config + sampler integration
        tr, tr0 = MM(True), MM(False)
        jm = abs(tr.inverse_jacobian({"mchirp": 15.0, "delta": -0.3}))
        jp = abs(tr.inverse_jacobian({"mchirp": 15.0, "delta": 0.3}))
        self.assertAlmostEqual(jm, jp, places=12)
        mc, de = np.linspace(10.0625, 19.9375, 80), np.linspace(-0.49375, 0.49375, 80)
        mg, dg = np.meshgrid(mc, de, indexing="ij")
        mh, dh = np.meshgrid(mc, de[de > 0.0], indexing="ij")
        v1 = np.sum(np.abs(tr.inverse_jacobian({"mchirp": mg, "delta": dg})))
        v0 = np.sum(np.abs(tr0.inverse_jacobian({"mchirp": mh, "delta": dh})))
        self.assertLess(abs(v1 / v0 - 1.0), 1e-12)
        jd = D.JointDistribution(["x", "y"], D.Uniform(x=(1, 3)), D.Uniform(y=(0, 2)))
        self.assertAlmostEqual(PB("y", "zy", jd).transform({"y": 1})["zy"], 0.0)

        def cp_parse(txt):
            cp = WorkflowConfigParser()
            cp.read_file(io.StringIO(txt))
            return cp

        c0 = """[prior-x]\nname=uniform_log10\nmin-x=1\nmax-x=100
[t-z]\nname=prior_probit\ninputvar=x\noutputvar=z
[t-y]\nname=probit_to_prior\ninputvar=z\noutputvar=y\nprior_type=uniform
min-y=2\nmax-y=6"""
        t1 = T.read_transforms_from_config(cp_parse(c0), "t")[0]
        rec = t1.inverse_transform(t1.transform({"x": 10}))["x"]
        self.assertLess(abs(rec - 10), 1e-12)
        cb = "[t-z]\nname=prior_probit\ninputvar=x\noutputvar=z\nmin-x=1\n"
        self.assertRaises(ValueError, T.read_transforms_from_config, cp_parse(cb), "t")
        b = (("m1", 5, 40), ("m2", 5, 40), ("sx", -1, 1), ("sy", -1, 1), ("sz", -1, 1))
        pr = "".join(
            f"[prior-{k}]\nname=uniform\nmin-{k}={a}\nmax-{k}={v}\n" for k, a, v in b
        )
        c1 = f"""[model]\nname=test_normal\n[variable_params]\nm1=\nm2=\nsx=\nsy=\nsz=
{pr}[sampling_params]\nm1,m2=tau0,tau3\nsx,sy,sz=u,mu,phi
[sampling_transforms-tau0+tau3]\nname=mass1_mass2_to_tau0_tau3
f_lower=20\nmass1_param=m1\nmass2_param=m2
[sampling_transforms-u+mu+phi]\nname=cartesian_spin_to_spherical_ball
x=sx\ny=sy\nz=sz\nradial=u\npolar=mu\nazimuthal=phi\nrmax=1.8"""
        m1 = models.read_from_config(cp_parse(c1))
        r = m1.prior_rvs(size=1)
        pt = {k: float(r[k][0]) for k in m1.sampling_params}
        m1.update(**pt)
        self.assertTrue(np.isfinite(m1.logposterior))
        jex = T.compute_jacobian(pt, m1.sampling_transforms.sampling_transforms, True)
        lj = float(np.log(abs(jex)))
        self.assertAlmostEqual(m1.current_stats["logjacobian"], lj, places=12)
        c2 = """[model]\nname=test_normal\n[variable_params]\nz=
[prior-z]\nname=gaussian\nmin-z=-6\nmax-z=6\nz_mean=0\nz_var=1
[waveform_transforms-x]\nname=probit_to_prior\ninputvar=z\noutputvar=x
prior_type=uniform\nmin-x=10\nmax-x=30"""
        m2 = models.read_from_config(cp_parse(c2))
        kw = {"extra_kwds": {}, "internal_kwds": {}, "run_kwds": {"maxcall": 15}}
        dyn_samp.DynestySampler(m2, nlive=8, **kw).run()
        u_t = np.array([0.2, 0.7])
        x_tr = m2.waveform_transforms[0].transform(m2.prior_distribution.cdfinv(z=u_t))
        self.assertLess(np.max(np.abs(x_tr["x"] - (10.0 + 20.0 * u_t))), 1e-6)


suite = unittest.TestSuite()
suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestTransforms))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
