# Copyright (C) 2026  Alex Nitz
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
"""Unit tests for zero-setup composite GL distance and spectral phase."""

import math
import time
import unittest

import lal
import lalsimulation as ls
import numpy as np
from scipy.integrate import quad
from scipy.special import i0e, logsumexp
from utils import simple_exit

from pycbc.distributions import (
    JointDistribution,
    Uniform,
    UniformPowerLaw,
    UniformRadius,
)
from pycbc.inference.models.marg_fast import (
    make_distance_marg_quadrature,
    marginalize_distance_gl,
    marginalize_phase_distance_fft,
    marginalize_phase_fft,
    phase_grid_from_16pt,
    phase_grid_from_harmonics,
)
from pycbc.inference.models.tools import DistMarg, marginalize_likelihood


def _exact_distance_quad(sh, hh, dref, dmin, dmax, log_pdf, phase=False):
    """High-precision scipy.integrate.quad reference for distance marginalization."""
    sh_u = (abs(sh) if phase else float(np.real(sh))) * dref
    hh_u = float(hh) * dref * dref
    if hh_u <= 0.0:
        return 0.0

    def log_integrand(d):
        u = 1.0 / d
        if phase:
            x = abs(sh_u) * u
            ll = x + math.log(float(i0e(x))) - 0.5 * hh_u * u * u
        else:
            ll = sh_u * u - 0.5 * hh_u * u * u
        return ll + float(log_pdf(d))

    sig_u = 1.0 / math.sqrt(hh_u)
    uhat = np.clip(sh_u / hh_u, 1.0 / dmax, 1.0 / dmin)
    pts = [1.0 / min(1.0 / dmin, uhat + k * sig_u) for k in (0, 2, 5, 10)] + [
        1.0 / max(1.0 / dmax, uhat - k * sig_u) for k in (2, 5, 10)
    ]
    pts = sorted({p for p in pts if dmin < p < dmax})
    grid = np.geomspace(dmin, dmax, 2000)
    if pts:
        grid = np.sort(np.concatenate([grid, pts]))
    shift = max(log_integrand(float(d)) for d in grid)
    val, _ = quad(
        lambda d: math.exp(log_integrand(d) - shift),
        dmin,
        dmax,
        points=pts,
        epsabs=1e-13,
        epsrel=1e-12,
        limit=200,
    )
    return shift + math.log(val)


class TestDistanceQuadrature(unittest.TestCase):
    DMIN = 10.0
    DMAX = 4000.0

    def _priors(self):
        dmin, dmax = self.DMIN, self.DMAX

        def lpdf_vol(d):
            return math.log(3.0) + 2.0 * math.log(d) - math.log(dmax**3 - dmin**3)

        def lpdf_unif(_d):
            return -math.log(dmax - dmin)

        def lpdf_pow5(d):
            return math.log(5.0) + 4.0 * math.log(d) - math.log(dmax**5 - dmin**5)

        return [
            ("uniform_radius", UniformRadius(distance=(dmin, dmax)), lpdf_vol),
            ("uniform", Uniform(distance=(dmin, dmax)), lpdf_unif),
            (
                "power_law_dim5",
                UniformPowerLaw(dim=5, distance=(dmin, dmax)),
                lpdf_pow5,
            ),
        ]

    def test_accuracy_across_snr_and_boundaries(self):
        """Composite GL agrees to < 4e-4 nats with scipy.integrate.quad."""
        dref = 1.0
        dtrues = [10.0, 11.0, 50.0, 300.0, 2000.0, 3700.0, 4000.0]
        snrs = [-2.0, -0.5, 0.0, 2.0, 5.0, 8.0, 15.0, 30.0, 100.0]

        for name, prior, lpdf_scalar in self._priors():
            worst = 0.0
            for phase in (False, True):
                sh_list, hh_list, refs = [], [], []
                for dtrue in dtrues:
                    for snr in snrs:
                        if phase and snr < 0.0:
                            continue
                        hh = (max(abs(snr), 5.0) * dtrue) ** 2
                        sh = snr * math.sqrt(hh)
                        if phase:
                            sh = sh * np.exp(0.4j)
                        sh_list.append(sh)
                        hh_list.append(hh)
                        refs.append(
                            _exact_distance_quad(
                                sh,
                                hh,
                                dref,
                                self.DMIN,
                                self.DMAX,
                                lpdf_scalar,
                                phase=phase,
                            )
                        )
                got = marginalize_distance_gl(
                    np.array(sh_list),
                    np.array(hh_list),
                    dref=dref,
                    dist_prior=prior,
                    phase=phase,
                )
                err = float(np.max(np.abs(got - np.array(refs))))
                worst = max(worst, err)
            self.assertLess(
                worst,
                4e-4,
                f"prior={name} worst error {worst:.3e} nats >= 4e-4",
            )

    def test_tabulated_and_callable_priors(self):
        """Works with tabulated (dist_locs, dist_density) and callable logpdf."""
        locs = np.linspace(self.DMIN, self.DMAX, 10000)
        prior = UniformRadius(distance=(self.DMIN, self.DMAX))
        dens = prior.pdf(distance=locs)

        sh = np.array([1500.0, 6000.0, 30000.0])
        hh = np.array([10000.0, 100000.0, 900000.0])

        ref = marginalize_distance_gl(sh, hh, dref=1.0, dist_prior=prior, phase=False)
        got_tab = marginalize_distance_gl(
            sh, hh, dref=1.0, dist_locs=locs, dist_density=dens, phase=False
        )
        got_fn = marginalize_distance_gl(
            sh,
            hh,
            dref=1.0,
            dmin=self.DMIN,
            dmax=self.DMAX,
            dist_prior=lambda d: prior.logpdf(distance=d),
            phase=False,
        )
        self.assertLess(float(np.max(np.abs(got_tab - ref))), 4e-4)
        self.assertLess(float(np.max(np.abs(got_fn - ref))), 1e-12)

    def test_scalar_zero_hh_and_zero_setup(self):
        """Scalar return types, hh=0 handling, and zero-setup DistMarg wiring."""
        prior = UniformRadius(distance=(self.DMIN, self.DMAX))
        mass_prior = Uniform(mass1=(10.0, 50.0))
        t0 = time.perf_counter()
        quad_fn = make_distance_marg_quadrature(dref=1.0, dist_prior=prior, phase=True)
        setup_s = time.perf_counter() - t0
        self.assertLess(setup_s, 0.05)

        one = quad_fn(3000.0, 10000.0)
        self.assertIsInstance(one, float)
        self.assertEqual(quad_fn(0.0, 0.0), 0.0)

        for mode in (False, "composite_gl"):
            dm = DistMarg()
            vparams, _ = dm.setup_marginalization(
                ["mass1", "distance"],
                marginalize_distance=True,
                marginalize_distance_interpolator=mode,
                marginalize_phase=True,
                prior=JointDistribution(["mass1", "distance"], mass_prior, prior),
                static_params={},
            )
            self.assertEqual(vparams, ["mass1"])
            self.assertIsNotNone(dm.distance_interpolator)
            vec_sh = np.array([3000.0 + 100.0j, 3100.0 - 50.0j])
            vec_hh = np.array([10000.0, 10500.0])
            res = marginalize_likelihood(
                vec_sh,
                vec_hh,
                phase=True,
                distance=dm.distance_marginalization,
                interpolator=dm.distance_interpolator,
            )
            self.assertTrue(np.isfinite(res))


class TestPhaseFFT(unittest.TestCase):
    def test_fixed_distance_spectral_accuracy(self):
        """16-pt -> zero-padded irfft matches 16,384-pt reference to < 1e-10 nats."""
        rng = np.random.default_rng(17)
        n_ref = 16384
        phis = 2.0 * math.pi * np.arange(n_ref) / n_ref
        phis16 = 2.0 * math.pi * np.arange(16) / 16

        for snr in (8.0, 15.0, 30.0, 60.0, 100.0):
            c_n = (rng.normal(size=(8, 5)) + 1j * rng.normal(size=(8, 5))) * (
                snr * np.array([0.1, 0.2, 1.0, 0.15, 0.05])
            )
            q_pos = (rng.normal(size=(8, 5)) + 1j * rng.normal(size=(8, 5))) * (
                snr * snr * np.array([0.0, 0.05, 0.02, 0.005, 0.002])
            )
            q_pos[:, 0] = (snr * snr) * rng.uniform(0.9, 1.3, size=8)
            q_n = np.concatenate([np.conj(q_pos[:, 4:0:-1]), q_pos], axis=1)

            # Also verify 16-pt refinement matches direct harmonic expansion
            sh16 = np.real(
                sum(c_n[:, n : n + 1] * np.exp(-1j * n * phis16) for n in range(5))
            )
            hh16 = np.real(
                sum(
                    q_n[:, k : k + 1] * np.exp(-1j * n * phis16)
                    for k, n in enumerate(range(-4, 5))
                )
            )
            sh_g1, hh_g1, n_phi = phase_grid_from_harmonics(c_n, q_n)
            sh_g2, hh_g2, _ = phase_grid_from_16pt(sh16, hh16, n_phi=n_phi)
            self.assertLess(float(np.max(np.abs(sh_g1 - sh_g2))), 1e-11)
            self.assertLess(float(np.max(np.abs(hh_g1 - hh_g2))), 1e-10)

            got = marginalize_phase_fft(c_n, q_n, distance=1.0, dref=1.0)
            for idx in range(8):
                sh_ref = np.real(
                    sum(c_n[idx, n] * np.exp(-1j * n * phis) for n in range(5))
                )
                hh_ref = np.real(
                    sum(
                        q_n[idx, k] * np.exp(-1j * n * phis)
                        for k, n in enumerate(range(-4, 5))
                    )
                )
                ll_ref = sh_ref - 0.5 * hh_ref
                ref = float(logsumexp(ll_ref) - math.log(n_ref))
                self.assertLess(
                    abs(got[idx] - ref),
                    1e-10,
                    f"snr={snr} idx={idx}: diff={abs(got[idx] - ref):.3e}",
                )

    def test_xphm_precessing_phase_and_distance_marginalization(self):
        """Combined (phi_0, d_L) matches 16,384-pt phi_0 x quad d_L on IMRPhenomXPHM."""
        m1_kg = 35.0 * lal.MSUN_SI
        m2_kg = 15.0 * lal.MSUN_SI
        f_min, f_max, df, f_ref = 20.0, 1024.0, 0.5, 20.0
        d0_mpc = 1.0
        dist_m = d0_mpc * 1e6 * lal.PC_SI
        s1 = (0.65, 0.25, 0.35)
        s2 = (-0.45, 0.40, -0.25)
        theta_jn = 0.95
        f_ant = 0.42 - 0.31j

        hlms_head = ls.SimIMRPhenomXPHMModes(
            m1_kg, m2_kg, *s1, *s2, df, f_min, f_max, f_ref, 0.0, dist_m, 0.0, None
        )
        modes = {}
        node = hlms_head
        while node is not None:
            modes[(node.l, node.m)] = node.mode.data.data.copy()
            node = node.next

        n_two = len(next(iter(modes.values())))
        mid = n_two // 2
        n_pos = mid + 1
        by_harm = {n: np.zeros(n_pos, dtype=np.complex128) for n in range(-4, 5)}
        for (ell, m), arr in modes.items():
            glm = lal.SpinWeightedSphericalHarmonic(theta_jn, 0.0, -2, ell, m).real
            h_pos = arr[mid:]
            h_neg_conj = np.conj(arr[mid::-1])
            by_harm[-m] += 0.5 * f_ant * glm * h_pos
            by_harm[m] += 0.5 * np.conj(f_ant) * glm * h_neg_conj

        phi_true = 0.85
        h_true_1mpc = sum(by_harm[n] * np.exp(-1j * n * phi_true) for n in range(-4, 5))
        norm_1mpc = math.sqrt(4.0 * df * float(np.sum(np.abs(h_true_1mpc) ** 2)))

        dmin, dmax = 50.0, 4000.0
        prior = UniformRadius(distance=(dmin, dmax))

        def lpdf_scalar(d):
            return math.log(3.0) + 2.0 * math.log(d) - math.log(dmax**3 - dmin**3)

        q_base = np.zeros(17, dtype=np.complex128)
        for n in range(-4, 5):
            for np_ in range(-4, 5):
                overlap = 4.0 * df * np.vdot(by_harm[n], by_harm[np_])
                q_base[(np_ - n) + 8] += overlap

        rng = np.random.default_rng(99)
        noise_unit = rng.normal(size=n_pos) + 1j * rng.normal(size=n_pos)
        noise_unit /= math.sqrt(4.0 * df * float(np.sum(np.abs(noise_unit) ** 2)))

        for snr in (8.0, 15.0, 30.0, 60.0, 100.0):
            d_true_mpc = 400.0
            psd = (norm_1mpc / (snr * d_true_mpc)) ** 2
            data = h_true_1mpc / d_true_mpc + math.sqrt(psd) * noise_unit

            z = {n: 4.0 * df * np.vdot(data, by_harm[n]) / psd for n in range(-4, 5)}
            c_n = np.zeros((1, 5), dtype=np.complex128)
            c_n[0, 0] = z[0]
            for n in range(1, 5):
                c_n[0, n] = z[n] + np.conj(z[-n])

            q_n = (q_base / psd)[None, :]

            got = float(
                marginalize_phase_distance_fft(c_n, q_n, dref=d0_mpc, dist_prior=prior)[
                    0
                ]
            )

            n_ref = 16384
            phis = 2.0 * math.pi * np.arange(n_ref) / n_ref
            sh_ref = np.real(sum(c_n[0, n] * np.exp(-1j * n * phis) for n in range(5)))
            hh_ref = np.real(
                sum(
                    q_n[0, idx] * np.exp(-1j * k * phis)
                    for idx, k in enumerate(range(-8, 9))
                )
            )
            u_hat = np.clip(sh_ref / hh_ref, 1.0 / dmax, 1.0 / dmin)
            ll_peak = sh_ref * u_hat - 0.5 * hh_ref * u_hat * u_hat
            active = np.flatnonzero(ll_peak >= ll_peak.max() - 40.0)
            quad_vals = np.array(
                [
                    _exact_distance_quad(
                        sh_ref[idx],
                        hh_ref[idx],
                        d0_mpc,
                        dmin,
                        dmax,
                        lpdf_scalar,
                        phase=False,
                    )
                    for idx in active
                ]
            )
            ref = float(logsumexp(quad_vals) - math.log(n_ref))

            err = abs(got - ref)
            self.assertLess(
                err,
                1e-3,
                f"XPHM snr={snr}: got={got:.6f}, ref={ref:.6f}, err={err:.3e}",
            )


suite = unittest.TestSuite()
for cls in (TestDistanceQuadrature, TestPhaseFFT):
    suite.addTest(unittest.TestLoader().loadTestsFromTestCase(cls))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
