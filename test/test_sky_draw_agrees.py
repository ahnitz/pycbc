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
"""
Every way of drawing the sky has to describe the same sky.

The pregenerated map and the analytic draw propose differently and carry
different weights. Both are importance sampling the same posterior, so the
sky they reconstruct (proposals weighted by what they earn) has to be the
same one. This is
the test that says the proposal and its weight belong together; a draw
that placed samples well but weighted them wrongly would pass a test of
where the samples are and fail here.

Compares the normalized shape only: the two do not agree on the total,
which is a known issue in the map estimator's normalization rather than in
the draw.
"""

import copy
import unittest

import numpy
from utils import simple_exit

from pycbc.detector import Detector
from pycbc.distributions import CosAngle, JointDistribution, SinAngle, Uniform
from pycbc.inference import models
from pycbc.noise import noise_from_psd
from pycbc.psd import aLIGOZeroDetHighPower
from pycbc.waveform import get_td_waveform

TC = 1187008882.42
# the signal has to fit inside the segment: from 45 Hz this
# waveform runs 64 s, and a 32 s segment would hold a third of
# it while the template was charged for all of it
FLOW, SEGLEN, SRATE = 45.0, 128, 2048
IFOS = ["H1", "L1"]
# V1 is built too, but only the inert-case test uses it: the
# comparison between draws is a two-detector statement
EXTRA = ["V1"]
SKY = dict(ra=6.0062, dec=1.1195, polarization=0.3)
POINT = dict(distance=45.0, inclination=0.5)
VARIABLE = ["distance", "inclination", "tc", "ra", "dec"]
SEEDS, VSAMPLES = 6, 6000


class TestSkyDrawsAgree(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        hp, hc = get_td_waveform(
            approximant="TaylorF2",
            f_lower=FLOW,
            delta_t=1.0 / SRATE,
            mass1=1.4,
            mass2=1.35,
            distance=45.0,
            inclination=0.5,
            coa_phase=1.1,
        )
        hp.start_time += TC
        hc.start_time += TC
        psd = aLIGOZeroDetHighPower(int(SRATE * SEGLEN / 2) + 1, 1.0 / SEGLEN, FLOW)
        cls.data, cls.psds = {}, {}
        for n, ifo in enumerate(IFOS + EXTRA):
            noise = noise_from_psd(int(SEGLEN * SRATE), 1.0 / SRATE, psd, seed=11 + n)
            noise._epoch = TC - SEGLEN / 2
            sig = Detector(ifo).project_wave(
                hp, hc, SKY["ra"], SKY["dec"], SKY["polarization"]
            )
            cls.data[ifo] = noise.add_into(sig).to_frequencyseries()
            cls.psds[ifo] = psd
        cls.static = dict(
            mass1=1.4,
            mass2=1.35,
            f_lower=FLOW,
            approximant="TaylorF2",
            polarization=SKY["polarization"],
        )
        cls.fiducial = dict(mass1=1.4, tc=TC, **SKY)
        cls.drawn = {
            name: cls.sky(name, **kw)
            for name, kw in (
                ("map", {}),
                ("analytic", dict(marginalize_sky_analytic=True)),
            )
        }

    @classmethod
    def sky(cls, _name, **kwargs):
        """The sky one draw reconstructs: its points, weighted."""
        ra, sdec, wt = [], [], []
        for seed in range(SEEDS):
            numpy.random.seed(900 + seed)
            prior = JointDistribution(
                list(VARIABLE),
                SinAngle(inclination=None),
                Uniform(distance=(10, 400)),
                Uniform(tc=(TC - 0.1, TC + 0.1)),
                Uniform(ra=(0, 2 * numpy.pi)),
                CosAngle(dec=None),
            )
            model = models.RelativeTimeDom(
                list(VARIABLE),
                {i: copy.deepcopy(cls.data[i]) for i in IFOS},
                low_frequency_cutoff=dict.fromkeys(IFOS, FLOW),
                psds={i: cls.psds[i] for i in IFOS},
                static_params=cls.static,
                prior=prior,
                fiducial_params=cls.fiducial,
                epsilon=0.1,
                marginalize_phase=True,
                marginalize_vector_params="tc,ra,dec",
                marginalize_vector_samples=VSAMPLES,
                sample_rate=4096,
                **kwargs,
            )
            model.update(**POINT)
            # what a sample contributes to the marginalization is its own
            # likelihood times the correction its draw carries, and the
            # reconstruction path is where the model hands back the first
            # of those per sample rather than already summed
            model.reconstruct_vector = True
            try:
                like = numpy.asarray(model.loglr)
            finally:
                model.reconstruct_vector = False
            vp = model.marginalize_vector_params
            total = like + numpy.asarray(model.marginalize_vector_weights)
            live = numpy.isfinite(total)
            ra.append(numpy.mod(numpy.asarray(vp["ra"])[live], 2 * numpy.pi))
            sdec.append(numpy.sin(numpy.asarray(vp["dec"])[live]))
            w = numpy.exp(total[live] - total[live].max())
            wt.append(w / w.sum())
        return (numpy.concatenate(ra), numpy.concatenate(sdec), numpy.concatenate(wt))

    def moments(self, name):
        ra, sdec, w = self.drawn[name]
        s = w.sum()
        mra, msd = (ra * w).sum() / s, (sdec * w).sum() / s
        vra = (w * (ra - mra) ** 2).sum() / s
        vsd = (w * (sdec - msd) ** 2).sum() / s
        return mra, msd, numpy.sqrt(vra), numpy.sqrt(vsd)

    def test_the_analytic_draw_finds_the_map_draw_s_sky(self):
        """
        The two propose completely differently. If the weights are
        right they still describe one sky."""
        a = self.moments("map")
        b = self.moments("analytic")
        for k, what in enumerate(
            ("mean ra", "mean sin(dec)", "width in ra", "width in sin(dec)")
        ):
            self.assertLess(
                abs(a[k] - b[k]),
                0.25 * a[2 + (k % 2)],
                "%s: map gives %s, the analytic draw %s" % (what, a[k], b[k]),
            )

    def test_the_draws_are_actually_different(self):
        """
        Without this the test above would pass on a draw that quietly
        fell back to the map."""
        self.assertFalse(
            numpy.array_equal(
                self.drawn["map"][0][:50], self.drawn["analytic"][0][:50]
            ),
            "the analytic draw produced the same points as the map",
        )


suite = unittest.TestSuite()
suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestSkyDrawsAgree))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
