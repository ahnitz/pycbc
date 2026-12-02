# Copyright (C) 2026 Alex Nitz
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
"""Unit tests for hierarchical ratio/FIR matched filtering and follow-up."""

import os
import tempfile
import unittest

import h5py
import numpy as np

import pycbc
import pycbc.psd
from pycbc.filter import sigma
from pycbc.filter.matched_filter_ratio import MatchedFilterRatioControl
from pycbc.types import FrequencySeries, TimeSeries
from pycbc.vetoes.autochisq import SingleDetAutoChisq
from pycbc.vetoes.chain import SignalConsistencyChain
from pycbc.vetoes.chisq import SingleDetPowerChisq
from pycbc.vetoes.sgchisq import SingleDetSGChisq
from pycbc.vetoes.timereversed import SingleDetTimeReversed
from pycbc.waveform import compress, get_fd_waveform
from pycbc.waveform.bank import RatioFilterBank

try:
    import matchedfilter  # noqa: F401

    HAS_MATCHEDFILTER = True
except ImportError:
    HAS_MATCHEDFILTER = False


def _make_synthetic_fir_bank(path, num_levels=2, sample_rate=2048.0, seg_len=64.0):
    """Write a minimal synthetic N-level RatioFilterBank HDF5 file and return
    ``(htilde, delta_f, flen, f_low)``.
    """
    n_samples = round(sample_rate * seg_len)
    flen = n_samples // 2 + 1
    delta_f = 1.0 / seg_len
    f_low = 30.0

    hp, _ = get_fd_waveform(
        approximant="TaylorF2",
        mass1=1.4,
        mass2=1.4,
        delta_f=delta_f,
        f_lower=f_low,
        f_final=sample_rate / 2.0,
    )
    htilde = FrequencySeries(np.zeros(flen, dtype=np.complex64), delta_f=delta_f)
    m = min(len(hp), flen)
    htilde[:m] = (hp[:m] * pycbc.DYN_RANGE_FAC).astype(np.complex64)

    with h5py.File(path, "w") as f:
        f.create_dataset("mass1", data=np.array([1.4, 1.4], dtype=np.float64))
        f.create_dataset("mass2", data=np.array([1.4, 1.4], dtype=np.float64))
        f.create_dataset("spin1z", data=np.array([0.0, 0.0], dtype=np.float64))
        f.create_dataset("spin2z", data=np.array([0.0, 0.0], dtype=np.float64))
        f.create_dataset("f_lower", data=np.array([f_low, f_low], dtype=np.float64))
        f.create_dataset(
            "f_final",
            data=np.array([sample_rate / 2.0, sample_rate / 2.0], dtype=np.float64),
        )
        f.create_dataset("template_hash", data=np.array([1001, 1002], dtype=np.int64))
        f.create_dataset(
            "approximant", data=np.array([b"TaylorF2", b"TaylorF2"], dtype="S16")
        )

        fir_grp = f.create_group("fir_data")
        fir_grp.attrs["num_levels"] = int(num_levels)
        fir_grp.attrs["sample_rate"] = float(sample_rate)

        # Level 1: two leaf impulse filters in the same group (slightly different gain)
        lvl1 = fir_grp.create_group("level_1")
        g1 = lvl1.create_group("0")
        taps1 = np.zeros((2, 33), dtype=np.complex64)
        taps1[0, 16] = 2.0 * sample_rate + 0.0j
        taps1[1, 16] = 1.9 * sample_rate + 0.0j
        g1.create_dataset("taps", data=taps1)
        g1.create_dataset("actual_tap_count", data=np.array([33, 33], dtype=np.int32))
        g1.create_dataset("fine_bank_index", data=np.array([0, 1], dtype=np.int64))
        g1.create_dataset("sample_shift", data=np.array([2, 2], dtype=np.int64))
        g1.create_dataset(
            "sigmas", data=np.array([[1.0, 1.5], [1.0, 1.5]], dtype=np.float64)
        )

        # Higher levels: unit impulse filters
        for lvl in range(2, num_levels + 1):
            g = fir_grp.create_group(f"level_{lvl}").create_group("0")
            taps_u = np.zeros((1, 17), dtype=np.float32)
            taps_u[0, 8] = 1.0
            g.create_dataset("taps", data=taps_u)
            g.create_dataset("actual_tap_count", data=np.array([17], dtype=np.int32))
            g.create_dataset("fine_bank_index", data=np.array([0], dtype=np.int64))
            g.create_dataset("sample_shift", data=np.array([3], dtype=np.int64))
            g.create_dataset("sigmas", data=np.array([[1.0, 2.0]], dtype=np.float64))

        # Compress and store the top-level reference waveform
        top_lvl = fir_grp[f"level_{num_levels}"]
        kmax = int(np.nonzero(abs(htilde.numpy()))[0][-1])
        hc = compress.compress_waveform(
            htilde,
            np.array([f_low, kmax * delta_f], float),
            1e-3,
            "inline_quadratic",
            "single",
            psd=None,
        )
        hc.write_to_hdf(top_lvl, "0")

    return htilde, delta_f, flen, f_low


class TestMatchedFilterRatio(unittest.TestCase):
    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_hierarchical_search_and_followup(self):
        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        t_inj = 32.5

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )

            # Verify multi-level shift and sigma accumulation on RatioFilterBank
            np.testing.assert_allclose(
                bank.sigma_rescale([0, 1]), [3.0, 3.0], rtol=1e-6
            )
            _, _, _, shifts = bank.get_firs(0, level=1, return_shifts=True)
            np.testing.assert_array_equal(shifts, [5, 5])

            # Build colored noise + injected signal (SNR 15 in H1, SNR 4.5 in L1)
            psd = (
                pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
                * (pycbc.DYN_RANGE_FAC**2)
            ).astype(np.float32)
            phase = np.exp(-2j * np.pi * np.arange(flen) * delta_f * t_inj).astype(
                np.complex64
            )
            sig_unit = htilde / float(
                sigma(htilde, psd=psd, low_frequency_cutoff=f_low)
            )

            rng = np.random.default_rng(42)
            segments = {}
            for ifo, snr_inj in (("H1", 15.0), ("L1", 4.5)):
                noise_fd = TimeSeries(
                    rng.standard_normal(n_samples).astype(np.float32),
                    delta_t=1.0 / sample_rate,
                ).to_frequencyseries()
                w_fd = noise_fd.numpy() / np.sqrt(n_samples * sample_rate / 2.0)
                stilde = FrequencySeries(
                    (
                        w_fd * np.sqrt(np.maximum(psd.numpy(), 0.0))
                        + snr_inj * sig_unit.numpy() * phase
                    ).astype(np.complex64),
                    delta_f=delta_f,
                    epoch=1000.0,
                )
                stilde[0] = 0.0
                stilde[len(stilde) - 1] = 0.0
                stilde.psd = psd
                stilde.analyze = slice(4096, n_samples - 4096)
                stilde.cumulative_index = 4096
                segments[ifo] = [stilde]

            # 1. Primary + follow-up search with no follow-up SNR threshold,
            #    followup_keep_loudest=5, and a primary-only ':remove' step
            veto_chain = SignalConsistencyChain(
                SingleDetPowerChisq(num_bins=16),
                SingleDetAutoChisq(stride=2, num_points=10),
                SingleDetSGChisq(bank, "16", None, ["mtotal>1:20-15,20-30"]),
                steps=["power", "newsnr:5.5:lower:remove", "auto", "sg"],
                window=int(sample_rate),
            )
            control = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
                followup_bin_width=0.1,
                followup_num_bins=20,
                followup_keep_loudest=5,
            )
            self.assertAlmostEqual(control.detector_time, 120.0)
            with self.assertLogs(
                "pycbc.filter.matched_filter_ratio", level="INFO"
            ) as cm:
                triggers, has_followup = control.run(veto_callback=veto_chain.values)
            self.assertTrue(
                any(
                    "round throughput:" in msg and "program throughput:" in msg
                    for msg in cm.output
                )
            )

            # Verify primary trigger in H1
            h1 = triggers["H1"]
            peak = int(np.argmax(np.abs(h1["snr"])))
            self.assertGreater(abs(h1["snr"][peak]), 12.0)
            self.assertAlmostEqual(
                h1["time_index"][peak] / sample_rate, t_inj, delta=0.01
            )
            self.assertLess(h1["chisq"][peak] / h1["chisq_dof"][peak], 2.5)

            # Verify secondary follow-up in L1 kept <= 5 sub-threshold bin peaks
            # despite newsnr:5.5:lower:remove, and evaluated L1's own correlation
            self.assertGreater(has_followup["L1"], 0)
            l1 = triggers["L1"]
            self.assertEqual(
                int(np.sum(l1["is_followup"])), 5 * int(np.sum(~h1["is_followup"]))
            )
            self.assertTrue(np.any(np.abs(l1["snr"][l1["is_followup"]]) < 5.5))
            l1_peak = int(np.argmax(np.abs(l1["snr"])))
            self.assertGreater(abs(l1["snr"][l1_peak]), 3.0)
            self.assertLess(l1["chisq"][l1_peak] / l1["chisq_dof"][l1_peak], 2.5)
            self.assertNotAlmostEqual(
                float(l1["chisq"][l1_peak]), float(h1["chisq"][peak]), places=3
            )

            # Verify both templates in the leaf group share the leader's chisq
            prim_mask = ~h1["is_followup"]
            self.assertEqual(set(h1["template_id"][prim_mask].tolist()), {0, 1})
            np.testing.assert_allclose(
                h1["chisq"][prim_mask], h1["chisq"][prim_mask][0]
            )

            # 2. Setting group_keep_loudest=1 keeps and follows up only the loudest
            top1_control = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
                group_keep_loudest=1,
                followup_bin_width=0.1,
                followup_num_bins=20,
                followup_keep_loudest=5,
            )
            top1_trigs, top1_followup = top1_control.run(
                veto_callback=veto_chain.values
            )
            self.assertEqual(int(np.sum(~top1_trigs["H1"]["is_followup"])), 1)
            self.assertEqual(int(top1_trigs["H1"]["template_id"][0]), 0)
            self.assertEqual(top1_followup["L1"], 1)
            self.assertEqual(int(np.sum(top1_trigs["L1"]["is_followup"])), 5)

            # Verify ':remove' drops primary triggers failing the cut
            strict_chain = SignalConsistencyChain(
                SingleDetPowerChisq(num_bins=16),
                steps=["power", "newsnr:50.0:lower:remove"],
                window=int(sample_rate),
            )
            dropped, dropped_followup = control.run(veto_callback=strict_chain.values)
            self.assertEqual(len(dropped["H1"].get("snr", ())), 0)
            self.assertEqual(dropped_followup["L1"], 0)

            # 3. Follow-up window wider than segment bounds stays integer-bin aligned
            boundary_control = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
                group_keep_loudest=1,
                followup_bin_width=0.1,
                followup_num_bins=800,
                followup_keep_loudest=5,
            )
            boundary_trigs, _ = boundary_control.run()
            b_l1 = boundary_trigs["L1"]
            b_peak = int(np.argmax(np.abs(b_l1["snr"])))
            self.assertAlmostEqual(
                b_l1["time_index"][b_peak] / sample_rate, t_inj, delta=0.01
            )
            self.assertAlmostEqual(
                abs(b_l1["snr"][b_peak]), abs(l1["snr"][l1_peak]), places=4
            )

            # 4. Omitting follow-up options runs only the primary search
            primary_only = MatchedFilterRatioControl(
                bank, segments, snr_threshold=6.0, cluster_window=1.0
            )
            _, no_followup = primary_only.run()
            self.assertEqual(no_followup["L1"], 0)
            bank.close_filehandler()

    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_leaf_gates_are_calibrated_per_detector(self):
        """Each detector's leaf gates use a profile built from its own PSD."""
        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        t_inj = 32.0

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )

            # Two detectors with different noise spectra: L1 is tilted toward
            # better low-frequency sensitivity relative to H1
            freqs = np.arange(flen) * delta_f
            h1_psd = (
                pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
                * (pycbc.DYN_RANGE_FAC**2)
            ).astype(np.float32)
            l1_psd = h1_psd * np.clip(freqs / 100.0, 0.1, 10.0).astype(np.float32)
            phase = np.exp(-2j * np.pi * freqs * t_inj).astype(np.complex64)

            # Build colored noise + an SNR 15 injection in each detector
            rng = np.random.default_rng(7)
            segments = {}
            for ifo, psd in (("H1", h1_psd), ("L1", l1_psd)):
                sig_unit = htilde / float(
                    sigma(htilde, psd=psd, low_frequency_cutoff=f_low)
                )
                noise_fd = TimeSeries(
                    rng.standard_normal(n_samples).astype(np.float32),
                    delta_t=1.0 / sample_rate,
                ).to_frequencyseries()
                w_fd = noise_fd.numpy() / np.sqrt(n_samples * sample_rate / 2.0)
                stilde = FrequencySeries(
                    (
                        w_fd * np.sqrt(np.maximum(psd.numpy(), 0.0))
                        + 15.0 * sig_unit.numpy() * phase
                    ).astype(np.complex64),
                    delta_f=delta_f,
                    epoch=1000.0,
                )
                stilde[0] = 0.0
                stilde[len(stilde) - 1] = 0.0
                stilde.psd = psd
                stilde.analyze = slice(4096, n_samples - 4096)
                stilde.cumulative_index = 4096
                segments[ifo] = [stilde]

            control = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
            )
            triggers, _ = control.run_top(int(bank.top_indices[0]))

            # Verify each detector's profile is |h|^2 / S for its own PSD
            profiles = control.root.profile
            self.assertEqual(sorted(profiles), ["H1", "L1"])
            for ifo in ("H1", "L1"):
                profile, profile_delta_f = profiles[ifo]
                self.assertEqual(profile_delta_f, delta_f)
                good = segments[ifo][0].psd.numpy() > 0
                expected = np.zeros(flen)
                expected[good] = (
                    np.abs(control.top_template.numpy()[good]) ** 2
                    / segments[ifo][0].psd.numpy()[good]
                )
                np.testing.assert_allclose(profile, expected, rtol=1e-6)
            self.assertFalse(
                np.allclose(
                    profiles["H1"][0] / profiles["H1"][0].sum(),
                    profiles["L1"][0] / profiles["L1"][0].sum(),
                    rtol=0.05,
                )
            )

            # Verify the injection is recovered in both detectors
            for ifo in ("H1", "L1"):
                snr = np.abs(triggers[ifo]["snr"])
                peak = int(np.argmax(snr))
                self.assertGreater(snr[peak], 12.0)
                self.assertAlmostEqual(
                    triggers[ifo]["time_index"][peak] / sample_rate, t_inj, delta=0.01
                )
            bank.close_filehandler()

    def test_whitened_prefilter_modes_and_suppression(self):
        """Verify Gaussian invariance, FD line suppression, and TD blip suppression."""
        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        t_inj = 32.0

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )

            freqs = np.arange(flen) * delta_f
            psd = (
                pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
                * (pycbc.DYN_RANGE_FAC**2)
            ).astype(np.float32)
            p_arr = psd.numpy()
            rng = np.random.default_rng(123)
            amp = np.where(p_arr > 0.0, np.sqrt(p_arr / (4.0 * delta_f)), 0.0)
            z = rng.standard_normal(flen) + 1j * rng.standard_normal(flen)
            z[0] = rng.standard_normal()
            z[-1] = rng.standard_normal()
            st_noise = FrequencySeries(
                (z * amp).astype(np.complex64), delta_f=delta_f, epoch=1000.0
            )
            st_noise.psd = psd
            st_noise.analyze = slice(4096, n_samples - 4096)
            st_noise.cumulative_index = 4096

            # Default None and explicit 'gaussian' match st / st.psd exactly
            ctrl_default = MatchedFilterRatioControl(
                bank, {"H1": [st_noise]}, snr_threshold=5.5, high_frequency_cutoff=900.0
            )
            ctrl_gauss = MatchedFilterRatioControl(
                bank,
                {"H1": [st_noise]},
                snr_threshold=5.5,
                high_frequency_cutoff=900.0,
                fd_prefilter="gaussian",
                td_prefilter="gaussian",
            )
            np.testing.assert_allclose(
                ctrl_default.overwhitened["H1"][0].numpy(),
                ctrl_gauss.overwhitened["H1"][0].numpy(),
                rtol=0.0,
                atol=0.0,
            )

            # Variance renormalization preserves Gaussian noise power at small delta
            band = (freqs >= f_low) & (freqs < 900.0) & (p_arr > 0.0)
            raw_power = float(
                np.mean(
                    np.abs(ctrl_gauss.overwhitened["H1"][0].numpy()[band]) ** 2
                    * p_arr[band]
                )
            )
            for p_kw in (
                {"fd_prefilter": "hyperbolic", "fd_prefilter_delta": 1.5},
                {"td_prefilter": "hyperbolic", "td_prefilter_delta": 1.5},
            ):
                ctrl_var = MatchedFilterRatioControl(
                    bank,
                    {"H1": [st_noise]},
                    snr_threshold=5.5,
                    high_frequency_cutoff=900.0,
                    **p_kw,
                )
                filt_power = float(
                    np.mean(
                        np.abs(ctrl_var.overwhitened["H1"][0].numpy()[band]) ** 2
                        * p_arr[band]
                    )
                )
                self.assertAlmostEqual(filt_power / raw_power, 1.0, delta=0.08)

            # Invalid mode, missing delta, or non-finite delta raises ValueError
            with self.assertRaises(ValueError):
                MatchedFilterRatioControl(
                    bank, {"H1": [st_noise]}, snr_threshold=5.5, fd_prefilter="invalid"
                )
            with self.assertRaises(ValueError):
                MatchedFilterRatioControl(
                    bank,
                    {"H1": [st_noise]},
                    snr_threshold=5.5,
                    td_prefilter="hyperbolic",
                )
            with self.assertRaises(ValueError):
                MatchedFilterRatioControl(
                    bank,
                    {"H1": [st_noise]},
                    snr_threshold=5.5,
                    fd_prefilter="hyperbolic",
                    fd_prefilter_delta=float("nan"),
                )

            # Broadband CBC signal at t=32s + 100-sigma line + 80-sigma TD blip
            sig_unit = htilde / float(
                sigma(
                    htilde,
                    psd=psd,
                    low_frequency_cutoff=f_low,
                    high_frequency_cutoff=900.0,
                )
            )
            phase = np.exp(-2j * np.pi * freqs * t_inj).astype(np.complex64)
            sig_fd = 15.0 * sig_unit.numpy() * phase

            line_bin = round(120.0 / delta_f)
            st_line = FrequencySeries(
                (st_noise.numpy() + sig_fd).astype(np.complex64),
                delta_f=delta_f,
                epoch=1000.0,
            )
            st_line[line_bin] += 100.0 * np.sqrt(p_arr[line_bin] / (2.0 * delta_f))
            st_line.psd = psd
            st_line.analyze = slice(4096, n_samples - 4096)
            st_line.cumulative_index = 4096

            ctrl_fd = MatchedFilterRatioControl(
                bank,
                {"H1": [st_line]},
                snr_threshold=6.0,
                high_frequency_cutoff=900.0,
                cluster_window=1.0,
                fd_prefilter="hyperbolic",
                fd_prefilter_delta=4.0,
            )
            raw_line_mag = abs(st_line[line_bin] / p_arr[line_bin])
            filt_line_mag = abs(ctrl_fd.overwhitened["H1"][0][line_bin])
            self.assertLess(filt_line_mag, 0.1 * raw_line_mag)
            trigs_fd, _ = ctrl_fd.run_top(int(bank.top_indices[0]))
            self.assertGreater(float(np.max(np.abs(trigs_fd["H1"]["snr"]))), 12.0)

            # Add an 80-sigma 80 Hz sine-Gaussian TD blip (~10 ms) at t=16s
            td_norm = np.sqrt(np.sum(band) * delta_f)
            t_grid = np.arange(n_samples) / sample_rate
            dt_blip = t_grid - 16.0
            blip_ts = (
                80.0
                * td_norm
                * np.exp(-0.5 * (dt_blip / 0.01) ** 2)
                * np.cos(2.0 * np.pi * 80.0 * dt_blip)
            )
            blip_fd = TimeSeries(
                blip_ts, delta_t=1.0 / sample_rate
            ).to_frequencyseries().numpy() * np.sqrt(np.maximum(p_arr, 0.0))
            st_blip = FrequencySeries(
                (st_noise.numpy() + sig_fd + blip_fd).astype(np.complex64),
                delta_f=delta_f,
                epoch=1000.0,
            )
            st_blip.psd = psd
            st_blip.analyze = slice(4096, n_samples - 4096)
            st_blip.cumulative_index = 4096

            ctrl_td = MatchedFilterRatioControl(
                bank,
                {"H1": [st_blip]},
                snr_threshold=6.0,
                high_frequency_cutoff=900.0,
                cluster_window=1.0,
                fd_prefilter="hyperbolic",
                fd_prefilter_delta=4.0,
                td_prefilter="hyperbolic",
                td_prefilter_delta=5.0,
            )
            ctrl_raw_blip = MatchedFilterRatioControl(
                bank,
                {"H1": [st_blip]},
                snr_threshold=6.0,
                high_frequency_cutoff=900.0,
                cluster_window=1.0,
            )
            trigs_raw, _ = ctrl_raw_blip.run_top(int(bank.top_indices[0]))
            trigs_td, _ = ctrl_td.run_top(int(bank.top_indices[0]))

            raw_times = trigs_raw["H1"]["time_index"] / sample_rate
            td_times = (
                trigs_td["H1"]["time_index"] / sample_rate
                if "time_index" in trigs_td["H1"]
                else np.empty(0)
            )
            blip_mask_raw = (raw_times >= 15.0) & (raw_times < 26.0)
            blip_mask_td = (td_times >= 15.0) & (td_times < 26.0)
            max_blip_raw = float(np.max(np.abs(trigs_raw["H1"]["snr"][blip_mask_raw])))
            max_blip_td = (
                float(np.max(np.abs(trigs_td["H1"]["snr"][blip_mask_td])))
                if np.any(blip_mask_td)
                else 0.0
            )
            self.assertGreater(max_blip_raw, 12.0)
            self.assertLess(max_blip_td, 0.5 * max_blip_raw)

            sig_mask_td = np.abs(td_times - t_inj) < 0.2
            self.assertGreater(
                float(np.max(np.abs(trigs_td["H1"]["snr"][sig_mask_td]))), 12.0
            )

            # Unclipped vetoes keep SNR capped while evaluating chisq/auto/sg unclipped
            chain = SignalConsistencyChain(
                SingleDetPowerChisq(num_bins=8, snr_threshold=4.5),
                SingleDetAutoChisq(stride=1, num_points=5, twophase=True),
                SingleDetSGChisq(
                    bank=bank,
                    num_bins="8",
                    snr_threshold=4.5,
                    chisq_locations=["mtotal>0:20-30"],
                ),
                steps=["power", "auto", "sg"],
            )
            ctrl_clip_veto = MatchedFilterRatioControl(
                bank,
                {"H1": [st_blip]},
                snr_threshold=6.0,
                high_frequency_cutoff=900.0,
                cluster_window=1.0,
                td_prefilter="hyperbolic",
                td_prefilter_delta=5.0,
                unclipped_vetoes=False,
            )
            trigs_clip_v, _ = ctrl_clip_veto.run_top(
                int(bank.top_indices[0]), veto_callback=chain.values
            )
            ctrl_unclip = MatchedFilterRatioControl(
                bank,
                {"H1": [st_blip]},
                snr_threshold=6.0,
                high_frequency_cutoff=900.0,
                cluster_window=1.0,
                td_prefilter="hyperbolic",
                td_prefilter_delta=5.0,
                unclipped_vetoes=True,
            )
            trigs_unclip_v, _ = ctrl_unclip.run_top(
                int(bank.top_indices[0]), veto_callback=chain.values
            )
            clip_b = (trigs_clip_v["H1"]["time_index"] / sample_rate >= 15.0) & (
                trigs_clip_v["H1"]["time_index"] / sample_rate < 26.0
            )
            unclip_b = (trigs_unclip_v["H1"]["time_index"] / sample_rate >= 15.0) & (
                trigs_unclip_v["H1"]["time_index"] / sample_rate < 26.0
            )
            self.assertTrue(np.any(clip_b) and np.any(unclip_b))
            np.testing.assert_allclose(
                np.abs(trigs_unclip_v["H1"]["snr"][unclip_b]),
                np.abs(trigs_clip_v["H1"]["snr"][clip_b]),
                rtol=1e-5,
            )
            self.assertGreater(
                float(np.max(trigs_unclip_v["H1"]["chisq"][unclip_b])),
                float(np.max(trigs_clip_v["H1"]["chisq"][clip_b])),
            )
            self.assertGreater(
                float(np.max(trigs_unclip_v["H1"]["sg_chisq"][unclip_b])),
                float(np.max(trigs_clip_v["H1"]["sg_chisq"][clip_b])),
            )
            hi_unclip = np.abs(trigs_unclip_v["H1"]["snr"]) > 4.5
            self.assertTrue(np.any(hi_unclip))
            self.assertTrue(np.all(trigs_unclip_v["H1"]["chisq_dof"][hi_unclip] > 0))
            self.assertTrue(np.all(trigs_unclip_v["H1"]["chisq"][hi_unclip] > 0.0))
            bank.close_filehandler()

    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_unclipped_vetoes_with_nontrivial_inner_stage(self):
        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        t_inj = 32.5

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank_2lvl.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            # Replace trivial level-2 unit impulse with a non-trivial multi-tap FIR
            with h5py.File(bank_path, "r+") as f:
                g2 = f["fir_data/level_2/0"]
                taps2 = np.zeros((1, 65), dtype=np.float32)
                taps2[0, 28:37] = np.hanning(9).astype(np.float32)
                taps2[0] /= np.sum(taps2[0])
                del g2["taps"]
                g2.create_dataset("taps", data=taps2)
                g2["actual_tap_count"][:] = 65

            bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )
            psd = pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
            psd_arr = (psd.numpy() * (pycbc.DYN_RANGE_FAC**2)).astype(np.float32)
            psd_arr[psd_arr == 0] = np.float32(1e-6 * np.max(psd_arr))
            psd = pycbc.types.FrequencySeries(psd_arr, delta_f=delta_f)
            sig_norm = sigma(
                htilde,
                psd=psd,
                low_frequency_cutoff=f_low,
                high_frequency_cutoff=900.0,
            )
            df_t = np.fft.rfftfreq(n_samples, d=1.0 / sample_rate)
            sig_fd = (
                20.0 / sig_norm * htilde.numpy() * np.exp(-2j * np.pi * df_t * t_inj)
            )
            rng = np.random.default_rng(7)
            noise_fd = (rng.normal(size=flen) + 1j * rng.normal(size=flen)) * np.sqrt(
                psd_arr / (4.0 * delta_f)
            )
            noise_fd[0] = 0.0
            noise_fd[-1] = 0.0
            st_sig = pycbc.types.FrequencySeries(
                (noise_fd + sig_fd).astype(np.complex64),
                delta_f=delta_f,
                epoch=1000.0,
            )
            st_sig.psd = psd
            st_sig.analyze = slice(4096, n_samples - 4096)
            st_sig.cumulative_index = 4096

            chain = SignalConsistencyChain(
                SingleDetPowerChisq(num_bins=8, snr_threshold=4.5),
                SingleDetAutoChisq(stride=1, num_points=5, twophase=True),
                SingleDetSGChisq(
                    bank=bank,
                    num_bins="8",
                    snr_threshold=4.5,
                    chisq_locations=["mtotal>0:20-30"],
                ),
                steps=["power", "auto", "sg"],
            )
            # With huge delta, clipping is negligible so unclipped=True must match False
            trigs_clip, _ = MatchedFilterRatioControl(
                bank,
                {"H1": [st_sig]},
                snr_threshold=6.0,
                high_frequency_cutoff=900.0,
                cluster_window=1.0,
                td_prefilter="hyperbolic",
                td_prefilter_delta=1000.0,
                unclipped_vetoes=False,
            ).run_top(int(bank.top_indices[0]), veto_callback=chain.values)
            trigs_unclip, _ = MatchedFilterRatioControl(
                bank,
                {"H1": [st_sig]},
                snr_threshold=6.0,
                high_frequency_cutoff=900.0,
                cluster_window=1.0,
                td_prefilter="hyperbolic",
                td_prefilter_delta=1000.0,
                unclipped_vetoes=True,
            ).run_top(int(bank.top_indices[0]), veto_callback=chain.values)

            i_c = int(np.argmax(np.abs(trigs_clip["H1"]["snr"])))
            i_u = int(np.argmax(np.abs(trigs_unclip["H1"]["snr"])))
            for col in ("chisq", "cont_chisq", "sg_chisq"):
                np.testing.assert_allclose(
                    float(trigs_unclip["H1"][col][i_u]),
                    float(trigs_clip["H1"][col][i_c]),
                    rtol=1e-4,
                )

            # And on a 120-sigma TD blip, unclipped vetoes still reject better
            band = (df_t >= f_low) & (df_t < 900.0) & (psd_arr > 0)
            td_norm = np.sqrt(np.sum(band) * delta_f)
            dt_blip = np.arange(n_samples) / sample_rate - 16.0
            blip_ts = (
                120.0
                * td_norm
                * np.exp(-0.5 * (dt_blip / 0.01) ** 2)
                * np.cos(2.0 * np.pi * 80.0 * dt_blip)
            )
            blip_fd = TimeSeries(
                blip_ts, delta_t=1.0 / sample_rate
            ).to_frequencyseries().numpy() * np.sqrt(psd_arr)
            st_blip = pycbc.types.FrequencySeries(
                (noise_fd + sig_fd + blip_fd).astype(np.complex64),
                delta_f=delta_f,
                epoch=1000.0,
            )
            st_blip.psd = psd
            st_blip.analyze = slice(4096, n_samples - 4096)
            st_blip.cumulative_index = 4096
            b_clip, _ = MatchedFilterRatioControl(
                bank,
                {"H1": [st_blip]},
                snr_threshold=4.8,
                high_frequency_cutoff=900.0,
                cluster_window=1.0,
                td_prefilter="hyperbolic",
                td_prefilter_delta=8.0,
                unclipped_vetoes=False,
            ).run_top(int(bank.top_indices[0]), veto_callback=chain.values)
            b_unclip, _ = MatchedFilterRatioControl(
                bank,
                {"H1": [st_blip]},
                snr_threshold=4.8,
                high_frequency_cutoff=900.0,
                cluster_window=1.0,
                td_prefilter="hyperbolic",
                td_prefilter_delta=8.0,
                unclipped_vetoes=True,
            ).run_top(int(bank.top_indices[0]), veto_callback=chain.values)
            m_c = b_clip["H1"]["time_index"] / sample_rate < 24.0
            m_u = b_unclip["H1"]["time_index"] / sample_rate < 24.0
            self.assertGreater(
                float(np.max(b_unclip["H1"]["chisq"][m_u])),
                float(np.max(b_clip["H1"]["chisq"][m_c])),
            )
            bank.close_filehandler()

    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_segment_edge_shift_clipping(self):
        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        analyze = slice(4096, n_samples - 4096)

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )
            psd = (
                pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
                * (pycbc.DYN_RANGE_FAC**2)
            ).astype(np.float32)
            sig_unit = htilde / float(
                sigma(htilde, psd=psd, low_frequency_cutoff=f_low)
            )
            freqs = np.arange(flen) * delta_f

            def _make_seg(times_and_snrs, seed):
                rng = np.random.default_rng(seed)
                noise_fd = TimeSeries(
                    rng.standard_normal(n_samples).astype(np.float32),
                    delta_t=1.0 / sample_rate,
                ).to_frequencyseries()
                w_fd = noise_fd.numpy() / np.sqrt(n_samples * sample_rate / 2.0)
                signal_sum = np.zeros(flen, dtype=np.complex64)
                for t_inj, snr_inj in times_and_snrs:
                    phase = np.exp(-2j * np.pi * freqs * t_inj).astype(np.complex64)
                    signal_sum = signal_sum + snr_inj * sig_unit.numpy() * phase
                stilde = FrequencySeries(
                    (w_fd * np.sqrt(np.maximum(psd.numpy(), 0.0)) + signal_sum).astype(
                        np.complex64
                    ),
                    delta_f=delta_f,
                    epoch=1000.0,
                )
                stilde[0] = 0.0
                stilde[len(stilde) - 1] = 0.0
                stilde.psd = psd
                stilde.analyze = analyze
                stilde.cumulative_index = analyze.start
                return stilde

            # Edge signal 2 samples before analyze.start: shifted peak falls inside
            # analyze (>= 4096) while physical time falls in pad region (< 4096).
            t_edge = (analyze.start - 2) / sample_rate
            t_valid = 32.5

            ctrl_edge_only = MatchedFilterRatioControl(
                bank,
                {"H1": [_make_seg([(t_edge, 15.0)], 11)], "L1": [_make_seg([], 12)]},
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
            )
            trigs_edge, fup_edge = ctrl_edge_only.run()
            self.assertEqual(len(trigs_edge["H1"].get("snr", ())), 0)
            self.assertEqual(fup_edge["L1"], 0)

            ctrl_mixed = MatchedFilterRatioControl(
                bank,
                {"H1": [_make_seg([(t_edge, 15.0), (t_valid, 15.0)], 13)]},
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
            )
            trigs_mixed, _ = ctrl_mixed.run()
            h1 = trigs_mixed["H1"]
            self.assertGreater(len(h1["time_index"]), 0)
            self.assertTrue(np.all(h1["time_index"] >= analyze.start))
            self.assertTrue(np.all(h1["time_index"] < analyze.stop))
            self.assertAlmostEqual(
                h1["time_index"][int(np.argmax(np.abs(h1["snr"])))] / sample_rate,
                t_valid,
                delta=0.01,
            )
            bank.close_filehandler()

    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_time_reversed_chirp_asymmetry(self):
        """Verify SingleDetTimeReversed separates chirps from blip glitches."""
        self.assertFalse(SingleDetTimeReversed().do)
        self.assertIsNone(SingleDetTimeReversed().evaluate_batch(None, 0))

        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        analyze = slice(8192, n_samples - 8192)

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank_tr.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )
            psd = pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
            psd_arr = (psd.numpy() * (pycbc.DYN_RANGE_FAC**2)).astype(np.float32)
            psd_arr[psd_arr == 0] = np.float32(1e-6 * np.max(psd_arr))
            psd = FrequencySeries(psd_arr, delta_f=delta_f)

            sig_norm = float(
                sigma(
                    htilde,
                    psd=psd,
                    low_frequency_cutoff=f_low,
                    high_frequency_cutoff=900.0,
                )
            )
            freqs = np.arange(flen) * delta_f
            sig_unit = htilde.numpy() / sig_norm

            # Forward chirp at t=36s + 80 Hz sine-Gaussian blip at t=16s
            t_fwd = 36.0
            t_blip = 16.0
            fwd_fd = 20.0 * sig_unit * np.exp(-2j * np.pi * freqs * t_fwd)
            band = (freqs >= f_low) & (freqs < 900.0) & (psd_arr > 0.0)
            td_norm = np.sqrt(np.sum(band) * delta_f)
            t_arr = np.arange(n_samples) / sample_rate
            dt_blip = t_arr - t_blip
            blip_td = TimeSeries(
                (
                    80.0
                    * td_norm
                    * np.exp(-0.5 * (dt_blip / 0.01) ** 2)
                    * np.cos(2.0 * np.pi * 80.0 * dt_blip)
                ).astype(np.float32),
                delta_t=1.0 / sample_rate,
            )
            blip_fd = blip_td.to_frequencyseries().numpy() * np.sqrt(
                np.maximum(psd_arr, 0.0)
            )

            rng = np.random.default_rng(19)
            noise_fd = (rng.normal(size=flen) + 1j * rng.normal(size=flen)) * np.sqrt(
                psd_arr / (4.0 * delta_f)
            )
            noise_fd[0] = 0.0
            noise_fd[-1] = 0.0

            stilde = FrequencySeries(
                (noise_fd + fwd_fd + blip_fd).astype(np.complex64),
                delta_f=delta_f,
                epoch=1000.0,
            )
            stilde.psd = psd
            stilde.analyze = analyze
            stilde.cumulative_index = analyze.start

            chain = SignalConsistencyChain(
                SingleDetTimeReversed(window=0.50),
                steps=["timereversed"],
            )
            ctrl = MatchedFilterRatioControl(
                bank,
                {"H1": [stilde]},
                snr_threshold=5.5,
                high_frequency_cutoff=900.0,
                cluster_window=1.0,
            )
            trigs, _ = ctrl.run(veto_callback=chain.values)
            h1 = trigs["H1"]
            times = h1["time_index"] / sample_rate
            asym = h1["time_reversed_asym"]

            fwd_mask = np.abs(times - t_fwd) < 0.2
            blip_mask = (times >= 15.0) & (times < 26.0)
            self.assertTrue(np.any(fwd_mask) and np.any(blip_mask))
            self.assertGreater(float(np.max(asym[fwd_mask])), 4.0)
            self.assertLess(float(np.max(asym[blip_mask])), 2.5)
            bank.close_filehandler()


if __name__ == "__main__":
    unittest.main()
