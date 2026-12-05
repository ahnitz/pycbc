# Copyright (C) 2026 Alexander Harvey Nitz
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation; either version 3 of the License, or (at your
# option) any later version.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# General Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
"""Unit and end-to-end rerank round-trip tests for Stage-5 CoherentHMFollowup."""

import argparse
import os
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np

from pycbc.detector import Detector
from pycbc.events.coherent_hm import CoherentHMFollowup
from pycbc.inject import InjectionSet
from pycbc.io import FieldArray
from pycbc.psd import aLIGOZeroDetHighPower
from pycbc.types import FrequencySeries, TimeSeries
from pycbc.waveform import get_fd_waveform
from pycbc.waveform.waveform_modes import get_glm

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def _simulate_network_fd(
    ifos,
    mass1,
    mass2,
    spin1z,
    spin2z,
    ra,
    dec,
    psi,
    inclination,
    coa_phase,
    distance,
    tc,
    df=0.125,
    f_lower=15.0,
    f_final=950.0,
    time_shifts=None,
    phase_offsets=None,
    amp_scales=None,
):
    """Simulate clean FD signal projections in an arbitrary IFO network."""
    hp, hc = get_fd_waveform(
        approximant="IMRPhenomXHM",
        mass1=mass1,
        mass2=mass2,
        spin1z=spin1z,
        spin2z=spin2z,
        inclination=inclination,
        coa_phase=coa_phase,
        distance=distance,
        delta_f=df,
        f_lower=f_lower,
        f_final=f_final,
    )
    flen = len(hp)
    freqs = hp.sample_frequencies.numpy()
    psd_base = aLIGOZeroDetHighPower(flen, df, f_lower)
    psd_arr = psd_base.numpy()
    min_pos = float(np.min(psd_arr[psd_arr > 0.0]))
    psd_arr[psd_arr <= 0.0] = min_pos
    psd_base = FrequencySeries(psd_arr, delta_f=df)

    epoch = float(tc) - 4.0
    strain_fd = {}
    psd_fd = {}
    trig_times = {}
    for ifo in ifos:
        det = Detector(ifo)
        det.set_gmst_reference()
        fp, fc = det.antenna_pattern(ra, dec, psi, tc)
        dt = det.time_delay_from_earth_center(ra, dec, tc)
        shift = 0.0 if time_shifts is None else float(time_shifts.get(ifo, 0.0))
        poff = 0.0 if phase_offsets is None else float(phase_offsets.get(ifo, 0.0))
        asc = 1.0 if amp_scales is None else float(amp_scales.get(ifo, 1.0))

        t_arr = float(tc) + dt + shift
        trig_times[ifo] = t_arr
        h_det = asc * np.exp(1j * poff) * (fp * hp.numpy() + fc * hc.numpy())
        h_det = h_det * np.exp(-2j * np.pi * freqs * (t_arr - epoch))
        strain_fd[ifo] = FrequencySeries(h_det, delta_f=df, epoch=epoch)
        psd_fd[ifo] = psd_base
    return strain_fd, psd_fd, trig_times


class CoherentHMFollowupTest(unittest.TestCase):
    """Focused tests for CoherentHMFollowup and Stage-5 rerank scripts."""

    def test_waveform_mode_equivalence_and_inner_product(self):
        """Verify IMRPhenomXHM mode-sum matches get_fd_waveform (< 1e-5 L2) and <h|d>."""
        ifos = ["H1", "L1", "V1"]
        ra, dec, psi, iota, phi_c, dist, tc = (
            1.3,
            -0.4,
            0.8,
            1.15,
            0.7,
            350.0,
            1400000000.0,
        )
        scorer = CoherentHMFollowup(ifos=ifos, sky_points=192)
        basis = scorer.generate_basis_modes(55.0, 15.0, 0.3, -0.1, 0.125, 15.0, 950.0)
        hp_ref, hc_ref = get_fd_waveform(
            approximant="IMRPhenomXHM",
            mass1=55.0,
            mass2=15.0,
            spin1z=0.3,
            spin2z=-0.1,
            inclination=iota,
            coa_phase=phi_c,
            distance=1.0,
            delta_f=0.125,
            f_lower=15.0,
            f_final=950.0,
        )
        hp_rec = np.zeros(len(hp_ref), dtype=np.complex128)
        hc_rec = np.zeros(len(hc_ref), dtype=np.complex128)
        for l_idx, m_idx in scorer.modes:
            gp = get_glm(l_idx, m_idx, iota)
            gm = get_glm(l_idx, -m_idx, iota)
            sign_l = -1.0 if (l_idx % 2) else 1.0
            ap = 0.5 * (gp + sign_l * gm)
            ac = 0.5 * (gp - sign_l * gm)
            phase = ((-1j) ** m_idx) * np.exp(1j * m_idx * phi_c)
            h_m = basis[(l_idx, m_idx)].numpy()[: len(hp_ref)]
            hp_rec += ap * phase * h_m
            hc_rec += -1j * ac * phase * h_m
        rel_l2 = np.linalg.norm(hp_rec - hp_ref.numpy()) / np.linalg.norm(
            hp_ref.numpy()
        )
        self.assertLess(rel_l2, 1e-5)

        strain_fd, psd_fd, trig_times = _simulate_network_fd(
            ifos, 55.0, 15.0, 0.3, -0.1, ra, dec, psi, iota, phi_c, dist, tc
        )
        z_series, z_start, z_dt, gram = scorer.compute_mode_inner_products(
            basis, strain_fd, psd_fd, trig_times, 15.0, 950.0
        )

        net_hh = 0.0
        net_hd = 0.0
        for ifo in ifos:
            det = Detector(ifo)
            fp, fc = det.antenna_pattern(ra, dec, psi, tc)
            idx_t = int(
                np.argmin(
                    np.abs(
                        z_start[ifo]
                        + np.arange(z_series[ifo].shape[1]) * z_dt[ifo]
                        - trig_times[ifo]
                    )
                )
            )
            z_at_t = z_series[ifo][:, idx_t]
            c = np.zeros(len(scorer.modes), dtype=np.complex128)
            for mode_idx, (l_idx, m_idx) in enumerate(scorer.modes):
                gp = get_glm(l_idx, m_idx, iota)
                gm = get_glm(l_idx, -m_idx, iota)
                sign_l = -1.0 if (l_idx % 2) else 1.0
                ap = 0.5 * (gp + sign_l * gm)
                ac = 0.5 * (gp - sign_l * gm)
                c[mode_idx] = (
                    (fp * ap - 1j * fc * ac)
                    * ((-1j) ** m_idx)
                    * np.exp(1j * m_idx * phi_c)
                    / dist
                )
            net_hd += float(np.real(np.vdot(c, z_at_t)))
            net_hh += float(np.real(np.vdot(c, gram[ifo] @ c)))

        rel_err = abs(net_hd - net_hh) / net_hh
        self.assertLess(rel_err, 1e-2)

    def test_timeslide_invariance_2det_and_3det(self):
        """Verify zero-lag and discrete time slides give identical Stage-5 scores."""
        tc = 1400000100.0
        ra, dec, psi, iota, phi_c, dist = 2.1, 0.5, 0.4, 0.9, 1.2, 400.0

        s0, p0, t0 = _simulate_network_fd(
            ["H1", "L1"], 50.0, 15.0, 0.2, 0.0, ra, dec, psi, iota, phi_c, dist, tc
        )
        s1, p1, t1 = _simulate_network_fd(
            ["H1", "L1"],
            50.0,
            15.0,
            0.2,
            0.0,
            ra,
            dec,
            psi,
            iota,
            phi_c,
            dist,
            tc,
            time_shifts={"H1": 12.5, "L1": 0.0},
        )
        sc2 = CoherentHMFollowup(ifos=["H1", "L1"], sky_points=384)
        b2 = sc2.generate_basis_modes(50.0, 15.0, 0.2, 0.0, 0.125, 15.0, 950.0)
        r0 = sc2.evaluate_candidate(
            b2, s0, p0, t0, 15.0, 950.0, slide_step=0.025, stage4_stat=10.0, ref_ifo="L1"
        )
        r1 = sc2.evaluate_candidate(
            b2, s1, p1, t1, 15.0, 950.0, slide_step=0.025, stage4_stat=10.0, ref_ifo="L1"
        )
        self.assertLess(abs(r0["stat5"] - r1["stat5"]), 1e-5)
        self.assertLess(abs(r0["delta_ln_B_hm"] - r1["delta_ln_B_hm"]), 1e-5)

        s3_0, p3_0, t3_0 = _simulate_network_fd(
            ["H1", "L1", "V1"],
            50.0,
            15.0,
            0.2,
            0.0,
            ra,
            dec,
            psi,
            iota,
            phi_c,
            dist,
            tc,
            df=0.03125,
        )
        s3_s, p3_s, t3_s = _simulate_network_fd(
            ["H1", "L1", "V1"],
            50.0,
            15.0,
            0.2,
            0.0,
            ra,
            dec,
            psi,
            iota,
            phi_c,
            dist,
            tc,
            df=0.03125,
            time_shifts={"H1": -12.0, "L1": 0.0, "V1": -12.0},
        )
        sc3 = CoherentHMFollowup(ifos=["H1", "L1", "V1"], sky_points=384)
        b3 = sc3.generate_basis_modes(50.0, 15.0, 0.2, 0.0, 0.03125, 15.0, 950.0)
        r3_0 = sc3.evaluate_candidate(
            b3,
            s3_0,
            p3_0,
            t3_0,
            15.0,
            950.0,
            slide_step=0.1,
            stage4_stat=10.0,
            ref_ifo="L1",
        )
        r3_s = sc3.evaluate_candidate(
            b3,
            s3_s,
            p3_s,
            t3_s,
            15.0,
            950.0,
            slide_step=0.1,
            stage4_stat=10.0,
            ref_ifo="L1",
        )
        self.assertLess(abs(r3_0["stat5"] - r3_s["stat5"]), 1e-5)

    def test_hm_and_3det_null_stream_limits(self):
        """Verify face-on (2,2), edge-on asymmetric HM gain, and V1-glitch rejection."""
        tc = 1400000200.0
        ra, dec, psi, phi_c = 0.9, 0.3, 0.6, 0.5
        sc = CoherentHMFollowup(ifos=["H1", "L1", "V1"], sky_points=768)
        basis = sc.generate_basis_modes(60.0, 12.0, 0.4, 0.0, 0.125, 15.0, 950.0)

        sf, pf, tf = _simulate_network_fd(
            ["H1", "L1", "V1"], 60.0, 12.0, 0.4, 0.0, ra, dec, psi, 0.0, phi_c, 2500.0, tc
        )
        rf = sc.evaluate_candidate(basis, sf, pf, tf, 15.0, 950.0, stage4_stat=10.0)
        self.assertGreater(rf["delta_ln_B_hm"], -2.5)
        self.assertLess(rf["delta_ln_B_hm"], 0.5)
        self.assertLess(rf["rho_null_22"], 1.5)
        self.assertLess(rf["rho_null_phys_22"], 0.15 * rf["rho_incoh_22"])

        se, pe, te = _simulate_network_fd(
            ["H1", "L1", "V1"], 60.0, 12.0, 0.4, 0.0, ra, dec, psi, 1.25, phi_c, 700.0, tc
        )
        re = sc.evaluate_candidate(basis, se, pe, te, 15.0, 950.0, stage4_stat=19.1)
        self.assertGreater(re["delta_ln_B_hm"], 3.0)
        self.assertGreater(re["rho_coh_hm"], re["rho_coh_22"])
        self.assertGreater(re["stat5"], 19.5)

        sg, pg, tg = _simulate_network_fd(
            ["H1", "L1", "V1"],
            60.0,
            12.0,
            0.4,
            0.0,
            ra,
            dec,
            psi,
            0.2,
            phi_c,
            1200.0,
            tc,
            phase_offsets={"V1": np.pi},
            amp_scales={"V1": 3.0},
        )
        rg = sc.evaluate_candidate(basis, sg, pg, tg, 15.0, 950.0, stage4_stat=10.0)
        self.assertGreater(rg["rho_null_phys_22"], 3.0)
        self.assertLess(rg["delta_ln_B_coh22"], rf["delta_ln_B_coh22"] - 3.0)
        self.assertLess(rg["stat5"], 10.0)

    def test_from_cli_disabled_default_and_tail_floor(self):
        """Verify omitted floor returns None and below-floor triggers pass untouched."""
        parser = argparse.ArgumentParser()
        CoherentHMFollowup.insert_option_group(parser)
        args_off = parser.parse_args([])
        self.assertIsNone(CoherentHMFollowup.from_cli(args_off, ["H1", "L1"]))

        args_on = parser.parse_args(
            ["--stage5-tail-entry-floor", "7.5", "--stage5-sky-points", "192"]
        )
        sc = CoherentHMFollowup.from_cli(args_on, ["H1", "L1"])
        self.assertIsNotNone(sc)
        self.assertEqual(sc.tail_entry_floor, 7.5)
        self.assertEqual(sc.sky_points, 192)

        tc = 1400000300.0
        s, p, t = _simulate_network_fd(
            ["H1", "L1"], 40.0, 20.0, 0.0, 0.0, 1.0, 0.2, 0.3, 0.4, 0.5, 500.0, tc
        )
        basis = sc.generate_basis_modes(40.0, 20.0, 0.0, 0.0, 0.125, 15.0, 950.0)
        res_below = sc.evaluate_candidate(basis, s, p, t, 15.0, 950.0, stage4_stat=6.8)
        self.assertFalse(res_below["evaluated"])
        self.assertEqual(res_below["stat5"], 6.8)

        # Silent / zero-SNR strain must not raise IndexError or NaN in coherent_snr
        s_zero = {ifo: FrequencySeries(np.zeros(len(s[ifo]), dtype=np.complex128), delta_f=s[ifo].delta_f, epoch=s[ifo].epoch) for ifo in s}
        res_zero = sc.evaluate_candidate(basis, s_zero, p, t, 15.0, 950.0, stage4_stat=8.0)
        self.assertTrue(res_zero["evaluated"])
        self.assertTrue(np.isfinite(res_zero["stat5"]))
        self.assertEqual(res_zero["rho_coh_22"], 0.0)

    def test_followup_and_apply_rerank_roundtrip_2det_and_3det(self):
        """Verify end-to-end followup -> stage5_followup -> apply_rerank round-trip."""
        env = os.environ.copy()
        env["PYTHONPATH"] = REPO_ROOT
        env["MF_AUTOTUNE"] = "0"

        f_tool = os.path.join(REPO_ROOT, "bin", "all_sky_search", "pycbc_followup_file")
        s5_tool = os.path.join(
            REPO_ROOT, "bin", "all_sky_search", "pycbc_coinc_stage5_followup"
        )
        r_tool = os.path.join(REPO_ROOT, "bin", "all_sky_search", "pycbc_apply_rerank")

        for combo_ifos in (["H1", "L1"], ["H1", "L1", "V1"]):
            with tempfile.TemporaryDirectory() as tmpdir:
                bank_hdf = os.path.join(tmpdir, "bank.hdf")
                statmap_hdf = os.path.join(tmpdir, "statmap.hdf")
                followup_hdf = os.path.join(tmpdir, "followup.hdf")
                stat0_hdf = os.path.join(tmpdir, "stat0.hdf")
                stat1_hdf = os.path.join(tmpdir, "stat1.hdf")
                rerank_hdf = os.path.join(tmpdir, "rerank.hdf")
                inj_statmap_hdf = os.path.join(tmpdir, "inj_statmap.hdf")
                inj_rerank_hdf = os.path.join(tmpdir, "inj_rerank.hdf")

                with h5py.File(bank_hdf, "w") as hb:
                    hb["mass1"] = np.array([35.0, 60.0], dtype=np.float64)
                    hb["mass2"] = np.array([25.0, 12.0], dtype=np.float64)
                    hb["spin1z"] = np.array([0.1, 0.3], dtype=np.float64)
                    hb["spin2z"] = np.array([0.0, -0.1], dtype=np.float64)
                    hb["template_duration"] = np.array([5.0, 4.0], dtype=np.float64)
                    hb["approximant"] = np.array([b"SEOBNRv5_ROM", b"SEOBNRv5_ROM"])

                # Synthetic 2-det / 3-det statmap with sub-threshold & tail events
                with h5py.File(statmap_hdf, "w") as hs:
                    hs.attrs["ifos"] = " ".join(combo_ifos)
                    hs.attrs["pivot"] = combo_ifos[0]
                    hs.attrs["fixed"] = combo_ifos[1]
                    hs.attrs["timeslide_interval"] = 0.1
                    hs.attrs["background_time"] = 1e7
                    hs.attrs["background_time_exc"] = 9e6
                    hs.attrs["foreground_time"] = 1e5
                    hs.attrs["foreground_time_exc"] = 9e4

                    bg_stats = np.concatenate(
                        [np.linspace(4.0, 7.0, 30), np.linspace(8.2, 11.5, 10)]
                    ).astype(np.float32)
                    fg_stats = np.array([5.5, 9.2, 12.4], dtype=np.float32)

                    for sec, arr, is_fg in (
                        ("background", bg_stats, False),
                        ("background_exc", bg_stats, False),
                        ("foreground", fg_stats, True),
                    ):
                        n_ev = len(arr)
                        hs[f"{sec}/stat"] = arr
                        hs[f"{sec}/template_id"] = np.arange(n_ev, dtype=np.int64) % 2
                        hs[f"{sec}/decimation_factor"] = np.ones(n_ev, dtype=np.float64)
                        hs[f"{sec}/timeslide_id"] = (
                            np.zeros(n_ev, dtype=np.int32)
                            if is_fg
                            else np.arange(1, n_ev + 1, dtype=np.int32)
                        )
                        hs[f"{sec}/ifar"] = np.ones(n_ev, dtype=np.float64)
                        if sec == "foreground":
                            hs[f"{sec}/fap"] = np.ones(n_ev, dtype=np.float64)
                            hs[f"{sec}/ifar_exc"] = np.ones(n_ev, dtype=np.float64)
                            hs[f"{sec}/fap_exc"] = np.ones(n_ev, dtype=np.float64)
                        for ifo_idx, ifo in enumerate(combo_ifos):
                            t_base = 1400001000.0 + np.arange(n_ev) * 5.0
                            if not is_fg and ifo_idx == 1:
                                t_base = t_base + hs[f"{sec}/timeslide_id"][:] * 0.1
                            hs[f"{sec}/{ifo}/time"] = t_base

                # Build float32 --hdf-store strain (near segment edge) & static text PSD
                stores = []
                chans = []
                psd_txts = []
                tc0 = 1400001000.0
                for ifo in combo_ifos:
                    spath = os.path.join(tmpdir, f"store_{ifo}.hdf")
                    ppath = os.path.join(tmpdir, f"psd_{ifo}.txt")
                    chan = f"{ifo}:STRAIN"
                    stores.append(f"{ifo}:{spath}")
                    chans.append(f"{ifo}:{chan}")
                    psd_txts.append(f"{ifo}:{ppath}")
                    n_samp = 300 * 2048
                    rng = np.random.default_rng(10 + combo_ifos.index(ifo))
                    ts = rng.normal(0.0, 1e-21, n_samp).astype(np.float32)
                    with h5py.File(spath, "w") as hf_s:
                        hf_s[f"{chan}/0"] = ts
                        hf_s[f"{chan}/segments/start"] = np.array(
                            [tc0 - 60.0], dtype=np.float64
                        )
                        hf_s[f"{chan}/segments/end"] = np.array(
                            [tc0 - 60.0 + 300.0], dtype=np.float64
                        )
                    # Static PSD ending below Nyquist with zeros below 16 Hz to test sanitization
                    f_txt = np.arange(0.0, 900.0, 0.25)
                    p_txt = np.where(f_txt >= 16.0, 1e-46, 0.0)
                    np.savetxt(ppath, np.column_stack([f_txt, p_txt]))

                subprocess.run(
                    [
                        sys.executable,
                        f_tool,
                        "--statmap-file",
                        statmap_hdf,
                        "--bank-file",
                        bank_hdf,
                        "--min-stat",
                        "8.0",
                        "--output-file",
                        followup_hdf,
                    ],
                    check=True,
                    env=env,
                )
                with h5py.File(followup_hdf, "r") as ff:
                    self.assertIn("times", ff)
                    self.assertIn("keep_mask/foreground", ff)
                    self.assertIn("keep_mask/background_exc", ff)
                    for ifo in combo_ifos:
                        self.assertIn(ifo, ff["times"].dtype.names)

                # Test 2-stride sharded execution with Stage-5 disabled (pass-through)
                for s_idx, out_s in ((0, stat0_hdf), (1, stat1_hdf)):
                    subprocess.run(
                        [
                            sys.executable,
                            s5_tool,
                            "--input-file",
                            followup_hdf,
                            "--start-index",
                            str(s_idx),
                            "--stride",
                            "2",
                            "--output-file",
                            out_s,
                        ],
                        check=True,
                        env=env,
                    )

                combo_str = "".join(combo_ifos)
                subprocess.run(
                    [
                        sys.executable,
                        r_tool,
                        "--stat-files",
                        stat0_hdf,
                        stat1_hdf,
                        "--followup-file",
                        followup_hdf,
                        "--statmap-file",
                        statmap_hdf,
                        "--far-calculation-method",
                        f"{combo_str}:trigger_fit",
                        "--fit-function",
                        f"{combo_str}:exponential",
                        "--fit-threshold",
                        f"{combo_str}:8.0",
                        "--output-file",
                        rerank_hdf,
                    ],
                    check=True,
                    env=env,
                )
                with h5py.File(rerank_hdf, "r") as hr, h5py.File(statmap_hdf, "r") as hs:
                    # Sub-threshold rows untouched; kept rows exact
                    np.testing.assert_allclose(
                        hr["foreground/stat"][:], hs["foreground/stat"][:], atol=1e-5
                    )
                    np.testing.assert_allclose(
                        hr["background_exc/stat"][:],
                        hs["background_exc/stat"][:],
                        atol=1e-5,
                    )
                    self.assertTrue(np.all(np.isfinite(hr["foreground/ifar_exc"][:])))

                # Verify injection --ranking-file rerank path + --hdf-store Stage-5 enabled
                with h5py.File(statmap_hdf, "r") as hs, h5py.File(
                    inj_statmap_hdf, "w"
                ) as hi:
                    for attr_k, attr_v in hs.attrs.items():
                        hi.attrs[attr_k] = attr_v
                    for k_fg, v_fg in hs["foreground"].items():
                        hs.copy(f"foreground/{k_fg}", hi, name=f"foreground/{k_fg}")

                inj_fup = os.path.join(tmpdir, "inj_followup.hdf")
                inj_s5 = os.path.join(tmpdir, "inj_s5.hdf")
                inj_hdf = os.path.join(tmpdir, "inj.hdf")
                inj_samples = FieldArray(
                    1,
                    dtype=[
                        ("mass1", float),
                        ("mass2", float),
                        ("spin1z", float),
                        ("spin2z", float),
                        ("distance", float),
                        ("inclination", float),
                        ("coa_phase", float),
                        ("polarization", float),
                        ("ra", float),
                        ("dec", float),
                        ("tc", float),
                    ],
                )
                inj_samples["mass1"] = 35.0
                inj_samples["mass2"] = 25.0
                inj_samples["spin1z"] = 0.1
                inj_samples["spin2z"] = 0.0
                inj_samples["distance"] = 500.0
                inj_samples["inclination"] = 0.4
                inj_samples["coa_phase"] = 0.2
                inj_samples["polarization"] = 0.5
                inj_samples["ra"] = 1.2
                inj_samples["dec"] = 0.3
                inj_samples["tc"] = tc0 + 5.0
                InjectionSet.write(
                    inj_hdf,
                    inj_samples,
                    static_args={
                        "approximant": "IMRPhenomXHM",
                        "f_lower": 15.0,
                        "f_ref": 15.0,
                    },
                )
                subprocess.run(
                    [
                        sys.executable,
                        f_tool,
                        "--statmap-file",
                        inj_statmap_hdf,
                        "--bank-file",
                        bank_hdf,
                        "--min-stat",
                        "8.0",
                        "--foreground-only",
                        "--output-file",
                        inj_fup,
                    ],
                    check=True,
                    env=env,
                )
                subprocess.run(
                    [
                        sys.executable,
                        s5_tool,
                        "--input-file",
                        inj_fup,
                        "--output-file",
                        inj_s5,
                        "--hdf-store",
                        *stores,
                        "--channel-name",
                        *chans,
                        "--psd-file",
                        *psd_txts,
                        "--injection-file",
                        inj_hdf,
                        "--stage5-tail-entry-floor",
                        "8.0",
                        "--stage5-sky-points",
                        "192",
                    ],
                    check=True,
                    env=env,
                )
                with h5py.File(inj_s5, "r") as hs5:
                    self.assertEqual(int(np.sum(hs5["evaluated"][:])), 2)
                    self.assertIn("delta_ln_B_hm", hs5)
                subprocess.run(
                    [
                        sys.executable,
                        r_tool,
                        "--stat-files",
                        inj_s5,
                        "--followup-file",
                        inj_fup,
                        "--statmap-file",
                        inj_statmap_hdf,
                        "--ranking-file",
                        rerank_hdf,
                        "--far-calculation-method",
                        f"{combo_str}:n_louder",
                        "--output-file",
                        inj_rerank_hdf,
                    ],
                    check=True,
                    env=env,
                )
                with h5py.File(inj_rerank_hdf, "r") as hir:
                    self.assertAlmostEqual(float(hir["foreground/stat"][0]), 5.5, places=4)
                    self.assertGreaterEqual(
                        float(hir["foreground/stat"][1]), 8.0 - 4.0
                    )

                # Verify empty foreground section round-trip in pycbc_apply_rerank
                empty_sm = os.path.join(tmpdir, "empty_sm.hdf")
                empty_fup = os.path.join(tmpdir, "empty_fup.hdf")
                empty_s5 = os.path.join(tmpdir, "empty_s5.hdf")
                empty_out = os.path.join(tmpdir, "empty_out.hdf")
                with h5py.File(statmap_hdf, "r") as hs, h5py.File(empty_sm, "w") as he:
                    for attr_k, attr_v in hs.attrs.items():
                        he.attrs[attr_k] = attr_v
                    for k_fg, v_fg in hs["foreground"].items():
                        if isinstance(v_fg, h5py.Dataset):
                            he.create_dataset(
                                f"foreground/{k_fg}", shape=(0,), dtype=v_fg.dtype
                            )
                        else:
                            for k_sub, v_sub in v_fg.items():
                                he.create_dataset(
                                    f"foreground/{k_fg}/{k_sub}",
                                    shape=(0,),
                                    dtype=v_sub.dtype,
                                )
                subprocess.run(
                    [
                        sys.executable,
                        f_tool,
                        "--statmap-file",
                        empty_sm,
                        "--bank-file",
                        bank_hdf,
                        "--foreground-only",
                        "--output-file",
                        empty_fup,
                    ],
                    check=True,
                    env=env,
                )
                subprocess.run(
                    [
                        sys.executable,
                        s5_tool,
                        "--input-file",
                        empty_fup,
                        "--output-file",
                        empty_s5,
                    ],
                    check=True,
                    env=env,
                )
                subprocess.run(
                    [
                        sys.executable,
                        r_tool,
                        "--stat-files",
                        empty_s5,
                        "--followup-file",
                        empty_fup,
                        "--statmap-file",
                        empty_sm,
                        "--ranking-file",
                        rerank_hdf,
                        "--far-calculation-method",
                        f"{combo_str}:n_louder",
                        "--output-file",
                        empty_out,
                    ],
                    check=True,
                    env=env,
                )
                with h5py.File(empty_out, "r") as heo:
                    self.assertEqual(len(heo["foreground/stat"]), 0)

    def test_banded_ordering_stopping_floor_and_max_stat(self):
        """Verify banded ordering, background stopping floor equivalence, and --max-stat."""
        # 1. Descending band + within-band frame-block/GPS ordering
        stats = np.array([8.0, 15.2, 11.0, 14.5, 8.2, 12.5, 11.8])
        times = np.array([10050.0, 20000.0, 15000.0, 5000.0, 2000.0, 9000.0, 6000.0])
        order = CoherentHMFollowup.order_candidates_banded(
            stats, times, band_edges=(14.0, 12.0, 10.5, 7.5), block_sec=4096.0
        )
        # Band 0 (>=14): (14.5 @ 5000), (15.2 @ 20000)
        # Band 1 [12,14): (12.5 @ 9000)
        # Band 2 [10.5,12): (11.8 @ 6000), (11.0 @ 15000)
        # Band 3 [7.5,10.5): (8.2 @ 2000), (8.0 @ 10050)
        self.assertEqual(list(order), [3, 1, 5, 6, 2, 4, 0])

        # 2. Strictly background-only stopping floor S_floor <= S_target_bg - Delta_max
        bg_only = np.array([7.5, 8.5, 10.0, 12.0, 13.5, 16.0])
        floor_direct = CoherentHMFollowup.compute_symmetric_stopping_floor(
            bg_only, target_bg_stat=12.0, delta_stat_clip=(-4.0, 5.0)
        )
        self.assertAlmostEqual(floor_direct, 7.0, places=6)

        yr_sec = 86400.0 * 365.25
        floor_ifar = CoherentHMFollowup.compute_symmetric_stopping_floor(
            bg_only,
            target_ifar_yr=10.0,
            bg_time_sec=30.0 * yr_sec,
            delta_stat_clip=(-4.0, 5.0),
        )
        # At 30 yr background, top 3 events (>= 12.0) give FAR = 3 / 30yr = 1 / 10yr
        self.assertAlmostEqual(floor_ifar, 7.0, places=6)

        # 3. Direct max_stat and --stage5-max-stat pass-through
        parser = argparse.ArgumentParser()
        CoherentHMFollowup.insert_option_group(parser)
        args = parser.parse_args(
            [
                "--stage5-tail-entry-floor",
                "7.0",
                "--stage5-max-stat",
                "22.0",
                "--stage5-sky-points",
                "192",
            ]
        )
        sc = CoherentHMFollowup.from_cli(args, ["H1", "L1"])
        self.assertEqual(sc.max_stat, 22.0)
        tc = 1400000400.0
        s_hi, p_hi, t_hi = _simulate_network_fd(
            ["H1", "L1"], 40.0, 20.0, 0.0, 0.0, 1.0, 0.2, 0.3, 0.4, 0.5, 500.0, tc
        )
        basis = sc.generate_basis_modes(40.0, 20.0, 0.0, 0.0, 0.125, 15.0, 950.0)
        res_hi = sc.evaluate_candidate(basis, s_hi, p_hi, t_hi, 15.0, 950.0, stage4_stat=23.5)
        self.assertFalse(res_hi["evaluated"])
        self.assertEqual(res_hi["stat5"], 23.5)

        # 4. Exact IFAR equivalence above S_target_bg vs unbounded floor + --max-stat band
        env = os.environ.copy()
        env["PYTHONPATH"] = REPO_ROOT
        env["MF_AUTOTUNE"] = "0"
        f_tool = os.path.join(REPO_ROOT, "bin", "all_sky_search", "pycbc_followup_file")
        s5_tool = os.path.join(
            REPO_ROOT, "bin", "all_sky_search", "pycbc_coinc_stage5_followup"
        )
        r_tool = os.path.join(REPO_ROOT, "bin", "all_sky_search", "pycbc_apply_rerank")

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_hdf = os.path.join(tmpdir, "bank.hdf")
            sm_hdf = os.path.join(tmpdir, "sm.hdf")
            ppath_h = os.path.join(tmpdir, "psd_H1.txt")
            ppath_l = os.path.join(tmpdir, "psd_L1.txt")
            store_h = os.path.join(tmpdir, "store_H1.hdf")
            store_l = os.path.join(tmpdir, "store_L1.hdf")

            with h5py.File(bank_hdf, "w") as hb:
                hb["mass1"] = np.array([35.0], dtype=np.float64)
                hb["mass2"] = np.array([25.0], dtype=np.float64)
                hb["spin1z"] = np.array([0.0], dtype=np.float64)
                hb["spin2z"] = np.array([0.0], dtype=np.float64)
                hb["template_duration"] = np.array([5.0], dtype=np.float64)

            f_txt = np.arange(0.0, 950.0, 0.25)
            np.savetxt(ppath_h, np.column_stack([f_txt, np.where(f_txt >= 15.0, 1e-46, 0.0)]))
            np.savetxt(ppath_l, np.column_stack([f_txt, np.where(f_txt >= 15.0, 1e-46, 0.0)]))

            tc0 = 1400001000.0
            for idx_i, spath in enumerate((store_h, store_l)):
                ifo = ("H1", "L1")[idx_i]
                rng = np.random.default_rng(100 + idx_i)
                with h5py.File(spath, "w") as hs_s:
                    hs_s[f"{ifo}:STRAIN/0"] = rng.normal(0.0, 1e-21, 160 * 2048).astype(np.float32)
                    hs_s[f"{ifo}:STRAIN/segments/start"] = np.array([tc0 - 15.0], dtype=np.float64)
                    hs_s[f"{ifo}:STRAIN/segments/end"] = np.array([tc0 - 15.0 + 160.0], dtype=np.float64)

            bg_stats = np.array([5.0, 6.2, 8.0, 11.2, 13.0, 15.0], dtype=np.float32)
            fg_stats = np.array([5.5, 11.0, 14.0, 24.5], dtype=np.float32)
            with h5py.File(sm_hdf, "w") as hs:
                hs.attrs["ifos"] = "H1 L1"
                hs.attrs["pivot"] = "H1"
                hs.attrs["fixed"] = "L1"
                hs.attrs["timeslide_interval"] = 0.1
                hs.attrs["background_time"] = 1e7
                hs.attrs["background_time_exc"] = 1e7
                hs.attrs["foreground_time"] = 1e5
                hs.attrs["foreground_time_exc"] = 1e5
                for sec, arr, is_fg in (
                    ("background", bg_stats, False),
                    ("background_exc", bg_stats, False),
                    ("foreground", fg_stats, True),
                ):
                    n_ev = len(arr)
                    hs[f"{sec}/stat"] = arr
                    hs[f"{sec}/template_id"] = np.zeros(n_ev, dtype=np.int64)
                    hs[f"{sec}/decimation_factor"] = np.ones(n_ev, dtype=np.float64)
                    hs[f"{sec}/timeslide_id"] = (
                        np.zeros(n_ev, dtype=np.int32)
                        if is_fg
                        else np.arange(1, n_ev + 1, dtype=np.int32)
                    )
                    hs[f"{sec}/ifar"] = np.ones(n_ev, dtype=np.float64)
                    if is_fg:
                        hs[f"{sec}/fap"] = np.ones(n_ev, dtype=np.float64)
                        hs[f"{sec}/ifar_exc"] = np.ones(n_ev, dtype=np.float64)
                        hs[f"{sec}/fap_exc"] = np.ones(n_ev, dtype=np.float64)
                    t_h = tc0 + np.arange(n_ev) * 4.0
                    t_l = t_h + (0.0 if is_fg else hs[f"{sec}/timeslide_id"][:] * 0.1)
                    hs[f"{sec}/H1/time"] = t_h
                    hs[f"{sec}/L1/time"] = t_l

            # Compute stopping floor strictly from background for S_target_bg = 12.0 -> 7.0
            s_floor = CoherentHMFollowup.compute_symmetric_stopping_floor(
                bg_stats, target_bg_stat=12.0, delta_stat_clip=(-4.0, 5.0)
            )
            self.assertAlmostEqual(s_floor, 7.0, places=6)

            def _run_band(tag, min_s, max_s=None):
                fup = os.path.join(tmpdir, f"fup_{tag}.hdf")
                s5 = os.path.join(tmpdir, f"s5_{tag}.hdf")
                out = os.path.join(tmpdir, f"rerank_{tag}.hdf")
                f_cmd = [
                    sys.executable,
                    f_tool,
                    "--statmap-file",
                    sm_hdf,
                    "--bank-file",
                    bank_hdf,
                    "--min-stat",
                    str(min_s),
                    "--output-file",
                    fup,
                ]
                if max_s is not None:
                    f_cmd.extend(["--max-stat", str(max_s)])
                subprocess.run(f_cmd, check=True, env=env)
                s5_cmd = [
                    sys.executable,
                    s5_tool,
                    "--input-file",
                    fup,
                    "--output-file",
                    s5,
                    "--hdf-store",
                    f"H1:{store_h}",
                    f"L1:{store_l}",
                    "--channel-name",
                    "H1:H1:STRAIN",
                    "L1:L1:STRAIN",
                    "--psd-file",
                    f"H1:{ppath_h}",
                    f"L1:{ppath_l}",
                    "--stage5-tail-entry-floor",
                    str(min_s),
                    "--stage5-sky-points",
                    "192",
                ]
                if max_s is not None:
                    s5_cmd.extend(["--stage5-max-stat", str(max_s)])
                subprocess.run(s5_cmd, check=True, env=env)
                subprocess.run(
                    [
                        sys.executable,
                        r_tool,
                        "--stat-files",
                        s5,
                        "--followup-file",
                        fup,
                        "--statmap-file",
                        sm_hdf,
                        "--far-calculation-method",
                        "H1L1:n_louder",
                        "--output-file",
                        out,
                    ],
                    check=True,
                    env=env,
                )
                return fup, out

            _, out_unbounded = _run_band("unbounded", 4.0)
            fup_banded, out_banded = _run_band("banded", s_floor)
            _, out_ceiling = _run_band("ceiling", s_floor, max_s=22.0)

            with h5py.File(fup_banded, "r") as fb:
                # Verify banded followup order is descending across bands
                fup_stats = fb["stat"][:]
                self.assertGreaterEqual(fup_stats[0], 14.0)
                self.assertLess(fup_stats[-1], 10.5)

            with h5py.File(out_unbounded, "r") as hu, h5py.File(out_banded, "r") as hb, h5py.File(out_ceiling, "r") as hc:
                # Exact score and IFAR equivalence for all events >= S_target_bg = 12.0
                for sec in ("foreground", "background_exc"):
                    su = hu[f"{sec}/stat"][:]
                    sb = hb[f"{sec}/stat"][:]
                    iu = hu[f"{sec}/ifar"][:]
                    ib = hb[f"{sec}/ifar"][:]
                    hi_mask = su >= 12.0
                    self.assertTrue(np.any(hi_mask))
                    np.testing.assert_allclose(sb[hi_mask], su[hi_mask], atol=1e-5)
                    np.testing.assert_allclose(ib[hi_mask], iu[hi_mask], rtol=1e-6)

                # --max-stat 22.0 leaves fg[3]=24.5 exact while keeping [7.0, 22.0) rescored
                self.assertAlmostEqual(float(hc["foreground/stat"][3]), 24.5, places=5)
                np.testing.assert_allclose(
                    hc["foreground/stat"][1:3], hb["foreground/stat"][1:3], atol=1e-5
                )

    def test_nan_strain_guard_and_3det_refinement(self):
        """Verify non-finite strain returns cleanly and 3-det 4x4 refinement curbs null residual."""
        tc = 1414586476.8
        sc = CoherentHMFollowup(ifos=["H1", "L1", "V1"], sky_points=768)
        basis = sc.generate_basis_modes(20.0, 18.0, 0.1, 0.0, 0.125, 15.0, 950.0)
        sf, pf, tf = _simulate_network_fd(
            ["H1", "L1", "V1"], 20.0, 18.0, 0.1, 0.0, 2.31, -0.42, 0.5, 0.2, 0.4, 900.0, tc
        )
        res_ok = sc.evaluate_candidate(basis, sf, pf, tf, 15.0, 950.0, stage4_stat=15.0)
        self.assertTrue(res_ok["evaluated"])
        self.assertLess(res_ok["rho_null_22"], 1.5)
        self.assertGreaterEqual(res_ok["stat5"], 15.0)
        self.assertLess(abs(((res_ok["maxl_ra"] - 2.31 + np.pi) % (2.0 * np.pi)) - np.pi), 0.1)
        self.assertLess(abs(res_ok["maxl_dec"] - (-0.42)), 0.1)

        sf_nan = dict(sf)
        arr = sf_nan["L1"].numpy().copy()
        arr[10] = np.nan
        sf_nan["L1"] = FrequencySeries(arr, delta_f=sf_nan["L1"].delta_f, epoch=sf_nan["L1"].epoch)
        res_nan = sc.evaluate_candidate(basis, sf_nan, pf, tf, 15.0, 950.0, stage4_stat=11.25)
        self.assertFalse(res_nan["evaluated"])
        self.assertAlmostEqual(res_nan["stat5"], 11.25, places=6)
        self.assertEqual(res_nan["delta_stat"], 0.0)

    def test_strong_hm_gap_relaxation_and_glitch_suppression(self):
        """Verify gap_cut relaxes for genuine strong-HM signals while blocking incoherent glitches."""
        tc = 1398500300.0
        sc = CoherentHMFollowup(ifos=["H1", "L1"], sky_points=768)
        basis = sc.generate_basis_modes(60.0, 12.0, 0.4, 0.0, 0.125, 15.0, 950.0)
        sf, pf, tf = _simulate_network_fd(
            ["H1", "L1"], 60.0, 12.0, 0.4, 0.0, 0.9, 0.3, 0.6, 1.25, 0.5, 450.0, tc
        )
        probe = sc.evaluate_candidate(basis, sf, pf, tf, 15.0, 950.0, stage4_stat=None)
        self.assertGreaterEqual(probe["delta_ln_B_hm"], 3.5)
        self.assertGreaterEqual(probe["rho_coh_hm"] - probe["rho_incoh_22"], 1.5)

        # Simulate (2,2)-template chisq depression pushing gap = 1.5 > gap_cut (0.5)
        s4_depressed = probe["rho_incoh_22"] - 1.5
        res_hm = sc.evaluate_candidate(basis, sf, pf, tf, 15.0, 950.0, stage4_stat=s4_depressed)
        self.assertGreater(res_hm["delta_stat"], 0.0)

        # Incoherent single-detector glitch (zero L1) stays blocked even at identical gap = 1.5
        sf_glitch = dict(sf)
        sf_glitch["L1"] = FrequencySeries(
            np.zeros_like(sf["L1"].numpy()), delta_f=sf["L1"].delta_f, epoch=sf["L1"].epoch
        )
        probe_g = sc.evaluate_candidate(basis, sf_glitch, pf, tf, 15.0, 950.0, stage4_stat=None)
        res_g = sc.evaluate_candidate(
            basis, sf_glitch, pf, tf, 15.0, 950.0, stage4_stat=probe_g["rho_incoh_22"] - 1.5
        )
        self.assertLessEqual(res_g["delta_stat"], 0.0)


if __name__ == "__main__":
    unittest.main()
