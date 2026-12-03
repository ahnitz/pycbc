"""Unit tests for PR 6 followup-only-ifos persistence, calibration, 1DET exclusion, and chisq_dof guards."""

import os
import subprocess
import sys
import tempfile
import types
import unittest

import h5py
import numpy as np

from pycbc.events import EventManager, EventManagerMultiDet, ranking, stat
from pycbc.io.hdf import SingleDetTriggers, get_chisq_from_file_choice

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class _DummyTemplate:
    def __init__(self, template_hash, duration=1.0):
        self.template_hash = template_hash
        self.template_duration = duration
        self.mass1 = 30.0
        self.mass2 = 30.0
        self.spin1z = 0.0
        self.spin2z = 0.0


def _make_event_opt(ifo=None):
    opt = types.SimpleNamespace(
        channel_name=f"{ifo or 'V1'}:STRAIN",
        sample_rate=2048.0,
        gps_start_time=1000,
        gps_end_time=1100,
        segment_start_pad=0,
        segment_end_pad=0,
        trig_start_time=1000,
        trig_end_time=1100,
        psdvar_segment=None,
        autochi_number_points=0,
        autochi_onesided=None,
    )
    if ifo is not None:
        return types.SimpleNamespace(
            sample_rate={ifo: 2048.0},
            gps_start_time={ifo: 1000},
            gps_end_time={ifo: 1100},
            segment_start_pad={ifo: 0},
            segment_end_pad={ifo: 0},
            trig_start_time={ifo: 1000},
            trig_end_time={ifo: 1100},
            psdvar_segment=None,
            autochi_number_points=0,
            autochi_onesided=None,
        )
    return opt


class TestPR6FollowupFixes(unittest.TestCase):
    """Focused tests for PR 6 follow-up-only IFO remediation."""

    def test_event_manager_persists_followup_and_guards_chisq_dof(self):
        """EventManager and EventManagerMultiDet persist is_followup, followup_time, and chisq_dof=0."""
        cols = [
            "time_index",
            "snr",
            "sigmasq",
            "chisq",
            "chisq_dof",
            "bank_chisq",
            "bank_chisq_dof",
            "cont_chisq",
            "cont_chisq_dof",
            "is_followup",
        ]
        dtypes = [
            int,
            np.complex64,
            np.float32,
            np.float32,
            int,
            np.float32,
            int,
            np.float32,
            int,
            np.uint8,
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            sngl_hdf = os.path.join(tmpdir, "v1.hdf")
            mgr = EventManager(_make_event_opt(), cols, dtypes)
            mgr.ifo = "V1"
            mgr.followup_time = np.array([25.0, 50.0], dtype=np.float64)
            mgr.new_template(tmplt=_DummyTemplate(111))
            mgr.add_template_events(
                cols,
                [
                    np.array([1024, 2048]),
                    np.array([4.0 + 0j, 8.0 + 0j], dtype=np.complex64),
                    np.array([1.0, 1.0], dtype=np.float32),
                    np.array([0.0, 14.0], dtype=np.float32),
                    np.array([-100, 14], dtype=int),
                    np.array([0.0, 0.0], dtype=np.float32),
                    np.array([0, 0], dtype=int),
                    np.array([0.0, 0.0], dtype=np.float32),
                    np.array([0, 0], dtype=int),
                    np.array([1, 0], dtype=np.uint8),
                ],
            )
            mgr.finalize_template_events()
            mgr.finalize_events()
            mgr.write_events(sngl_hdf)

            with h5py.File(sngl_hdf, "r") as hf:
                np.testing.assert_array_equal(hf["V1/is_followup"][:], [1, 0])
                np.testing.assert_array_equal(hf["V1/chisq_dof"][:], [0, 8])
                np.testing.assert_allclose(hf["V1/search/followup_time"][:], [25.0, 50.0])

            # MultiDet manager also persists is_followup and maps chisq_dof=-100 -> 0
            multi_hdf = os.path.join(tmpdir, "multi.hdf")
            md_cols = [*cols, "ifo"]
            md_dtypes = [*dtypes, int]
            md_mgr = EventManagerMultiDet(
                _make_event_opt(ifo="V1"), ["V1"], md_cols, md_dtypes
            )
            md_mgr.new_template(tmplt=_DummyTemplate(222), sigmasq={"V1": 1.0})
            md_mgr.add_template_events_to_ifo(
                "V1",
                md_cols,
                [
                    np.array([1024]),
                    np.array([4.0 + 0j], dtype=np.complex64),
                    np.array([1.0], dtype=np.float32),
                    np.array([0.0], dtype=np.float32),
                    np.array([-100], dtype=int),
                    np.array([0.0], dtype=np.float32),
                    np.array([0], dtype=int),
                    np.array([0.0], dtype=np.float32),
                    np.array([0], dtype=int),
                    np.array([1], dtype=np.uint8),
                    np.array([md_mgr.ifo_dict["V1"]], dtype=int),
                ],
            )
            md_mgr.finalize_template_events(perform_coincidence=False)
            md_mgr.finalize_events()
            md_mgr.write_events(multi_hdf)
            with h5py.File(multi_hdf, "r") as hf:
                np.testing.assert_array_equal(hf["V1/is_followup"][:], [1])
                np.testing.assert_array_equal(hf["V1/chisq_dof"][:], [0])

    def test_2det_followup_partition_excludes_fup_fup_pairs(self):
        """2-det H1V1 coinc_findtrigs covers slides disjointly and excludes fup+fup."""
        script_path = os.path.join(
            REPO_ROOT, "bin", "all_sky_search", "pycbc_coinc_findtrigs"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank.hdf")
            trig_path = os.path.join(tmpdir, "trigs.hdf")
            out_path = os.path.join(tmpdir, "coinc.hdf")
            with h5py.File(bank_path, "w") as bf:
                bf["template_hash"] = np.array([12345], dtype=np.int64)
                bf["mass1"] = np.array([30.0], dtype=np.float64)
                bf["mass2"] = np.array([30.0], dtype=np.float64)
                bf["spin1z"] = np.array([0.0], dtype=np.float64)
                bf["spin2z"] = np.array([0.0], dtype=np.float64)
                bf.attrs["parameters"] = np.array(
                    [b"mass1", b"mass2", b"spin1z", b"spin2z"]
                )

            # 1) H1(prim=100.0) + V1(fup=105.0) -> Partition 0, slide=-50
            # 2) H1(fup=205.0) + V1(prim=200.0) -> Partition 1, slide=+50
            # 3) H1(prim=300.0) + V1(prim=300.0) -> Partition 0 only, slide=0
            # 4) H1(fup=400.0) + V1(fup=400.0) -> excluded
            ifo_rows = {
                "H1": ([100.0, 205.0, 300.0, 400.0], [0, 1, 0, 1]),
                "V1": ([105.0, 200.0, 300.0, 400.0], [1, 0, 0, 1]),
            }
            with h5py.File(trig_path, "w") as tf:
                ref_dt = h5py.special_dtype(ref=h5py.RegionReference)
                for ifo, (times_list, fup_list) in ifo_rows.items():
                    n = len(times_list)
                    grp = tf.create_group(ifo)
                    cols = {
                        "end_time": np.array(times_list, dtype=np.float64),
                        "snr": np.full(n, 8.0, dtype=np.float32),
                        "coa_phase": np.zeros(n, dtype=np.float32),
                        "chisq": np.full(n, 14.0, dtype=np.float32),
                        "chisq_dof": np.full(n, 8, dtype=np.int32),
                        "sigmasq": np.full(n, 1.0, dtype=np.float32),
                        "is_followup": np.array(fup_list, dtype=np.uint8),
                        "template_hash": np.full(n, 12345, dtype=np.int64),
                        "template_id": np.zeros(n, dtype=np.int64),
                    }
                    for cname, arr in cols.items():
                        ds = grp.create_dataset(cname, data=arr)
                        rds = grp.create_dataset(
                            f"{cname}_template", (1,), dtype=ref_dt
                        )
                        rds[0] = ds.regionref[0:n]
                    grp["template_boundaries"] = np.array([0, n], dtype=np.int64)
                    sgrp = grp.create_group("search")
                    sgrp["start_time"] = np.array([50], dtype=np.int64)
                    sgrp["end_time"] = np.array([450], dtype=np.int64)
                    sgrp["non_threshold_time"] = np.array([25.0], dtype=np.float64)

            subprocess.run(
                [
                    sys.executable,
                    script_path,
                    "--trigger-files",
                    trig_path,
                    "--template-bank",
                    bank_path,
                    "--pivot-ifo",
                    "H1",
                    "--fixed-ifo",
                    "V1",
                    "--ranking-statistic",
                    "quadsum",
                    "--sngl-ranking",
                    "newsnr",
                    "--timeslide-interval",
                    "0.1",
                    "--coinc-threshold",
                    "0.01",
                    "--loudest-keep-values",
                    "[0:1]",
                    "--output-file",
                    out_path,
                ],
                check=True,
            )
            with h5py.File(out_path, "r") as cf:
                found = {
                    (round(float(ht), 1), round(float(vt), 1), int(sl))
                    for ht, vt, sl in zip(
                        cf["H1/time"][:],
                        cf["V1/time"][:],
                        cf["timeslide_id"][:],
                        strict=True,
                    )
                }
                self.assertEqual(len(cf["timeslide_id"][:]), 3)
                self.assertEqual(
                    found,
                    {(100.0, 105.0, -50), (205.0, 200.0, 50), (300.0, 300.0, 0)},
                )

    def test_3det_followup_partition_recovers_all_primary_states(self):
        """3-det H1L1V1 recovers (fup, fup, prim), stays disjoint, excludes (fup, fup, fup)."""
        script_path = os.path.join(
            REPO_ROOT, "bin", "all_sky_search", "pycbc_coinc_findtrigs"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank.hdf")
            trig_path = os.path.join(tmpdir, "trigs.hdf")
            out_path = os.path.join(tmpdir, "coinc.hdf")
            with h5py.File(bank_path, "w") as bf:
                bf["template_hash"] = np.array([12345], dtype=np.int64)
                bf["mass1"] = np.array([30.0], dtype=np.float64)
                bf["mass2"] = np.array([30.0], dtype=np.float64)
                bf["spin1z"] = np.array([0.0], dtype=np.float64)
                bf["spin2z"] = np.array([0.0], dtype=np.float64)
                bf.attrs["parameters"] = np.array(
                    [b"mass1", b"mass2", b"spin1z", b"spin2z"]
                )

            # Partition 0: (H1=prim@100, L1=fup@105, V1=fup@105) -> slide=-50
            # Partition 1: (H1=fup@205, L1=prim@200, V1=fup@205) -> slide=+50
            # Partition 2: (H1=fup@305, L1=fup@300, V1=prim@300) -> slide=+50
            # Partition 0 (non-dup): (H1=prim@400, L1=prim@400, V1=fup@400) -> slide=0
            # Excluded: (H1=fup@500, L1=fup@500, V1=fup@500)
            ifo_rows = {
                "H1": ([100.0, 205.0, 305.0, 400.0, 500.0], [0, 1, 1, 0, 1]),
                "L1": ([105.0, 200.0, 300.0, 400.0, 500.0], [1, 0, 1, 0, 1]),
                "V1": ([105.0, 205.0, 300.0, 400.0, 500.0], [1, 1, 0, 1, 1]),
            }
            with h5py.File(trig_path, "w") as tf:
                ref_dt = h5py.special_dtype(ref=h5py.RegionReference)
                for ifo, (times_list, fup_list) in ifo_rows.items():
                    n = len(times_list)
                    grp = tf.create_group(ifo)
                    cols = {
                        "end_time": np.array(times_list, dtype=np.float64),
                        "snr": np.full(n, 8.0, dtype=np.float32),
                        "coa_phase": np.zeros(n, dtype=np.float32),
                        "chisq": np.full(n, 14.0, dtype=np.float32),
                        "chisq_dof": np.full(n, 8, dtype=np.int32),
                        "sigmasq": np.full(n, 1.0, dtype=np.float32),
                        "is_followup": np.array(fup_list, dtype=np.uint8),
                        "template_hash": np.full(n, 12345, dtype=np.int64),
                        "template_id": np.zeros(n, dtype=np.int64),
                    }
                    for cname, arr in cols.items():
                        ds = grp.create_dataset(cname, data=arr)
                        rds = grp.create_dataset(
                            f"{cname}_template", (1,), dtype=ref_dt
                        )
                        rds[0] = ds.regionref[0:n]
                    grp["template_boundaries"] = np.array([0, n], dtype=np.int64)
                    sgrp = grp.create_group("search")
                    sgrp["start_time"] = np.array([50], dtype=np.int64)
                    sgrp["end_time"] = np.array([550], dtype=np.int64)
                    sgrp["non_threshold_time"] = np.array([25.0], dtype=np.float64)

            subprocess.run(
                [
                    sys.executable,
                    script_path,
                    "--trigger-files",
                    trig_path,
                    "--template-bank",
                    bank_path,
                    "--pivot-ifo",
                    "H1",
                    "--fixed-ifo",
                    "L1",
                    "--ranking-statistic",
                    "quadsum",
                    "--sngl-ranking",
                    "newsnr",
                    "--timeslide-interval",
                    "0.1",
                    "--coinc-threshold",
                    "0.01",
                    "--loudest-keep-values",
                    "[0:1]",
                    "--output-file",
                    out_path,
                ],
                check=True,
            )
            with h5py.File(out_path, "r") as cf:
                found = {
                    (
                        round(float(ht), 1),
                        round(float(lt), 1),
                        round(float(vt), 1),
                        int(sl),
                    )
                    for ht, lt, vt, sl in zip(
                        cf["H1/time"][:],
                        cf["L1/time"][:],
                        cf["V1/time"][:],
                        cf["timeslide_id"][:],
                        strict=True,
                    )
                }
                self.assertEqual(len(cf["timeslide_id"][:]), 4)
                self.assertEqual(
                    found,
                    {
                        (100.0, 105.0, 105.0, -50),
                        (205.0, 200.0, 205.0, 50),
                        (305.0, 300.0, 300.0, 50),
                        (400.0, 400.0, 400.0, 0),
                    },
                )

    def test_exp_fit_effective_time_and_rayleigh_lognoiserate(self):
        """ExpFitStatistic uses per-template effective_time and supports Rayleigh PDF."""
        with tempfile.TemporaryDirectory() as tmpdir:
            fit_h1 = os.path.join(tmpdir, "H1-FIT.hdf")
            fit_v1 = os.path.join(tmpdir, "V1-FIT.hdf")
            for path, ifo, fit_fn, thresh, alpha, eff_t in (
                (fit_h1, "H1", b"exponential", 6.0, 5.5, None),
                (fit_v1, "V1", b"rayleigh", 4.5, 1.0, [200.0, 800.0]),
            ):
                with h5py.File(path, "w") as hf:
                    hf["template_id"] = np.array([0, 1], dtype=np.int64)
                    hf["count_above_thresh"] = np.array([20.0, 80.0], dtype=np.float64)
                    hf["count_in_template"] = np.array([100.0, 400.0], dtype=np.float64)
                    hf["fit_coeff"] = np.array([alpha, alpha], dtype=np.float64)
                    hf["median_sigma"] = np.array([100.0, 100.0], dtype=np.float64)
                    if eff_t is not None:
                        hf["effective_time"] = np.array(eff_t, dtype=np.float64)
                        hf.attrs["analysis_time"] = 1.0e6  # intentionally mismatched
                    else:
                        hf.attrs["analysis_time"] = 1000.0
                    hf.attrs["stat_threshold"] = thresh
                    hf.attrs["fit_function"] = fit_fn
                    hf.attrs["ifo"] = ifo.encode()
                    hf.attrs["stat"] = f"{ifo}-fit_coeffs"

            est = stat.ExpFitStatistic(
                "newsnr",
                files=[fit_h1, fit_v1],
                ifos=["H1", "V1"],
                normalize_fit_rate=True,
                sensitive_volume=False,
                phasetd=False,
                chirp_mass=False,
                kde=False,
                dq=False,
            )
            # Both templates in V1 have rate = 20/200 = 80/800 = 0.1 Hz (ignores 1e6 scalar attr)
            np.testing.assert_allclose(
                est.fits_by_tid["V1"]["smoothed_rate_above_thresh"], [0.1, 0.1]
            )
            trigs = {
                "ifo": "V1",
                "template_id": np.array([0, 1]),
                "snr": np.array([4.5, 6.0], dtype=np.float32),
                "chisq": np.array([0.0, 14.0], dtype=np.float32),
                "chisq_dof": np.array([0, 8], dtype=np.int32),
            }
            got = est.lognoiserate(trigs)
            expected = np.array(
                [
                    np.log(1.0 * 4.5) + np.log(0.1),
                    -0.5 * 1.0 * (6.0**2 - 4.5**2) + np.log(1.0 * 6.0) + np.log(0.1),
                ],
                dtype=np.float32,
            )
            np.testing.assert_allclose(got, expected, rtol=1e-5)

    def test_fit_by_template_and_sngls_findtrigs_followup_handling(self):
        """fit_by_template uses followup_time for V1, primary-only for H1; sngls_findtrigs drops followups."""
        fbt_script = os.path.join(
            REPO_ROOT, "bin", "all_sky_search", "pycbc_fit_sngls_by_template"
        )
        fop_script = os.path.join(
            REPO_ROOT, "bin", "all_sky_search", "pycbc_fit_sngls_over_multiparam"
        )
        sngl_script = os.path.join(
            REPO_ROOT, "bin", "all_sky_search", "pycbc_sngls_findtrigs"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank.hdf")
            trig_path = os.path.join(tmpdir, "trigs.hdf")
            fbt_v1 = os.path.join(tmpdir, "v1_fbt.hdf")
            fop_v1 = os.path.join(tmpdir, "v1_fop.hdf")
            fbt_h1 = os.path.join(tmpdir, "h1_fbt.hdf")
            sngl_v1 = os.path.join(tmpdir, "v1_sngls.hdf")
            sngl_h1 = os.path.join(tmpdir, "h1_sngls.hdf")

            with h5py.File(bank_path, "w") as bf:
                bf["template_hash"] = np.array([101, 102], dtype=np.int64)
                bf["mass1"] = np.array([20.0, 40.0], dtype=np.float64)
                bf["mass2"] = np.array([20.0, 40.0], dtype=np.float64)
                bf["spin1z"] = np.array([0.0, 0.0], dtype=np.float64)
                bf["spin2z"] = np.array([0.0, 0.0], dtype=np.float64)
                bf.attrs["parameters"] = np.array(
                    [b"mass1", b"mass2", b"spin1z", b"spin2z"]
                )

            with h5py.File(trig_path, "w") as tf:
                ref_dt = h5py.special_dtype(ref=h5py.RegionReference)
                # H1 has 1 primary and 1 follow-up trigger; V1 has only follow-up triggers
                for ifo, snrs, tids, fups, has_ft in (
                    ("H1", [7.0, 7.5], [0, 0], [0, 1], False),
                    ("V1", [5.0, 5.5, 6.0], [0, 0, 1], [1, 1, 1], True),
                ):
                    n = len(snrs)
                    grp = tf.create_group(ifo)
                    cols = {
                        "end_time": np.linspace(100.0, 120.0, n),
                        "snr": np.array(snrs, dtype=np.float32),
                        "coa_phase": np.zeros(n, dtype=np.float32),
                        "chisq": np.full(n, 14.0, dtype=np.float32),
                        "chisq_dof": np.full(n, 8, dtype=np.int32),
                        "sigmasq": np.full(n, 1.0, dtype=np.float32),
                        "is_followup": np.array(fups, dtype=np.uint8),
                        "template_hash": np.array([101 if t == 0 else 102 for t in tids], dtype=np.int64),
                        "template_id": np.array(tids, dtype=np.int64),
                    }
                    for cname, arr in cols.items():
                        ds = grp.create_dataset(cname, data=arr)
                        rds = grp.create_dataset(
                            f"{cname}_template", (2,), dtype=ref_dt
                        )
                        b0 = int(np.sum(np.array(tids) == 0))
                        rds[0] = ds.regionref[0:b0]
                        rds[1] = ds.regionref[b0:n]
                    b0 = int(np.sum(np.array(tids) == 0))
                    grp["template_boundaries"] = np.array([0, b0], dtype=np.int64)
                    sgrp = grp.create_group("search")
                    sgrp["start_time"] = np.array([50], dtype=np.int64)
                    sgrp["end_time"] = np.array([1050], dtype=np.int64)
                    if has_ft:
                        sgrp["followup_time"] = np.array([20.0, 40.0], dtype=np.float64)

            subprocess.run(
                [
                    sys.executable,
                    fbt_script,
                    "--trigger-file",
                    trig_path,
                    "--bank-file",
                    bank_path,
                    "--ifo",
                    "V1",
                    "--fit-function",
                    "rayleigh",
                    "--stat-threshold",
                    "4.5",
                    "--sngl-ranking",
                    "newsnr",
                    "--output",
                    fbt_v1,
                ],
                check=True,
            )
            with h5py.File(fbt_v1, "r") as fh:
                np.testing.assert_allclose(fh["effective_time"][:], [20.0, 40.0])
                np.testing.assert_array_equal(fh["count_above_thresh"][:], [2, 1])

            subprocess.run(
                [
                    sys.executable,
                    fop_script,
                    "--template-fit-file",
                    fbt_v1,
                    "--bank-file",
                    bank_path,
                    "--fit-param",
                    "mtotal",
                    "--log-param",
                    "False",
                    "--smoothing-width",
                    "100.0",
                    "--smoothing-method",
                    "distance_weighted",
                    "--output-fits-by-template",
                    "--output",
                    fop_v1,
                ],
                check=True,
            )
            with h5py.File(fop_v1, "r") as fh:
                self.assertIn("effective_time", fh)
                self.assertIn("fit_by_template/effective_time", fh)
                self.assertTrue(np.all(fh["effective_time"][:] > 0.0))

            subprocess.run(
                [
                    sys.executable,
                    fbt_script,
                    "--trigger-file",
                    trig_path,
                    "--bank-file",
                    bank_path,
                    "--ifo",
                    "H1",
                    "--fit-function",
                    "exponential",
                    "--stat-threshold",
                    "6.0",
                    "--sngl-ranking",
                    "newsnr",
                    "--output",
                    fbt_h1,
                ],
                check=True,
            )
            with h5py.File(fbt_h1, "r") as fh:
                # Only primary trigger (is_followup == 0) counted for H1
                np.testing.assert_array_equal(fh["count_above_thresh"][:], [1, 0])
                self.assertNotIn("effective_time", fh)
                self.assertAlmostEqual(float(fh.attrs["analysis_time"]), 1000.0)

            for ifo, out_sngl, exp_len in (("V1", sngl_v1, 0), ("H1", sngl_h1, 1)):
                subprocess.run(
                    [
                        sys.executable,
                        sngl_script,
                        "--trigger-files",
                        trig_path,
                        "--ifo",
                        ifo,
                        "--template-bank",
                        bank_path,
                        "--ranking-statistic",
                        "quadsum",
                        "--sngl-ranking",
                        "newsnr",
                        "--output-file",
                        out_sngl,
                    ],
                    check=True,
                )
                with h5py.File(out_sngl, "r") as sf:
                    self.assertEqual(len(sf["stat"][:]), exp_len)

    def test_chisq_dof_guards_eliminate_zero_and_sentinel(self):
        """ranking, SingleDetTriggers, and page_coincinfo/snglinfo guard chisq_dof <= 1."""
        trigs = {
            "snr": np.array([8.0, 9.0], dtype=np.float32),
            "chisq": np.array([0.0, 14.0], dtype=np.float32),
            "chisq_dof": np.array([0, 8], dtype=np.int32),
            "sg_chisq": np.array([1.0, 1.0], dtype=np.float32),
            "cont_chisq": np.array([0.0, 0.0], dtype=np.float32),
            "cont_chisq_dof": np.array([0, 0], dtype=np.int32),
            "psd_var_val": np.array([1.0, 1.0], dtype=np.float32),
        }
        for key in (
            "newsnr",
            "newsnr_sgveto",
            "newsnr_sgveto_autochisq",
            "newsnr_sgveto_psdvar",
            "newsnr_sgveto_psdvar_scaled",
        ):
            vals = ranking.get_sngls_ranking_from_trigs(trigs, key)
            self.assertTrue(np.all(np.isfinite(vals)))
            self.assertAlmostEqual(float(vals[0]), 8.0, places=5)

        choice_trigs = {
            "chisq": np.array([0.0, 0.0, 0.0, 14.0], dtype=np.float32),
            "chisq_dof": np.array([0, 1, -49, 8], dtype=np.int32),
            "cont_chisq": np.array([0.0, 0.5, 0.0, 1.0], dtype=np.float32),
            "cont_chisq_dof": np.array([0, 1, -1, 1], dtype=np.int32),
            "bank_chisq": np.array([0.0, 2.0, 0.0, 4.0], dtype=np.float32),
            "bank_chisq_dof": np.array([0, 2, 0, 2], dtype=np.int32),
        }
        np.testing.assert_allclose(
            get_chisq_from_file_choice(choice_trigs, "traditional"),
            [1.0, 1.0, 1.0, 1.0],
        )
        np.testing.assert_allclose(
            get_chisq_from_file_choice(choice_trigs, "cont"),
            [1.0, 0.5, 1.0, 1.0],
        )
        np.testing.assert_allclose(
            get_chisq_from_file_choice(choice_trigs, "bank"),
            [1.0, 1.0, 1.0, 2.0],
        )
        np.testing.assert_allclose(
            get_chisq_from_file_choice(choice_trigs, "max_bank_cont_trad"),
            [1.0, 1.0, 1.0, 2.0],
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            sngl_hdf = os.path.join(tmpdir, "sngl.hdf")
            bank_hdf = os.path.join(tmpdir, "bank.hdf")
            statmap_hdf = os.path.join(tmpdir, "statmap.hdf")
            coinc_html = os.path.join(tmpdir, "coincinfo.html")
            sngl_html = os.path.join(tmpdir, "snglinfo.html")

            with h5py.File(bank_hdf, "w") as bf:
                bf["mass1"] = np.array([30.0], dtype=np.float32)
                bf["mass2"] = np.array([30.0], dtype=np.float32)
                bf["spin1z"] = np.array([0.0], dtype=np.float32)
                bf["spin2z"] = np.array([0.0], dtype=np.float32)

            with h5py.File(sngl_hdf, "w") as sf:
                grp = sf.create_group("V1")
                grp["snr"] = np.array([4.0], dtype=np.float32)
                grp["coa_phase"] = np.array([0.0], dtype=np.float32)
                grp["chisq"] = np.array([0.0], dtype=np.float32)
                grp["chisq_dof"] = np.array([0], dtype=np.int32)
                grp["template_id"] = np.array([0], dtype=np.int32)
                grp["template_duration"] = np.array([1.0], dtype=np.float32)
                grp["end_time"] = np.array([1010.0], dtype=np.float64)
                grp["search/start_time"] = np.array([1000.0], dtype=np.float64)
                grp["search/end_time"] = np.array([1100.0], dtype=np.float64)

            sdt = SingleDetTriggers(sngl_hdf, "V1", bank_file=bank_hdf)
            np.testing.assert_allclose(sdt.rchisq, [1.0])

            with h5py.File(statmap_hdf, "w") as mf:
                mf.attrs["ifos"] = "V1"
                fg = mf.create_group("foreground")
                fg["stat"] = np.array([5.0], dtype=np.float32)
                fg["ifar"] = np.array([1.0], dtype=np.float64)
                fg["fap"] = np.array([0.5], dtype=np.float64)
                fg["ifar_exc"] = np.array([1.0], dtype=np.float64)
                fg["fap_exc"] = np.array([0.5], dtype=np.float64)
                fg["template_id"] = np.array([0], dtype=np.int32)
                fg["V1/time"] = np.array([1010.0], dtype=np.float64)
                fg["V1/trigger_id"] = np.array([0], dtype=np.int64)

            coinc_script = os.path.join(
                REPO_ROOT, "bin", "minifollowups", "pycbc_page_coincinfo"
            )
            subprocess.run(
                [
                    sys.executable,
                    coinc_script,
                    "--statmap-file",
                    statmap_hdf,
                    "--statmap-file-subspace-name",
                    "foreground",
                    "--single-trigger-files",
                    sngl_hdf,
                    "--bank-file",
                    bank_hdf,
                    "--trigger-id",
                    "0",
                    "--ranking-statistic",
                    "quadsum",
                    "--sngl-ranking",
                    "newsnr",
                    "--output-file",
                    coinc_html,
                ],
                check=True,
            )
            with open(coinc_html, encoding="utf-8") as fh:
                html_text = fh.read()
            self.assertNotIn("-0.00", html_text)
            self.assertNotIn("-49", html_text)
            self.assertIn("--", html_text)

            snglinfo_script = os.path.join(
                REPO_ROOT, "bin", "minifollowups", "pycbc_page_snglinfo"
            )
            subprocess.run(
                [
                    sys.executable,
                    snglinfo_script,
                    "--single-trigger-file",
                    sngl_hdf,
                    "--bank-file",
                    bank_hdf,
                    "--instrument",
                    "V1",
                    "--trigger-id",
                    "0",
                    "--ranking-statistic",
                    "quadsum",
                    "--sngl-ranking",
                    "newsnr",
                    "--output-file",
                    sngl_html,
                ],
                check=True,
            )
            with open(sngl_html, encoding="utf-8") as fh:
                shtml = fh.read()
            self.assertNotIn("-0.00", shtml)
            self.assertNotIn("-49", shtml)
            self.assertIn("--", shtml)

    def test_coinc_mergetrigs_sums_followup_time(self):
        """pycbc_coinc_mergetrigs sums search/followup_time and preserves is_followup."""
        script_path = os.path.join(
            REPO_ROOT, "bin", "all_sky_search", "pycbc_coinc_mergetrigs"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            bank_hdf = os.path.join(tmpdir, "bank.hdf")
            trig1 = os.path.join(tmpdir, "v1_a.hdf")
            trig2 = os.path.join(tmpdir, "v1_b.hdf")
            merged = os.path.join(tmpdir, "v1_merged.hdf")
            with h5py.File(bank_hdf, "w") as bf:
                bf["template_hash"] = np.array([101, 202], dtype=np.int64)
            for path, t0, thash, ftime, is_fup in (
                (trig1, 1000.0, [101], [10.0, 20.0], [1]),
                (trig2, 2000.0, [202], [5.0, 15.0], [0]),
            ):
                with h5py.File(path, "w") as tf:
                    tf.attrs["detector"] = "V1"
                    grp = tf.create_group("V1")
                    grp["snr"] = np.array([6.0], dtype=np.float32)
                    grp["template_hash"] = np.array(thash, dtype=np.int64)
                    grp["end_time"] = np.array([t0 + 1.0], dtype=np.float64)
                    grp["is_followup"] = np.array(is_fup, dtype=np.uint8)
                    grp["search/start_time"] = np.array([t0], dtype=np.float64)
                    grp["search/end_time"] = np.array([t0 + 100.0], dtype=np.float64)
                    grp["search/followup_time"] = np.array(ftime, dtype=np.float64)
            subprocess.run(
                [
                    sys.executable,
                    script_path,
                    "--trigger-files",
                    trig1,
                    trig2,
                    "--bank-file",
                    bank_hdf,
                    "--ifo",
                    "V1",
                    "--output-file",
                    merged,
                ],
                check=True,
            )
            with h5py.File(merged, "r") as mf:
                np.testing.assert_allclose(mf["V1/search/followup_time"][:], [15.0, 35.0])
                np.testing.assert_array_equal(mf["V1/is_followup"][:], [1, 0])

            # Zero-trigger edge case for followup-only IFOs should still produce valid output
            empty1 = os.path.join(tmpdir, "v1_empty_a.hdf")
            empty2 = os.path.join(tmpdir, "v1_empty_b.hdf")
            empty_merged = os.path.join(tmpdir, "v1_empty_merged.hdf")
            for path, t0, ftime in (
                (empty1, 3000.0, [2.0, 4.0]),
                (empty2, 4000.0, [3.0, 6.0]),
            ):
                with h5py.File(path, "w") as tf:
                    tf.attrs["detector"] = "V1"
                    grp = tf.create_group("V1")
                    grp["search/start_time"] = np.array([t0], dtype=np.float64)
                    grp["search/end_time"] = np.array([t0 + 100.0], dtype=np.float64)
                    grp["search/followup_time"] = np.array(ftime, dtype=np.float64)
            subprocess.run(
                [
                    sys.executable,
                    script_path,
                    "--trigger-files",
                    empty1,
                    empty2,
                    "--bank-file",
                    bank_hdf,
                    "--ifo",
                    "V1",
                    "--output-file",
                    empty_merged,
                ],
                check=True,
            )
            with h5py.File(empty_merged, "r") as mf:
                np.testing.assert_allclose(mf["V1/search/followup_time"][:], [5.0, 10.0])
                np.testing.assert_array_equal(mf["V1/template_boundaries"][:], [0, 0])
                self.assertEqual(len(mf["V1/template_id"][:]), 0)

    def test_fit_over_multiparam_multifile_tophat_and_backward_compat(self):
        """Multi-file smooth_tophat cumsum, NaN median_sigma, and legacy HDF compatibility."""
        fbt_script = os.path.join(
            REPO_ROOT, "bin", "all_sky_search", "pycbc_fit_sngls_by_template"
        )
        fop_script = os.path.join(
            REPO_ROOT, "bin", "all_sky_search", "pycbc_fit_sngls_over_multiparam"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            bank_hdf = os.path.join(tmpdir, "bank.hdf")
            fit_a = os.path.join(tmpdir, "fit_a.hdf")
            fit_b = os.path.join(tmpdir, "fit_b.hdf")
            fop_out = os.path.join(tmpdir, "fop_tophat.hdf")
            with h5py.File(bank_hdf, "w") as bf:
                bf["template_hash"] = np.array([101, 202], dtype=np.int64)
                bf["mass1"] = np.array([10.0, 50.0], dtype=np.float32)
                bf["mass2"] = np.array([10.0, 50.0], dtype=np.float32)
                bf["spin1z"] = np.array([0.0, 0.0], dtype=np.float32)
                bf["spin2z"] = np.array([0.0, 0.0], dtype=np.float32)
                bf["template_duration"] = np.array([0.2, 2.0], dtype=np.float64)

            for path, n_above, eff_t, med_sig in (
                (fit_a, [2, 6], [10.0, 20.0], [100.0, np.nan]),
                (fit_b, [4, 10], [30.0, 60.0], [200.0, 400.0]),
            ):
                with h5py.File(path, "w") as hf:
                    hf.attrs["ifo"] = b"V1"
                    hf.attrs["fit_function"] = b"rayleigh"
                    hf.attrs["sngl_stat"] = "newsnr"
                    hf.attrs["stat_threshold"] = 4.5
                    hf.attrs["analysis_time"] = float(np.mean(eff_t))
                    hf["template_id"] = np.array([0, 1], dtype=np.int64)
                    hf["count_above_thresh"] = np.array(n_above, dtype=np.float64)
                    hf["count_in_template"] = np.array(n_above, dtype=np.float64)
                    hf["fit_coeff"] = np.array([1.0, 1.0], dtype=np.float64)
                    hf["effective_time"] = np.array(eff_t, dtype=np.float64)
                    hf["median_sigma"] = np.array(med_sig, dtype=np.float64)

            subprocess.run(
                [
                    sys.executable,
                    fop_script,
                    "--template-fit-file",
                    fit_a,
                    fit_b,
                    "--bank-file",
                    bank_hdf,
                    "--fit-param",
                    "mtotal",
                    "--log-param",
                    "False",
                    "--smoothing-width",
                    "5.0",
                    "--smoothing-method",
                    "smooth_tophat",
                    "--output",
                    fop_out,
                ],
                check=True,
            )
            with h5py.File(fop_out, "r") as of:
                # Width 0.1 keeps templates [0] and [1] separate: averages over (fit_a, fit_b)
                np.testing.assert_allclose(of["count_above_thresh"][:], [3.0, 8.0])
                np.testing.assert_allclose(of["effective_time"][:], [20.0, 40.0])
                np.testing.assert_allclose(of["median_sigma"][:], [150.0, 400.0])
                self.assertAlmostEqual(float(of.attrs["analysis_time"]), 30.0)

            # Backward compatibility on legacy trigger HDF lacking is_followup/followup_time
            legacy_trig = os.path.join(tmpdir, "legacy_h1.hdf")
            legacy_fbt = os.path.join(tmpdir, "legacy_fbt.hdf")
            legacy_fop = os.path.join(tmpdir, "legacy_fop.hdf")
            with h5py.File(legacy_trig, "w") as tf:
                ref_dt = h5py.special_dtype(ref=h5py.RegionReference)
                grp = tf.create_group("H1")
                tids = np.array([0, 0, 1, 1], dtype=np.int32)
                snrs = np.array([6.5, 7.5, 6.2, 7.8], dtype=np.float32)
                times = np.array([1010.0, 1020.0, 1030.0, 1040.0], dtype=np.float64)
                chisq = np.array([14.0, 14.0, 14.0, 14.0], dtype=np.float32)
                dof = np.array([8, 8, 8, 8], dtype=np.int32)
                sigmasq = np.array([1.0, 1.0, 1.0, 1.0], dtype=np.float32)
                for name, arr in (
                    ("template_id", tids),
                    ("snr", snrs),
                    ("end_time", times),
                    ("chisq", chisq),
                    ("chisq_dof", dof),
                    ("sigmasq", sigmasq),
                ):
                    ds = grp.create_dataset(name, data=arr)
                    rds = grp.create_dataset(f"{name}_template", (2,), dtype=ref_dt)
                    rds[0] = ds.regionref[0:2]
                    rds[1] = ds.regionref[2:4]
                grp["template_boundaries"] = np.array([0, 2], dtype=np.int64)
                grp["search/start_time"] = np.array([1000.0], dtype=np.float64)
                grp["search/end_time"] = np.array([1500.0], dtype=np.float64)

            subprocess.run(
                [
                    sys.executable,
                    fbt_script,
                    "--trigger-file",
                    legacy_trig,
                    "--bank-file",
                    bank_hdf,
                    "--ifo",
                    "H1",
                    "--sngl-ranking",
                    "newsnr",
                    "--stat-threshold",
                    "6.0",
                    "--fit-function",
                    "exponential",
                    "--output",
                    legacy_fbt,
                ],
                check=True,
            )
            subprocess.run(
                [
                    sys.executable,
                    fop_script,
                    "--template-fit-file",
                    legacy_fbt,
                    "--bank-file",
                    bank_hdf,
                    "--fit-param",
                    "mtotal",
                    "--log-param",
                    "False",
                    "--smoothing-width",
                    "200.0",
                    "--smoothing-method",
                    "smooth_tophat",
                    "--output",
                    legacy_fop,
                ],
                check=True,
            )
            with h5py.File(legacy_fop, "r") as lf:
                self.assertNotIn("effective_time", lf)
                self.assertAlmostEqual(float(lf.attrs["analysis_time"]), 500.0)
            st_legacy = stat.ExpFitStatistic(
                "newsnr",
                files=[legacy_fop],
                ifos=["H1"],
                normalize_fit_rate=True,
                sensitive_volume=False,
                phasetd=False,
                chirp_mass=False,
                kde=False,
                dq=False,
            )
            logr = st_legacy.lognoiserate(
                {
                    "ifo": "H1",
                    "snr": np.array([7.0], dtype=np.float32),
                    "chisq": np.array([14.0], dtype=np.float32),
                    "chisq_dof": np.array([8], dtype=np.int32),
                    "template_id": np.array([0]),
                }
            )
            self.assertTrue(np.all(np.isfinite(logr)))

    def test_plotting_guards_for_empty_splits_and_skipped_chisq(self):
        """split_binned handles empty splits and page_coinc_snrchi handles empty/zero-DOF chisq."""
        repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        binned_script = os.path.join(
            repo_root, "bin/all_sky_search/pycbc_fit_sngls_split_binned"
        )
        coinc_snrchi_script = os.path.join(
            repo_root, "bin/plotting/pycbc_page_coinc_snrchi"
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_hdf = os.path.join(tmpdir, "bank.hdf")
            sngl_hdf = os.path.join(tmpdir, "sngl.hdf")
            inj_trig_hdf = os.path.join(tmpdir, "inj_trig.hdf")
            coinc_hdf = os.path.join(tmpdir, "coinc.hdf")
            inj_find_hdf = os.path.join(tmpdir, "injfind.hdf")
            binned_png = os.path.join(tmpdir, "binned.png")
            coinc_png = os.path.join(tmpdir, "coinc_snrchi.png")

            # Two templates in separate (eta, chi_eff) splits where only one has >thresh triggers
            with h5py.File(bank_hdf, "w") as bf:
                bf["mass1"] = np.array([20.0, 30.0], dtype=np.float32)
                bf["mass2"] = np.array([20.0, 5.0], dtype=np.float32)
                bf["spin1z"] = np.array([-0.5, 0.5], dtype=np.float32)
                bf["spin2z"] = np.array([-0.5, 0.5], dtype=np.float32)
                bf["approximant"] = np.array(["TaylorF2", "TaylorF2"], dtype="S16")

            with h5py.File(sngl_hdf, "w") as sf:
                g = sf.create_group("V1")
                g["snr"] = np.array([4.5, 7.2, 8.1, 4.6], dtype=np.float32)
                g["chisq"] = np.array([0.0, 14.0, 14.0, 0.0], dtype=np.float32)
                g["chisq_dof"] = np.array([0, 8, 8, 0], dtype=np.int32)
                g["cont_chisq"] = np.array([0.0, 0.0, 0.0, 0.0], dtype=np.float32)
                g["cont_chisq_dof"] = np.array([0, 0, 0, 0], dtype=np.int32)
                g["sg_chisq"] = np.array([1.0, 1.0, 1.0, 1.0], dtype=np.float32)
                g["coa_phase"] = np.array([0.0, 0.0, 0.0, 0.0], dtype=np.float32)
                g["end_time"] = np.array([1010.0, 1020.0, 1030.0, 1040.0], dtype=np.float64)
                g["template_id"] = np.array([0, 0, 0, 1], dtype=np.int32)
                g["template_boundaries"] = np.array([0, 3, 4], dtype=np.int64)
                g["search/start_time"] = np.array([1000.0], dtype=np.float64)
                g["search/end_time"] = np.array([1100.0], dtype=np.float64)

            subprocess.run(
                [
                    sys.executable,
                    binned_script,
                    "--trigger-file",
                    sngl_hdf,
                    "--bank-file",
                    bank_hdf,
                    "--ifo",
                    "V1",
                    "--sngl-ranking",
                    "newsnr",
                    "--fit-function",
                    "rayleigh",
                    "--stat-fit-threshold",
                    "6.0",
                    "--plot-lower-stat-limit",
                    "6.0",
                    "--prune-number",
                    "0",
                    "--split-param-one",
                    "eta",
                    "--split-one-nbins",
                    "2",
                    "--split-one-spacing",
                    "linear",
                    "--split-param-two",
                    "chi_eff",
                    "--split-two-nbins",
                    "2",
                    "--split-two-spacing",
                    "linear",
                    "--bin-param",
                    "mtotal",
                    "--num-bins",
                    "1",
                    "--bin-spacing",
                    "linear",
                    "--output-file",
                    binned_png,
                ],
                check=True,
            )
            self.assertTrue(os.path.getsize(binned_png) > 0)

            with h5py.File(inj_trig_hdf, "w") as itf:
                g = itf.create_group("V1")
                g["snr"] = np.array([7.5], dtype=np.float32)
                g["chisq"] = np.array([14.0], dtype=np.float32)
                g["chisq_dof"] = np.array([8], dtype=np.int32)
                g["cont_chisq"] = np.array([1.0], dtype=np.float32)
                g["cont_chisq_dof"] = np.array([1], dtype=np.int32)
                g["end_time"] = np.array([1020.0], dtype=np.float64)
                g["template_id"] = np.array([0], dtype=np.int32)
                g["template_boundaries"] = np.array([0, 1, 1], dtype=np.int64)
                g["search/start_time"] = np.array([1000.0], dtype=np.float64)
                g["search/end_time"] = np.array([1100.0], dtype=np.float64)

            with h5py.File(coinc_hdf, "w") as cf:
                cf.attrs["ifos"] = "H1 V1"
                bex = cf.create_group("background_exc")
                bex["V1/trigger_id"] = np.array([], dtype=np.int64)

            with h5py.File(inj_find_hdf, "w") as iff:
                fav = iff.create_group("found_after_vetoes")
                fav["V1/trigger_id"] = np.array([0], dtype=np.int64)
                fav["injection_index"] = np.array([0], dtype=np.int64)
                inj = iff.create_group("injections")
                inj["distance"] = np.array([100.0], dtype=np.float32)
                inj["ra"] = np.array([0.5], dtype=np.float32)
                inj["dec"] = np.array([0.2], dtype=np.float32)
                inj["polarization"] = np.array([0.0], dtype=np.float32)
                inj["tc"] = np.array([1020.0], dtype=np.float64)
                inj["inclination"] = np.array([0.3], dtype=np.float32)
                inj["mass1"] = np.array([20.0], dtype=np.float32)
                inj["mass2"] = np.array([20.0], dtype=np.float32)
                inj["spin1z"] = np.array([0.0], dtype=np.float32)
                inj["spin2z"] = np.array([0.0], dtype=np.float32)

            subprocess.run(
                [
                    sys.executable,
                    coinc_snrchi_script,
                    "--chisq-choice",
                    "cont",
                    "--found-injection-file",
                    inj_find_hdf,
                    "--single-injection-file",
                    inj_trig_hdf,
                    "--coinc-statistic-file",
                    coinc_hdf,
                    "--single-trigger-file",
                    sngl_hdf,
                    "--ifo",
                    "V1",
                    "--newsnr-contours",
                    "5",
                    "7",
                    "--output-file",
                    coinc_png,
                ],
                check=True,
            )
            self.assertTrue(os.path.getsize(coinc_png) > 0)


if __name__ == "__main__":
    unittest.main()
