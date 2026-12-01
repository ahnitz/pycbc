"""Unit tests for bounded timeslide coincidence and multi-detector trigger reading."""

import os
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np

from pycbc.events import coinc, significance
from pycbc.io.hdf import ReadByTemplate
from pycbc.results.layout import two_column_layout
from pycbc.workflow.core import File as WorkflowFile


class TestBoundedCoincidence(unittest.TestCase):
    """Test bounded timeslide coincidence and multi-detector trigger reading."""

    def test_time_coincidence_max_slide(self):
        """Verify time_coincidence restricts slides to |slide| <= max_slide."""
        t1 = np.array([100.0, 200.0])
        t2 = np.array([100.0, 100.5, 102.0])

        # Unbounded: slides at -20, -5, 0 (from t1=100) and 980, 995, 1000 (from t1=200)
        _, _, slide_all = coinc.time_coincidence(t1, t2, window=0.01, slide_step=0.1)
        self.assertEqual(set(slide_all.tolist()), {-20, -5, 0, 980, 995, 1000})

        # Bounded to max_slide = 10 -> slides outside [-10, 10] are excluded
        _, _, slide = coinc.time_coincidence(
            t1, t2, window=0.01, slide_step=0.1, max_slide=10
        )
        self.assertEqual(set(slide.tolist()), {-5, 0})
        self.assertTrue(np.all(np.abs(slide) <= 10))

        # Foreground only (max_slide = 0)
        idx1_z, idx2_z, slide_z = coinc.time_coincidence(
            t1, t2, window=0.01, slide_step=0.1, max_slide=0
        )
        self.assertEqual(slide_z.tolist(), [0])
        self.assertEqual(idx1_z.tolist(), [0])
        self.assertEqual(idx2_z.tolist(), [0])

    def test_time_multi_coincidence_max_slide(self):
        """Verify time_multi_coincidence forwards max_slide to pairwise coincidence."""
        times = {
            "H1": np.array([100.0, 200.0]),
            "L1": np.array([100.0, 100.5, 102.0]),
            "V1": np.array([100.0, 105.0, 110.0]),
        }
        ids, slide = coinc.time_multi_coincidence(
            times, slide_step=0.1, slop=0.01, pivot="L1", fixed="H1", max_slide=10
        )
        self.assertTrue(np.all(np.abs(slide) <= 10))
        self.assertEqual(set(slide.tolist()), {0, 5})
        self.assertEqual(len(ids), 3)

    def test_read_by_template_multi_ifo_file(self):
        """Verify ReadByTemplate selects the requested IFO from a combined trigger file."""
        with tempfile.TemporaryDirectory() as tmpdir:
            trig_path = os.path.join(tmpdir, "combined.hdf")
            with h5py.File(trig_path, "w") as tf:
                for ifo, snr_val in (("H1", 6.5), ("L1", 7.5)):
                    grp = tf.create_group(ifo)
                    dset = grp.create_dataset(
                        "snr", data=np.array([snr_val], dtype=np.float32)
                    )
                    ref_dt = h5py.special_dtype(ref=h5py.RegionReference)
                    ref_ds = grp.create_dataset("snr_template", (1,), dtype=ref_dt)
                    ref_ds[0] = dset.regionref[0:1]
                    sgrp = grp.create_group("search")
                    sgrp["start_time"] = np.array([90], dtype=np.int64)
                    sgrp["end_time"] = np.array([110], dtype=np.int64)

            rbt_l1 = ReadByTemplate(trig_path, ifo="L1")
            self.assertEqual(rbt_l1.ifo, "L1")
            np.testing.assert_allclose(rbt_l1.get_data("snr", 0), [7.5])

    def test_bounded_background_time_and_decimation_scaling(self):
        """Verify bounded timeslide duration and non-divisible decimation weights."""
        # Two disjoint 500 s coinc segments -> 1000 s foreground time
        c_start = np.array([1000.0, 2000.0])
        c_end = np.array([1500.0, 2500.0])
        max_slide = 12
        ts_interval = 0.1
        offsets = np.arange(1, max_slide + 1) * ts_interval
        bg_time = 2.0 * float(
            coinc.timeslide_durations(c_start, c_start, c_end, c_end, offsets).sum()
        )
        # Each slide s loses s * 0.1 s per disjoint segment (2 segments)
        expected_bg = 2.0 * sum(1000.0 - 2.0 * s * ts_interval for s in range(1, 13))
        self.assertAlmostEqual(bg_time, expected_bg, places=6)

        # Non-divisible decimation factor F=5 on max_slide=12 keeps 2*(12//5)=4 slides
        # out of 24; exact weight 12 / (12 // 5) = 6.0 recovers the full-slide rate
        factor = 5
        eff_weight = max_slide / (max_slide // factor)
        self.assertAlmostEqual(eff_weight, 6.0)
        _, fg_far, _ = significance.get_far(
            np.array([8.0, 9.0, 10.0, 11.0]),
            np.array([8.5]),
            np.full(4, eff_weight),
            bg_time,
        )
        self.assertAlmostEqual(float(fg_far[0]), (3 * eff_weight + 1.0) / bg_time)

    def test_two_column_layout_custom_filename_preserves_dir(self):
        """Verify two_column_layout embeds target directory when filename is given."""
        with tempfile.TemporaryDirectory() as tmpdir:
            target_dir = os.path.join(tmpdir, "subsection")
            os.makedirs(target_dir)
            out_well = os.path.join(tmpdir, "well_custom.html")
            wf_file = WorkflowFile("H1", "TEST_PLOT", (1000, 100), "test.png")
            two_column_layout(target_dir, [(wf_file,)], filename=out_well)
            with open(out_well, encoding="utf-8") as fh:
                content = fh.read()
            self.assertIn(os.path.join(target_dir, "test.png"), content)

    def test_page_ifar_bounded_timeslide_decimation(self):
        """Verify pycbc_page_ifar bounds slides and aligns with decimation_factor."""
        script_path = os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
            "bin",
            "plotting",
            "pycbc_page_ifar",
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            trig_path = os.path.join(tmpdir, "statmap.hdf")
            out_png = os.path.join(tmpdir, "ifar.png")
            with h5py.File(trig_path, "w") as fp:
                fp.attrs["ifos"] = "H1 L1"
                fp.attrs["timeslide_interval"] = 0.1
                fp.attrs["foreground_time"] = 2000.0
                fp.attrs["background_time"] = 600000.0
                fp.attrs["max_timeslide_id"] = 150
                seg = fp.create_group("segments/H1L1")
                seg["start"] = np.array([0.0, 1000000.0])
                seg["end"] = np.array([1000.0, 1001000.0])
                bg = fp.create_group("background")
                bg["timeslide_id"] = np.array([-100, 100], dtype=np.int64)
                bg["ifar"] = np.array([0.5, 1.0], dtype=np.float64)
                fg = fp.create_group("foreground")
                fg["ifar"] = np.array([2.0], dtype=np.float64)

            env = os.environ.copy()
            env["MPLBACKEND"] = "Agg"
            res = subprocess.run(
                [
                    sys.executable,
                    script_path,
                    "--trigger-file",
                    trig_path,
                    "--output-file",
                    out_png,
                    "--decimation-factor",
                    "100",
                    "--open-box",
                ],
                env=env,
                capture_output=True,
                text=True,
                timeout=30,
                check=False,
            )
            self.assertEqual(res.returncode, 0, msg=res.stderr)
            self.assertTrue(os.path.isfile(out_png))
            # Both -100 and +100 slides must be plotted (0 empty slides)
            with open(out_png, "rb") as fh:
                png_bytes = fh.read()
            self.assertIn(b"2 time slides plotted", png_bytes)
            self.assertIn(b"0 of the plotted slides have zero events", png_bytes)

    def test_pycbc_coinc_findtrigs_followup_partition(self):
        """Verify 3-detector H1L1V1 is_followup partitioning locks V1 to the
        follow-up detector without double-counting dual-primary triggers.
        """
        script_path = os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
            "bin",
            "all_sky_search",
            "pycbc_coinc_findtrigs",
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

            # Construct disjoint 3-det test cases across one template:
            # 1) t~100: H1 primary (100.0), L1 fup (105.0), V1 fup (105.0) -> slide=-50
            # 2) t~200: L1 primary (200.0), H1 fup (205.0), V1 fup (205.0) -> slide=+50
            #    plus decoy V1 at 200.0 (zero-lag with L1) that must NOT match H1(205.0)
            # 3) t~300: H1 primary (300.0), L1 primary (300.0), V1 fup (300.0) -> 0
            # 4) t~400: H1 primary (400.0), L1 primary (402.0), V1 fup (402.0) -> -20
            ifo_rows = {
                "H1": (
                    [100.0, 205.0, 300.0, 400.0],
                    [0, 1, 0, 0],
                ),
                "L1": (
                    [105.0, 200.0, 300.0, 402.0],
                    [1, 0, 0, 0],
                ),
                "V1": (
                    [105.0, 200.0, 205.0, 300.0, 402.0],
                    [1, 1, 1, 1, 1],
                ),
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

            res = subprocess.run(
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
                capture_output=True,
                text=True,
                timeout=30,
                check=False,
            )
            self.assertEqual(res.returncode, 0, msg=res.stderr)
            with h5py.File(out_path, "r") as cf:
                slides = cf["timeslide_id"][:]
                h1_t = cf["H1/time"][:]
                l1_t = cf["L1/time"][:]
                v1_t = cf["V1/time"][:]
                found = {
                    (
                        round(float(h_t), 1),
                        round(float(l_t), 1),
                        round(float(v_t), 1),
                        int(slide_id),
                    )
                    for h_t, l_t, v_t, slide_id in zip(
                        h1_t, l1_t, v1_t, slides, strict=True
                    )
                }
                expected = {
                    (100.0, 105.0, 105.0, -50),
                    (205.0, 200.0, 205.0, 50),
                    (300.0, 300.0, 300.0, 0),
                    (400.0, 402.0, 402.0, -20),
                }
                self.assertEqual(len(slides), 4)
                self.assertEqual(found, expected)


if __name__ == "__main__":
    unittest.main()
