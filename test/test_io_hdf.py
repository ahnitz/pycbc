import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from utils import parse_args_cpu_only, simple_exit

from pycbc.io.hdf import HFile

parse_args_cpu_only("io.hdf")


class TestIOHDF(unittest.TestCase):
    def test_hfile_select_basic_and_premask(self):
        """Test HFile.select basic selection, premask as indices/boolean."""
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "select.hdf")
            with HFile(p, "w") as f:
                f.create_dataset("x", data=np.arange(10, dtype=np.int64))
                f.create_dataset("y", data=np.arange(10, dtype=np.int64) * 2)

            with HFile(p, "r") as f:
                # simple select on x > 5
                idxs, (xs,) = f.select(lambda x: x > 5, "x")
                np.testing.assert_array_equal(idxs, np.flatnonzero(np.arange(10) > 5))
                np.testing.assert_array_equal(xs, np.arange(6, 10))

                # premask as boolean array (only first 5 allowed)
                premask = np.zeros(10, dtype=bool)
                premask[:5] = True
                idxs2, _ = f.select(lambda x: x > 1, "x", premask=premask)
                # only indices 2,3,4 should survive
                np.testing.assert_array_equal(
                    idxs2, np.array([2, 3, 4], dtype=np.uint64)
                )

                # premask as indices array
                premask_idx = np.array([7, 8, 9], dtype=int)
                idxs3, _ = f.select(lambda x: x > 7, "x", premask=premask_idx)
                # only index 8,9 pass (x>7) while premask restricts to 7,8,9
                # -> final global indices 8 and 9
                np.testing.assert_array_equal(idxs3, np.array([8, 9], dtype=np.uint64))

    def test_hfile_select_mismatched_lengths_raises(self):
        """If datasets have different lengths, select should raise error."""
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "badlen.hdf")
            with HFile(p, "w") as f:
                f.create_dataset("a", data=np.arange(5))
                f.create_dataset("b", data=np.arange(6))

            with HFile(p, "r") as f, self.assertRaises(RuntimeError):
                f.select(lambda a, b: a > 0, "a", "b")  # noqa: ARG005

    def test_filedata_mask_and_get_column(self):
        """Test FileData.mask and get_column with a simple filter_func."""
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "filedata.hdf")
            # create file with single top-level group for FileData auto-select
            with HFile(p, "w") as f:
                grp = f.create_group("grp")
                grp.create_dataset("a", data=np.arange(8))
                grp.create_dataset("b", data=np.arange(8) * 10)

            # Use the FileData class from the module under test
            from pycbc.io.hdf import FileData

            fdata = FileData(p)

            # Before setting filter_func, accessing mask should raise
            with self.assertRaises(RuntimeError):
                _ = fdata.mask

            # Now set a filter function that references 'a'
            fdata.filter_func = "self.a > 4"
            # Access mask and column
            m = fdata.mask
            self.assertTrue(isinstance(m, np.ndarray) and m.dtype == bool)
            col = fdata.get_column("a")
            # Should return only values > 4
            np.testing.assert_array_equal(col, np.array([5, 6, 7]))

    def test_dictarray_save_and_reload(self):
        """Test DictArray.save writes datasets and they can be reloaded."""
        from pycbc.io.hdf import DictArray

        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "dictarray.hdf")
            data = {"a": np.array([1, 2, 3]), "b": np.array([4, 5, 6])}
            da = DictArray(data=data)
            # ensure attrs exist to satisfy save implementation
            da.attrs = {"test": "yes"}
            da.save(p)

            # open and verify datasets
            with HFile(p, "r") as f:
                np.testing.assert_array_equal(f["a"][:], data["a"])
                np.testing.assert_array_equal(f["b"][:], data["b"])
                self.assertIn("test", f.attrs)

    def test_datafromfiles_get_column_concat(self):
        """Test DataFromFiles concatenates columns from multiple files."""
        from pycbc.io.hdf import DataFromFiles

        with tempfile.TemporaryDirectory() as td:
            p1 = os.path.join(td, "f1.hdf")
            p2 = os.path.join(td, "f2.hdf")

            # Create two files each with a single top-level group 'grp'
            with HFile(p1, "w") as f:
                g = f.create_group("grp")
                g.create_dataset("val", data=np.array([1, 2, 3]))

            with HFile(p2, "w") as f:
                g = f.create_group("grp")
                g.create_dataset("val", data=np.array([4, 5]))

            dff = DataFromFiles([p1, p2], group="grp")
            res = dff.get_column("val")
            np.testing.assert_array_equal(res, np.array([1, 2, 3, 4, 5]))

    def test_dictarray_select_copy_vs_inplace(self):
        """Test DictArray.select with inplace=False and inplace=True."""
        from pycbc.io.hdf import DictArray

        # 1. Default copy (inplace=False)
        data = {"a": np.array([10, 20, 30, 40]), "b": np.array([100, 200, 300, 400])}
        da = DictArray(data=data)
        da_sub = da.select([1, 3])
        self.assertIsNot(da_sub, da)
        np.testing.assert_array_equal(da_sub.a, np.array([20, 40]))
        np.testing.assert_array_equal(da_sub.data["b"], np.array([200, 400]))
        # Original remains untouched
        self.assertEqual(len(da), 4)
        np.testing.assert_array_equal(da.a, np.array([10, 20, 30, 40]))

        # 2. Inplace mutation (inplace=True)
        ret = da.select([0, 2], inplace=True)
        self.assertIs(ret, da)
        self.assertEqual(len(da), 2)
        np.testing.assert_array_equal(da.a, np.array([10, 30]))
        np.testing.assert_array_equal(da.data["b"], np.array([100, 300]))

    def test_dictarray_remove_copy_vs_inplace(self):
        """Test DictArray.remove with copy, inplace, and empty index."""
        from pycbc.io.hdf import DictArray

        # 1. Default copy (inplace=False)
        da = DictArray(data={"a": np.array([1, 2, 3, 4, 5])})
        da_rem = da.remove([1, 3])
        self.assertIsNot(da_rem, da)
        np.testing.assert_array_equal(da_rem.a, np.array([1, 3, 5]))
        self.assertEqual(len(da), 5)

        # 2. Inplace mutation (inplace=True)
        ret = da.remove([0, 4], inplace=True)
        self.assertIs(ret, da)
        self.assertEqual(len(da), 3)
        np.testing.assert_array_equal(da.a, np.array([2, 3, 4]))

        # 3. Inplace remove with empty index
        ret_empty = da.remove([], inplace=True)
        self.assertIs(ret_empty, da)
        self.assertEqual(len(da), 3)

    def test_singledettriggers_apply_mask_scalar_and_empty(self):
        """Test SingleDetTriggers.apply_mask with scalar and empty indices."""
        from pycbc.io.hdf import SingleDetTriggers

        sdt = SingleDetTriggers.__new__(SingleDetTriggers)
        sdt.ntriggers = 5
        sdt.mask = None

        # 1. Apply mask with list of indices
        sdt.apply_mask([0, 2, 4])
        self.assertEqual(int(sdt.mask_size), 3)

        # 2. Apply scalar index (such as stat.argsort()[0] in page_snglinfo)
        sdt.apply_mask(np.int64(1))
        self.assertEqual(int(sdt.mask_size), 1)
        self.assertTrue(sdt.mask[2])

        # 3. Apply empty list index on fresh object
        sdt2 = SingleDetTriggers.__new__(SingleDetTriggers)
        sdt2.ntriggers = 5
        sdt2.mask = None
        sdt2.apply_mask([])
        self.assertEqual(int(sdt2.mask_size), 0)

    def _write_context_trig_file(self, path, snrs, template_ids, end_times, boundaries):
        n = len(snrs)
        with HFile(path, "w") as hf:
            grp = hf.create_group("H1")
            grp.create_dataset("snr", data=np.asarray(snrs, dtype=np.float32))
            grp.create_dataset("chisq", data=np.full(n, 2.0, dtype=np.float32))
            grp.create_dataset("chisq_dof", data=np.full(n, 2, dtype=np.int32))
            grp.create_dataset("sg_chisq", data=np.ones(n, dtype=np.float32))
            grp.create_dataset("cont_chisq", data=np.ones(n, dtype=np.float32))
            grp.create_dataset("cont_chisq_dof", data=np.ones(n, dtype=np.int32))
            grp.create_dataset("hollow_rate_tid", data=np.zeros(n, dtype=np.float32))
            grp.create_dataset(
                "hollow_rate_tid_same", data=np.zeros(n, dtype=np.float32)
            )
            grp.create_dataset("hollow_min_lr_hi", data=np.zeros(n, dtype=np.float32))
            grp.create_dataset(
                "time_reversed_asym", data=np.full(n, 2.0, dtype=np.float32)
            )
            grp.create_dataset(
                "end_time", data=np.asarray(end_times, dtype=np.float64)
            )
            grp.create_dataset(
                "template_id", data=np.asarray(template_ids, dtype=np.int32)
            )
            grp.create_dataset(
                "template_boundaries", data=np.asarray(boundaries, dtype=np.int32)
            )

    def test_singledettriggers_ranking_kwargs(self):
        """Test ranking_kwargs propagation into filter_rank and get_ranking."""
        from pycbc.io.hdf import SingleDetTriggers

        with tempfile.TemporaryDirectory() as td:
            trig_path = os.path.join(td, "trigs.hdf")
            self._write_context_trig_file(
                trig_path,
                snrs=[7.0, 7.5, 8.0],
                template_ids=[0, 0, 0],
                end_times=[100.0, 101.0, 102.0],
                boundaries=[0],
            )
            # Without b2_offset=4.0, tra=2.0 suppresses snr<=8.0 below 6.0
            default_trigs = SingleDetTriggers(
                trig_path,
                "H1",
                filter_rank="newsnr_sgveto_autochisq_context",
                filter_threshold=6.0,
            )
            self.assertEqual(int(default_trigs.mask_size), 0)

            # With b2_offset=4.0, all triggers survive filter_rank and get_ranking
            offset_trigs = SingleDetTriggers(
                trig_path,
                "H1",
                filter_rank="newsnr_sgveto_autochisq_context",
                filter_threshold=6.0,
                ranking_kwargs={"b2_offset": 4.0},
            )
            self.assertEqual(int(offset_trigs.mask_size), 3)
            vals = offset_trigs.get_ranking("newsnr_sgveto_autochisq_context")
            self.assertTrue(np.all(vals > 6.0))
            override_vals = offset_trigs.get_ranking(
                "newsnr_sgveto_autochisq_context", b2_offset=0.0
            )
            self.assertTrue(np.all(override_vals < 6.0))

    def test_split_binned_forwards_statistic_keywords(self):
        """Verify pycbc_fit_sngls_split_binned forwards --statistic-keywords."""
        repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
        script_path = os.path.join(
            repo_root, "bin", "all_sky_search", "pycbc_fit_sngls_split_binned"
        )
        with tempfile.TemporaryDirectory() as td:
            trig_path = os.path.join(td, "trigs.hdf")
            bank_path = os.path.join(td, "bank.hdf")
            out_path = os.path.join(td, "out.png")
            self._write_context_trig_file(
                trig_path,
                snrs=[7.0, 7.0, 7.5, 8.0, 8.2, 8.5],
                template_ids=[0, 1, 1, 1, 1, 2],
                end_times=[99.0, 100.0, 101.0, 102.0, 103.0, 104.0],
                boundaries=[0, 1, 5],
            )
            with HFile(bank_path, "w") as bf:
                bf.create_dataset(
                    "mass1", data=np.array([10.0, 20.0, 30.0], dtype=np.float32)
                )
                bf.create_dataset(
                    "mass2", data=np.array([10.0, 15.0, 10.0], dtype=np.float32)
                )
                bf.create_dataset(
                    "spin1z", data=np.array([0.0, 0.1, 0.2], dtype=np.float32)
                )
                bf.create_dataset(
                    "spin2z", data=np.array([0.0, 0.1, 0.2], dtype=np.float32)
                )

            env = os.environ.copy()
            env["PYTHONPATH"] = (
                f"{repo_root}{os.pathsep}{env['PYTHONPATH']}"
                if env.get("PYTHONPATH")
                else repo_root
            )
            proc = subprocess.run(
                [
                    sys.executable,
                    script_path,
                    "--trigger-file",
                    trig_path,
                    "--bank-file",
                    bank_path,
                    "--output-file",
                    out_path,
                    "--ifo",
                    "H1",
                    "--bin-param",
                    "mtotal",
                    "--num-bins",
                    "1",
                    "--bin-spacing",
                    "linear",
                    "--split-param-one",
                    "eta",
                    "--split-one-nbins",
                    "1",
                    "--split-param-two",
                    "chi_eff",
                    "--split-two-nbins",
                    "1",
                    "--stat-fit-threshold",
                    "6.0",
                    "--plot-lower-stat-limit",
                    "6.0",
                    "--fit-function",
                    "exponential",
                    "--sngl-ranking",
                    "newsnr_sgveto_autochisq_context",
                    "--statistic-keywords",
                    "sngl_ranking_b2_offset:4.0",
                    "alpha_below_thresh:5.0",
                ],
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(
                proc.returncode,
                0,
                msg=f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}",
            )
            self.assertTrue(os.path.exists(out_path))


suite = unittest.TestSuite()
suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestIOHDF))


if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
