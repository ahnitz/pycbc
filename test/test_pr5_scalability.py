"""Unit tests for PR 5 workflow, statmap, plotting, and HTML scalability fixes."""

import os
import subprocess
import sys
import tempfile
import unittest
from configparser import ConfigParser

import h5py
import numpy as np
from jinja2 import Environment, FileSystemLoader

import pycbc.results

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


class PR5ScalabilityTest(unittest.TestCase):
    """Focused tests for PR 5 bugfixes and HDF5/HTML bloat elimination."""

    def test_plot_gating_multi_ifo(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            gate_hdf = os.path.join(tmpdir, "gates.hdf")
            out_html = os.path.join(tmpdir, "gates.html")
            with h5py.File(gate_hdf, "w") as hf:
                for ifo, t_off in (("H1", 1000.0), ("L1", 1100.0)):
                    grp = hf.create_group(f"{ifo}/gating/auto")
                    grp["time"] = np.array([t_off], dtype=np.float64)
                    grp["width"] = np.array([1.0], dtype=np.float64)
                    grp["pad"] = np.array([0.5], dtype=np.float64)

            script = os.path.join(REPO_ROOT, "bin", "plotting", "pycbc_plot_gating")
            env = os.environ.copy()
            env["PYTHONPATH"] = REPO_ROOT
            subprocess.run(
                [
                    sys.executable,
                    script,
                    "--input-file",
                    gate_hdf,
                    "--output-file",
                    out_html,
                ],
                check=True,
                env=env,
            )
            with open(out_html, encoding="utf-8") as fp:
                html_text = fp.read()
            self.assertIn("H1 auto gates:", html_text)
            self.assertIn("L1 auto gates:", html_text)

    def test_page_snrchi_zero_chisq(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            trig_hdf = os.path.join(tmpdir, "trigs.hdf")
            out_png = os.path.join(tmpdir, "snrchi.png")
            with h5py.File(trig_hdf, "w") as hf:
                grp = hf.create_group("H1")
                grp["snr"] = np.array([6.5, 7.5, 9.0, 8.0], dtype=np.float32)
                grp["chisq"] = np.array([0.0, 14.0, 28.0, 0.0], dtype=np.float32)
                grp["chisq_dof"] = np.array([8, 8, 8, 0], dtype=np.int32)
                grp["end_time"] = np.array(
                    [1000.0, 1001.0, 1002.0, 1003.0], dtype=np.float64
                )
                hf["H1/segments/start"] = np.array([990.0], dtype=np.float64)
                hf["H1/segments/end"] = np.array([1010.0], dtype=np.float64)

            script = os.path.join(REPO_ROOT, "bin", "plotting", "pycbc_page_snrchi")
            env = os.environ.copy()
            env["PYTHONPATH"] = REPO_ROOT
            subprocess.run(
                [
                    sys.executable,
                    script,
                    "--min-snr",
                    "6.0",
                    "--chisq-choice",
                    "traditional",
                    "--newsnr-contours",
                    "6",
                    "--trigger-file",
                    trig_hdf,
                    "--ifo",
                    "H1",
                    "--output-file",
                    out_png,
                ],
                check=True,
                env=env,
            )
            self.assertTrue(os.path.exists(out_png))
            self.assertGreater(os.path.getsize(out_png), 0)

    def test_coinc_statmap_no_intermediate_h_bloat(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            coinc_hdf = os.path.join(tmpdir, "coinc.hdf")
            statmap_hdf = os.path.join(tmpdir, "statmap.hdf")
            n_bg = 20
            with h5py.File(coinc_hdf, "w") as hf:
                hf.attrs["ifos"] = "H1 L1"
                hf.attrs["num_of_ifos"] = 2
                hf.attrs["pivot"] = "H1"
                hf.attrs["fixed"] = "L1"
                hf.attrs["H1_foreground_time"] = 100.0
                hf.attrs["L1_foreground_time"] = 100.0
                hf.attrs["coinc_time"] = 100.0
                hf.attrs["timeslide_interval"] = 5.0

                stats = np.concatenate(
                    [np.array([25.0, 20.0]), np.linspace(1.0, 5.0, n_bg)]
                )
                tsid = np.concatenate([np.array([0, 0]), np.arange(1, n_bg + 1)])
                t_h1 = np.concatenate(
                    [np.array([1010.0, 1050.0]), np.linspace(1000.0, 1090.0, n_bg)]
                )
                t_l1 = np.concatenate(
                    [np.array([1010.0, 1050.0]), np.linspace(1000.0, 1090.0, n_bg)]
                )

                hf["stat"] = stats.astype(np.float32)
                hf["timeslide_id"] = tsid.astype(np.int32)
                hf["template_id"] = np.zeros(len(stats), dtype=np.int32)
                hf["decimation_factor"] = np.ones(len(stats), dtype=np.int32)
                hf["H1/time"] = t_h1
                hf["H1/trigger_id"] = np.arange(len(stats), dtype=np.int64)
                hf["L1/time"] = t_l1
                hf["L1/trigger_id"] = np.arange(len(stats), dtype=np.int64)
                for key in ("H1", "L1", "H1L1"):
                    hf[f"segments/{key}/start"] = np.array([1000.0], dtype=np.float64)
                    hf[f"segments/{key}/end"] = np.array([1100.0], dtype=np.float64)

            script = os.path.join(
                REPO_ROOT, "bin", "all_sky_search", "pycbc_coinc_statmap"
            )
            env = os.environ.copy()
            env["PYTHONPATH"] = REPO_ROOT
            subprocess.run(
                [
                    sys.executable,
                    script,
                    "--coinc-files",
                    coinc_hdf,
                    "--output-file",
                    statmap_hdf,
                    "--ifos",
                    "H1",
                    "L1",
                    "--cluster-window",
                    "1.0",
                    "--max-hierarchical-removal",
                    "-1",
                    "--hierarchical-removal-against",
                    "exclusive",
                ],
                check=True,
                env=env,
            )
            with h5py.File(statmap_hdf, "r") as hf:
                self.assertEqual(int(hf.attrs["hierarchical_removal_iterations"]), 2)
                self.assertIn("background_h0", hf)
                self.assertNotIn("background_h1", hf)
                self.assertIn("background_h2", hf)
                self.assertIn("background_h2/decimation_factor", hf)
                self.assertIn("foreground_h1", hf)
                self.assertIn("foreground_h2", hf)

    def test_orange_template_lazy_media(self):
        tmpl_dir = os.path.join(os.path.dirname(pycbc.results.__file__), "templates")
        env = Environment(loader=FileSystemLoader(tmpl_dir))
        tmpl = env.get_template("orange.html")

        class _FakeFile:
            def __init__(self, fname, html_body):
                self._fname = fname
                self.path = fname
                self._body = html_body

            def filename(self):
                return self._fname

            def render(self):
                return self._body

        class _FakeDir:
            path = "sec"
            files = [
                _FakeFile("well_1.html", ""),
                _FakeFile("well_2.html", ""),
                _FakeFile("extra.html", '<img src="extra.png" />'),
            ]

            def title(self):
                return "Section"

        class _FakeConfigParser(ConfigParser):
            def check_option(self, section, name):
                return self.has_section(section) and self.has_option(section, name)

        def _fake_cp(_path):
            cp = _FakeConfigParser()
            fn = os.path.basename(_path)
            cp.add_section(fn)
            cp.set(fn, "collapse", "True")
            cp.set(fn, "title", fn)
            return cp

        def _fake_render(path, _arg):
            return f'<img src="{os.path.basename(path)}.png" />'

        env.globals.update(
            path_exists=lambda _p: True,
            get_embedded_config=_fake_cp,
            setup_template_render=_fake_render,
        )
        rendered = tmpl.render(
            dir=_FakeDir(),
            dirs=[_FakeDir()],
            plots_dir="",
            dot_dot_str="",
            analysis_title="Test",
            analysis_subtitle="Sub",
            version_info=[],
            get_embedded_config=_fake_cp,
            path_exists=lambda _p: True,
            setup_template_render=_fake_render,
        )
        self.assertIn('<img src="well_1.html.png"', rendered)
        self.assertIn('<img data-src="well_2.html.png"', rendered)
        self.assertIn('<img data-src="extra.png"', rendered)

    def test_sngls_statmap_timeslide_id_and_page_ifar_open_box(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            sngls_hdf = os.path.join(tmpdir, "sngls.hdf")
            statmap_hdf = os.path.join(tmpdir, "statmap_1det.hdf")
            out_png = os.path.join(tmpdir, "ifar_open.png")
            out_png_fallback = os.path.join(tmpdir, "ifar_open_fallback.png")
            n_trigs = 12
            with h5py.File(sngls_hdf, "w") as hf:
                hf.attrs["ifos"] = "H1"
                hf.attrs["pivot"] = "H1"
                hf.attrs["fixed"] = "H1"
                hf.attrs["foreground_time"] = 1e6
                hf.attrs["timeslide_interval"] = 0.0
                hf["stat"] = np.concatenate(
                    [np.array([25.0]), np.linspace(5.0, 9.0, n_trigs - 1)]
                ).astype(np.float32)
                hf["timeslide_id"] = np.zeros(n_trigs, dtype=np.int32)
                hf["template_id"] = np.zeros(n_trigs, dtype=np.int32)
                hf["decimation_factor"] = np.ones(n_trigs, dtype=np.int32)
                hf["H1/time"] = np.linspace(1000.0, 1110.0, n_trigs)
                hf["H1/trigger_id"] = np.arange(n_trigs, dtype=np.int64)
                hf["segments/H1/start"] = np.array([1000.0], dtype=np.float64)
                hf["segments/H1/end"] = np.array([1001000.0], dtype=np.float64)

            env = os.environ.copy()
            env["PYTHONPATH"] = REPO_ROOT
            statmap_script = os.path.join(
                REPO_ROOT, "bin", "all_sky_search", "pycbc_sngls_statmap"
            )
            subprocess.run(
                [
                    sys.executable,
                    statmap_script,
                    "--sngls-files",
                    sngls_hdf,
                    "--output-file",
                    statmap_hdf,
                    "--ifos",
                    "H1",
                    "--cluster-window",
                    "1.0",
                    "--max-hierarchical-removal",
                    "1",
                    "--hierarchical-removal-against",
                    "exclusive",
                    "--hierarchical-removal-ifar-threshold",
                    "0.01",
                ],
                check=True,
                env=env,
            )
            with h5py.File(statmap_hdf, "r") as hf:
                self.assertEqual(int(hf.attrs["hierarchical_removal_iterations"]), 1)
                self.assertIn("background_h0/timeslide_id", hf)
                self.assertIn("background_h1/timeslide_id", hf)

            ifar_script = os.path.join(REPO_ROOT, "bin", "plotting", "pycbc_page_ifar")
            for out_path, delete_tsid in ((out_png, False), (out_png_fallback, True)):
                if delete_tsid:
                    with h5py.File(statmap_hdf, "r+") as hf:
                        del hf["background_h0/timeslide_id"]
                        del hf["background_h1/timeslide_id"]
                subprocess.run(
                    [
                        sys.executable,
                        ifar_script,
                        "--trigger-file",
                        statmap_hdf,
                        "--decimation-factor",
                        "100",
                        "--open-box",
                        "--use-hierarchical-level",
                        "1",
                        "--output-file",
                        out_path,
                    ],
                    check=True,
                    env=env,
                )
                self.assertTrue(os.path.exists(out_path))
                self.assertGreater(os.path.getsize(out_path), 0)

    def test_page_foreground_invalid_chisq_dof(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            statmap_hdf = os.path.join(tmpdir, "statmap.hdf")
            bank_hdf = os.path.join(tmpdir, "bank.hdf")
            sngl_hdf = os.path.join(tmpdir, "H1_sngls.hdf")
            out_html = os.path.join(tmpdir, "foreground.html")

            with h5py.File(bank_hdf, "w") as hf:
                hf["mass1"] = np.array([10.0], dtype=np.float32)
                hf["mass2"] = np.array([10.0], dtype=np.float32)
                hf["spin1z"] = np.array([0.0], dtype=np.float32)
                hf["spin2z"] = np.array([0.0], dtype=np.float32)

            with h5py.File(sngl_hdf, "w") as hf:
                grp = hf.create_group("H1")
                grp["snr"] = np.array([8.5, 9.5], dtype=np.float32)
                grp["chisq"] = np.array([0.0, 14.0], dtype=np.float32)
                grp["chisq_dof"] = np.array([0, 8], dtype=np.int32)
                grp["end_time"] = np.array([1010.0, 1020.0], dtype=np.float64)
                grp["search/start_time"] = np.array([1000.0], dtype=np.float64)
                grp["search/end_time"] = np.array([1100.0], dtype=np.float64)

            with h5py.File(statmap_hdf, "w") as hf:
                hf.attrs["ifos"] = "H1"
                hf.attrs["hierarchical_removal_iterations"] = 0
                fg = hf.create_group("foreground")
                fg["ifar"] = np.array([1.0, 2.0], dtype=np.float64)
                fg["ifar_exc"] = np.array([1.0, 2.0], dtype=np.float64)
                fg["fap"] = np.array([0.5, 0.25], dtype=np.float64)
                fg["fap_exc"] = np.array([0.5, 0.25], dtype=np.float64)
                fg["stat"] = np.array([9.0, 10.0], dtype=np.float32)
                fg["template_id"] = np.array([0, 0], dtype=np.int32)
                fg["H1/time"] = np.array([1010.0, 1020.0], dtype=np.float64)
                fg["H1/trigger_id"] = np.array([0, 1], dtype=np.int64)
                hf["segments/H1/start"] = np.array([1000.0], dtype=np.float64)
                hf["segments/H1/end"] = np.array([1100.0], dtype=np.float64)

            script = os.path.join(REPO_ROOT, "bin", "plotting", "pycbc_page_foreground")
            env = os.environ.copy()
            env["PYTHONPATH"] = REPO_ROOT
            subprocess.run(
                [
                    sys.executable,
                    script,
                    "--trigger-file",
                    statmap_hdf,
                    "--bank-file",
                    bank_hdf,
                    "--single-detector-triggers",
                    sngl_hdf,
                    "--output-file",
                    out_html,
                ],
                check=True,
                env=env,
            )
            with open(out_html, encoding="utf-8") as fp:
                html_text = fp.read()
            self.assertNotIn("-0.00", html_text)
            self.assertIn("1.00", html_text)

    def test_fit_sngls_over_multiparam_empty_window_fallback(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            bank_hdf = os.path.join(tmpdir, "bank.hdf")
            fit_hdf = os.path.join(tmpdir, "fit_bt.hdf")
            out_hdf = os.path.join(tmpdir, "fit_op.hdf")

            # Template 0 is isolated (>3 sigma from templates 1..3) with 0 triggers
            mass1 = np.array([150.0, 20.0, 19.0, 18.0], dtype=np.float64)
            mass2 = np.array([150.0, 20.0, 19.0, 18.0], dtype=np.float64)
            spin1z = np.array([-0.9, 0.0, 0.05, 0.1], dtype=np.float64)
            spin2z = np.array([-0.9, 0.0, 0.05, 0.1], dtype=np.float64)
            with h5py.File(bank_hdf, "w") as hf:
                hf["mass1"] = mass1
                hf["mass2"] = mass2
                hf["spin1z"] = spin1z
                hf["spin2z"] = spin2z
                hf["approximant"] = np.array([b"SEOBNRv4_ROM"] * 4)

            with h5py.File(fit_hdf, "w") as hf:
                hf.attrs["ifo"] = "H1"
                hf.attrs["stat_threshold"] = 6.0
                hf.attrs["analysis_time"] = 1000.0
                hf["template_id"] = np.arange(4, dtype=np.int32)
                hf["count_above_thresh"] = np.array([0, 5, 6, 7], dtype=np.int32)
                hf["count_in_template"] = np.array([500, 500, 500, 500], dtype=np.int32)
                hf["fit_coeff"] = np.array([-100.0, 2.5, 2.8, 3.0], dtype=np.float64)

            script = os.path.join(
                REPO_ROOT, "bin", "all_sky_search", "pycbc_fit_sngls_over_multiparam"
            )
            env = os.environ.copy()
            env["PYTHONPATH"] = REPO_ROOT
            subprocess.run(
                [
                    sys.executable,
                    script,
                    "--template-fit-file",
                    fit_hdf,
                    "--bank-file",
                    bank_hdf,
                    "--fit-param",
                    "mchirp",
                    "chi_eff",
                    "eta",
                    "--log-param",
                    "True",
                    "False",
                    "False",
                    "--smoothing-width",
                    "0.20",
                    "0.25",
                    "0.08",
                    "--smoothing-method",
                    "distance_weighted",
                    "--output-fits-by-template",
                    "--output",
                    out_hdf,
                ],
                check=True,
                env=env,
            )

            with h5py.File(out_hdf, "r") as hf:
                fc = hf["fit_coeff"][:]
                cat = hf["count_above_thresh"][:]
                self.assertTrue(np.all(np.isfinite(fc)))
                self.assertTrue(np.all(fc > 0.0))
                self.assertTrue(np.all(np.isfinite(cat)))
                self.assertTrue(np.all(cat > 0.0))

    def test_sngls_statmap_nan_stat_hierarchical_removal(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            sngls_hdf = os.path.join(tmpdir, "H1_sngls.hdf")
            out_hdf = os.path.join(tmpdir, "H1_sngls_statmap.hdf")
            n_bg = 25
            with h5py.File(sngls_hdf, "w") as hf:
                hf.attrs["ifos"] = "H1"
                hf.attrs["pivot"] = "H1"
                hf.attrs["fixed"] = "H1"
                hf.attrs["foreground_time"] = 1e6
                hf.attrs["timeslide_interval"] = 5.0
                hf["segments/H1/start"] = np.array([1000.0], dtype=np.float64)
                hf["segments/H1/end"] = np.array([1500.0], dtype=np.float64)
                stats = np.concatenate(
                    [np.array([30.0, np.nan]), np.linspace(1.0, 5.0, n_bg)]
                )
                n_tot = len(stats)
                hf["stat"] = stats.astype(np.float32)
                hf["timeslide_id"] = np.zeros(n_tot, dtype=np.int64)
                hf["decimation_factor"] = np.ones(n_tot, dtype=np.int64)
                hf["template_id"] = np.arange(n_tot, dtype=np.int32)
                hf["H1/time"] = np.concatenate(
                    [
                        np.array([1010.0, 1050.0]),
                        np.linspace(1100.0, 1480.0, n_bg),
                    ]
                ).astype(np.float64)
                hf["H1/trigger_id"] = np.arange(n_tot, dtype=np.int64)

            script = os.path.join(
                REPO_ROOT, "bin", "all_sky_search", "pycbc_sngls_statmap"
            )
            env = os.environ.copy()
            env["PYTHONPATH"] = REPO_ROOT
            subprocess.run(
                [
                    sys.executable,
                    script,
                    "--sngls-files",
                    sngls_hdf,
                    "--ifos",
                    "H1",
                    "--cluster-window",
                    "1.0",
                    "--max-hierarchical-removal",
                    "5",
                    "--hierarchical-removal-against",
                    "exclusive",
                    "--hierarchical-removal-ifar-threshold",
                    "0.000001",
                    "--far-calculation-method",
                    "H1:n_louder",
                    "--output-file",
                    out_hdf,
                ],
                check=True,
                env=env,
            )

            with h5py.File(out_hdf, "r") as hf:
                self.assertGreaterEqual(
                    int(hf.attrs["hierarchical_removal_iterations"]), 1
                )
                self.assertIn("foreground/ifar", hf)
                self.assertEqual(len(hf["foreground/ifar"][:]), n_bg + 2)

    def test_ifar_stat_tiebreaker(self):
        from pycbc.io import ForegroundTriggers, sort_statmap_indices

        ifars = np.array([10000.0, 10000.0, 10000.0, 50.0])
        stats = np.array([22.0, 55.0, 35.0, 99.0])
        np.testing.assert_array_equal(
            sort_statmap_indices(ifars, stat_values=stats, sort_order="descending"),
            np.array([1, 2, 0, 3]),
        )
        np.testing.assert_array_equal(
            sort_statmap_indices(ifars, stat_values=stats, sort_order="ascending"),
            np.array([3, 0, 2, 1]),
        )
        np.testing.assert_array_equal(
            sort_statmap_indices([], stat_values=[]), np.array([], dtype=np.intp)
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            statmap_hdf = os.path.join(tmpdir, "statmap.hdf")
            sngl_hdf = os.path.join(tmpdir, "H1_sngls.hdf")
            bank_hdf = os.path.join(tmpdir, "bank.hdf")

            with h5py.File(bank_hdf, "w") as hf:
                hf["mass1"] = np.array([30.0], dtype=np.float32)
                hf["mass2"] = np.array([30.0], dtype=np.float32)
                hf["spin1z"] = np.array([0.0], dtype=np.float32)
                hf["spin2z"] = np.array([0.0], dtype=np.float32)

            with h5py.File(sngl_hdf, "w") as hf:
                grp = hf.create_group("H1")
                grp["snr"] = np.array([8.0, 15.0, 11.0, 20.0], dtype=np.float32)
                grp["chisq"] = np.array([7.0, 7.0, 7.0, 7.0], dtype=np.float32)
                grp["chisq_dof"] = np.array([8, 8, 8, 8], dtype=np.int32)
                grp["coa_phase"] = np.zeros(4, dtype=np.float32)
                grp["end_time"] = np.array(
                    [1001.0, 1002.0, 1003.0, 1004.0], dtype=np.float64
                )
                grp["template_id"] = np.zeros(4, dtype=np.int32)
                grp["template_duration"] = np.ones(4, dtype=np.float32)
                grp["search/start_time"] = np.array([1000.0], dtype=np.float64)
                grp["search/end_time"] = np.array([1010.0], dtype=np.float64)

            with h5py.File(statmap_hdf, "w") as hf:
                hf.attrs["ifos"] = "H1"
                fg = hf.create_group("foreground")
                fg["ifar"] = ifars.astype(np.float64)
                fg["ifar_exc"] = ifars.astype(np.float64)
                fg["fap"] = np.full(4, 1e-4, dtype=np.float64)
                fg["fap_exc"] = np.full(4, 1e-4, dtype=np.float64)
                fg["stat"] = stats.astype(np.float64)
                fg["template_id"] = np.zeros(4, dtype=np.int32)
                fg["H1/time"] = np.array(
                    [1001.0, 1002.0, 1003.0, 1004.0], dtype=np.float64
                )
                fg["H1/trigger_id"] = np.arange(4, dtype=np.int64)
                hf["segments/H1/start"] = np.array([1000.0], dtype=np.float64)
                hf["segments/H1/end"] = np.array([1010.0], dtype=np.float64)

            ft = ForegroundTriggers(
                statmap_hdf, bank_hdf, sngl_files=[sngl_hdf], n_loudest=3
            )
            np.testing.assert_array_equal(ft.sort_arr, np.array([1, 2, 0]))

            script = os.path.join(
                REPO_ROOT, "bin", "minifollowups", "pycbc_page_coincinfo"
            )
            env = os.environ.copy()
            env["PYTHONPATH"] = REPO_ROOT
            for rank, expected_stat in ((0, "55.00"), (1, "35.00"), (2, "22.00")):
                out_html = os.path.join(tmpdir, f"coincinfo_{rank}.html")
                subprocess.run(
                    [
                        sys.executable,
                        script,
                        "--statmap-file",
                        statmap_hdf,
                        "--statmap-file-subspace-name",
                        "foreground",
                        "--single-trigger-files",
                        sngl_hdf,
                        "--bank-file",
                        bank_hdf,
                        "--n-loudest",
                        str(rank),
                        "--sort-variable",
                        "ifar_exc",
                        "--sort-order",
                        "descending",
                        "--sngl-ranking",
                        "snr",
                        "--output-file",
                        out_html,
                    ],
                    check=True,
                    env=env,
                )
                with open(out_html, encoding="utf-8") as fp:
                    self.assertIn(expected_stat, fp.read())


if __name__ == "__main__":
    unittest.main()
