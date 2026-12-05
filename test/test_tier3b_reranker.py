"""Unit tests for optional Tier 3b CNN reranker and ranking integration."""

import argparse
import ast
import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

from pycbc.events import ranking, tier3b_reranker
from pycbc.libutils import import_optional

HAS_TORCH = importlib.util.find_spec("torch") is not None


class Tier3bRerankerTest(unittest.TestCase):
    """Focused direct-instantiation unit tests for Tier3bCNNGlitchReranker."""

    def test_no_bare_star_in_signatures(self):
        src_path = os.path.abspath(tier3b_reranker.__file__)
        with open(src_path, encoding="utf-8") as fh:
            tree = ast.parse(fh.read(), filename=src_path)
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                self.assertEqual(len(node.args.kwonlyargs), 0, node.name)

    def test_disabled_defaults_and_identity_rerank(self):
        reranker = tier3b_reranker.Tier3bCNNGlitchReranker()
        self.assertFalse(reranker.enabled)
        self.assertIsNone(reranker.penalty_floor)
        self.assertIsNone(reranker.deadband_logit)
        base = np.array([6.5, 10.2, 24.0])
        adj, logits, penalty = reranker.rerank(base)
        self.assertIsNone(logits)
        np.testing.assert_allclose(adj, base)
        np.testing.assert_allclose(penalty, np.ones_like(base))

    def test_cli_insert_and_from_cli_disabled(self):
        parser = argparse.ArgumentParser()
        tier3b_reranker.Tier3bCNNGlitchReranker.insert_option_group(parser)
        args = parser.parse_args([])
        self.assertIsNone(args.tier3b_cnn_checkpoints)
        self.assertIsNone(args.tier3b_penalty_floor)
        reranker = tier3b_reranker.Tier3bCNNGlitchReranker.from_cli(args)
        self.assertFalse(reranker.enabled)

    def test_missing_torch_raises_when_enabled(self):
        with mock.patch.object(
            tier3b_reranker,
            "torch",
            import_optional("nonexistent_torch_pkg_for_test"),
        ):
            with self.assertRaises(ImportError):
                tier3b_reranker.Tier3bCNNGlitchReranker(checkpoint_paths=["fake.pt"])

    @unittest.skipUnless(HAS_TORCH, "torch not installed")
    def test_enabled_forward_and_deadband_penalty(self):
        torch = tier3b_reranker.torch
        with tempfile.TemporaryDirectory() as tmpdir:
            ckpt = os.path.join(tmpdir, "model.pt")
            model = tier3b_reranker._build_resnet_1d2d()
            torch.save(model.state_dict(), ckpt)

            reranker = tier3b_reranker.Tier3bCNNGlitchReranker(
                checkpoint_paths=[ckpt],
                penalty_floor=0.25,
                logit_midpoint=-3.0,
                logit_slope=3.0,
                deadband_logit=0.0,
                num_threads=1,
            )
            self.assertTrue(reranker.enabled)

            rng = np.random.default_rng(42)
            res = rng.standard_normal((2, 8192)).astype(np.float32)
            rho = (rng.standard_normal((2, 8192)) + 1j * rng.standard_normal((2, 8192))).astype(
                np.complex64
            )
            hw = rng.standard_normal((2, 8192)).astype(np.float32)
            logits = reranker.predict_logits(res, rho, hw, batch_size=1)
            self.assertEqual(logits.shape, (2,))
            self.assertTrue(np.all(np.isfinite(logits)))

            adj, out_logits, penalty = reranker.rerank(
                np.array([10.0, 20.0, 30.0, 40.0]),
                precomputed_logits=np.array([-20.0, -3.0, 2.5, np.nan]),
            )
            self.assertEqual(out_logits.shape, (4,))
            self.assertAlmostEqual(penalty[0], 0.25, places=6)
            self.assertTrue(0.25 < penalty[1] < 1.0)
            self.assertEqual(penalty[2], 1.0)
            self.assertEqual(penalty[3], 1.0)
            np.testing.assert_allclose(adj, np.array([10.0, 20.0, 30.0, 40.0]) * penalty)

            empty_logits = reranker.predict_logits(
                np.zeros((0, 8192), dtype=np.float32),
                np.zeros((0, 8192), dtype=np.complex64),
                np.zeros((0, 8192), dtype=np.float32),
            )
            self.assertEqual(empty_logits.shape, (0,))

    def test_ranking_tier3b_multiplier_and_reqd_datasets(self):
        self.assertIn("tier3b_penalty", ranking.reqd_datasets["newsnr_sgveto_autochisq_tier3b"])
        self.assertIn(
            "tier3b_penalty", ranking.reqd_datasets["newsnr_sgveto_autochisq_context_tier3b"]
        )
        trigs = {
            "snr": np.array([10.0, 12.0, 8.0], dtype=np.float32),
            "chisq": np.array([14.0, 14.0, 14.0], dtype=np.float32),
            "chisq_dof": np.array([14, 14, 14], dtype=np.int32),
            "sg_chisq": np.array([1.0, 1.0, 1.0], dtype=np.float32),
            "cont_chisq": np.array([10.0, 10.0, 10.0], dtype=np.float32),
            "cont_chisq_dof": np.array([10, 10, 10], dtype=np.int32),
            "hollow_rate_tid": np.array([0.5, 0.5, 0.5], dtype=np.float32),
            "hollow_rate_tid_same": np.array([0.5, 0.5, 0.5], dtype=np.float32),
            "hollow_min_lr_hi": np.array([0.5, 0.5, 0.5], dtype=np.float32),
            "time_reversed_asym": np.array([5.0, 5.0, 5.0], dtype=np.float32),
            "tier3b_penalty": np.array([0.35, 1.0, np.nan], dtype=np.float32),
        }
        base_std = ranking.get_sngls_ranking_from_trigs(trigs, "newsnr_sgveto_autochisq")
        t3_std = ranking.get_sngls_ranking_from_trigs(trigs, "newsnr_sgveto_autochisq_tier3b")
        np.testing.assert_allclose(t3_std, base_std * np.array([0.35, 1.0, 1.0], dtype=np.float32))

        base_ctx = ranking.get_sngls_ranking_from_trigs(
            trigs, "newsnr_sgveto_autochisq_context"
        )
        t3_ctx = ranking.get_sngls_ranking_from_trigs(
            trigs, "newsnr_sgveto_autochisq_context_tier3b"
        )
        np.testing.assert_allclose(t3_ctx, base_ctx * np.array([0.35, 1.0, 1.0], dtype=np.float32))

        # With tier3b_min_snr=6.5, triggers below 6.5 keep penalty=1.0
        low_trigs = {
            "snr": np.array([6.2, 8.0], dtype=np.float32),
            "chisq": np.array([14.0, 14.0], dtype=np.float32),
            "chisq_dof": np.array([14, 14], dtype=np.int32),
            "sg_chisq": np.array([1.0, 1.0], dtype=np.float32),
            "cont_chisq": np.array([10.0, 10.0], dtype=np.float32),
            "cont_chisq_dof": np.array([10, 10], dtype=np.int32),
            "hollow_rate_tid": np.array([0.0, 0.0], dtype=np.float32),
            "hollow_rate_tid_same": np.array([0.0, 0.0], dtype=np.float32),
            "hollow_min_lr_hi": np.array([0.0, 0.0], dtype=np.float32),
            "time_reversed_asym": np.array([0.0, 0.0], dtype=np.float32),
            "tier3b_penalty": np.array([0.35, 0.35], dtype=np.float32),
        }
        base_low_std = ranking.get_sngls_ranking_from_trigs(
            low_trigs, "newsnr_sgveto_autochisq"
        )
        min_snr_std = ranking.get_sngls_ranking_from_trigs(
            low_trigs, "newsnr_sgveto_autochisq_tier3b", tier3b_min_snr=6.5
        )
        np.testing.assert_allclose(
            min_snr_std, base_low_std * np.array([1.0, 0.35], dtype=np.float32)
        )
        min_snr_ctx = ranking.get_sngls_ranking_from_trigs(
            low_trigs, "newsnr_sgveto_autochisq_context_tier3b", tier3b_min_snr=6.5
        )
        base_low_ctx = ranking.get_sngls_ranking_from_trigs(
            low_trigs, "newsnr_sgveto_autochisq_context"
        )
        np.testing.assert_allclose(
            min_snr_ctx, base_low_ctx * np.array([1.0, 0.35], dtype=np.float32)
        )

    def test_split_binned_forwards_tier3b_min_snr(self):
        """Verify SingleDetTriggers and pycbc_fit_sngls_split_binned forward tier3b_min_snr."""
        from pycbc.io.hdf import HFile, SingleDetTriggers

        repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
        script_path = os.path.join(
            repo_root, "bin", "all_sky_search", "pycbc_fit_sngls_split_binned"
        )
        with tempfile.TemporaryDirectory() as td:
            trig_path = os.path.join(td, "trigs.hdf")
            bank_path = os.path.join(td, "bank.hdf")
            out_path = os.path.join(td, "out.png")
            # Triggers at snr in [6.1..6.4] (< 6.5) with tier3b_penalty=0.25:
            # only survive > 6.0 when sngl_ranking_tier3b_min_snr=6.5 is forwarded
            n = 6
            with HFile(trig_path, "w") as hf:
                grp = hf.create_group("H1")
                grp.create_dataset(
                    "snr",
                    data=np.array([6.1, 6.1, 6.2, 6.3, 6.4, 6.4], dtype=np.float32),
                )
                grp.create_dataset("chisq", data=np.full(n, 2.0, dtype=np.float32))
                grp.create_dataset("chisq_dof", data=np.full(n, 2, dtype=np.int32))
                grp.create_dataset("sg_chisq", data=np.ones(n, dtype=np.float32))
                grp.create_dataset("cont_chisq", data=np.ones(n, dtype=np.float32))
                grp.create_dataset("cont_chisq_dof", data=np.ones(n, dtype=np.int32))
                grp.create_dataset(
                    "tier3b_penalty", data=np.full(n, 0.25, dtype=np.float32)
                )
                grp.create_dataset(
                    "end_time",
                    data=np.arange(100.0, 100.0 + n, dtype=np.float64),
                )
                grp.create_dataset(
                    "template_id",
                    data=np.array([0, 1, 1, 1, 1, 2], dtype=np.int32),
                )
                grp.create_dataset(
                    "template_boundaries",
                    data=np.array([0, 1, 5], dtype=np.int32),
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

            # Direct SingleDetTriggers check
            no_min = SingleDetTriggers(
                trig_path,
                "H1",
                filter_rank="newsnr_sgveto_autochisq_tier3b",
                filter_threshold=6.0,
            )
            self.assertEqual(int(no_min.mask_size), 0)
            with_min = SingleDetTriggers(
                trig_path,
                "H1",
                filter_rank="newsnr_sgveto_autochisq_tier3b",
                filter_threshold=6.0,
                ranking_kwargs={"tier3b_min_snr": 6.5},
            )
            self.assertEqual(int(with_min.mask_size), n)
            np.testing.assert_allclose(
                with_min.get_ranking("newsnr_sgveto_autochisq_tier3b"),
                np.array([6.1, 6.1, 6.2, 6.3, 6.4, 6.4], dtype=np.float32),
            )

            # Script end-to-end check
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
                    "newsnr_sgveto_autochisq_tier3b",
                    "--statistic-keywords",
                    "sngl_ranking_tier3b_min_snr:6.5",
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


if __name__ == "__main__":
    unittest.main()
