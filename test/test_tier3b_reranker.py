"""Unit tests for optional Tier 3b CNN reranker and ranking integration."""

import argparse
import ast
import importlib.util
import os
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


if __name__ == "__main__":
    unittest.main()
