# Copyright (C) 2026 Alex Nitz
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
"""Unit tests for HollowRateContext and context-aware ranking functions."""

import os
import tempfile
import unittest

import h5py
import numpy as np

from pycbc.events.context import HollowRateContext
from pycbc.events.ranking import (
    get_sngls_ranking_from_trigs,
    newsnr_sgveto_autochisq,
    newsnr_sgveto_autochisq_context,
)


def _reference_hollow_rates(
    eval_t,
    eval_dur,
    ctx_t,
    ctx_tid,
    ctx_dur,
    ctx_chisq,
    ctx_cd,
    ctx_sg,
    ctx_ad,
    inner=2.0,
    outer=30.0,
    log_dur_width=0.5,
    rchisq_thresh=1.8,
    sg_thresh=4.0,
):
    """Brute-force reference implementation matching Non-Gaussian R&D A1."""
    valid = ctx_cd > 1
    vt = ctx_t[valid]
    vtid = ctx_tid[valid]
    vdur = ctx_dur[valid]
    vrchi = ctx_chisq[valid] / np.maximum(1.0, 2.0 * ctx_cd[valid] - 2.0)
    vsg = np.where(ctx_ad[valid] > 0, ctx_sg[valid], 1.0)
    hi_mask = (vrchi > rchisq_thresh) | (vsg > sg_thresh)

    win_sec = 2.0 * (outer - inner)
    half_sec = outer - inner
    n = len(eval_t)
    rate_tid = np.zeros(n, dtype=np.float32)
    rate_tid_same = np.zeros(n, dtype=np.float32)
    min_lr_hi = np.zeros(n, dtype=np.float32)

    for k in range(n):
        dt = vt - eval_t[k]
        ml = (dt >= -outer) & (dt <= -inner)
        mr = (dt >= inner) & (dt <= outer)
        m30 = ml | mr
        if np.any(m30):
            rate_tid[k] = len(np.unique(vtid[m30])) / win_sec
            orth = (
                np.abs(
                    np.log10(
                        np.maximum(vdur[m30], 1e-4) / max(float(eval_dur[k]), 1e-4)
                    )
                )
                > log_dur_width
            )
            same = vtid[m30][~orth]
            if len(same):
                rate_tid_same[k] = len(np.unique(same)) / win_sec
            min_lr_hi[k] = (
                min(int(np.sum(ml & hi_mask)), int(np.sum(mr & hi_mask))) / half_sec
            )
    return rate_tid, rate_tid_same, min_lr_hi


class TestHollowRateContext(unittest.TestCase):
    """Tests for :class:`HollowRateContext` and context ranking."""

    def test_disabled_by_default(self):
        ctx = HollowRateContext()
        self.assertFalse(ctx.do)
        out = ctx.evaluate(
            np.array([100.0, 110.0]),
            np.array([0, 1]),
            np.array([1.0, 2.0]),
        )
        for col in HollowRateContext.columns:
            self.assertEqual(out[col].shape, (2,))
            np.testing.assert_allclose(out[col], 0.0)

    def test_exact_equivalence_self_and_external_context(self):
        rng = np.random.default_rng(42)
        n_ctx = 600
        # Include clusters, jumps across >2s..>200s gaps, and unsorted input
        times = np.concatenate(
            [
                rng.uniform(1000.0, 1080.0, 350),
                rng.uniform(1105.0, 1135.0, 150),
                rng.uniform(1350.0, 1420.0, 100),
            ]
        )
        perm = rng.permutation(n_ctx)
        ctx_t = times[perm]
        ctx_tid = rng.integers(0, 40, size=n_ctx)
        dur_table = np.geomspace(0.05, 50.0, 40)
        ctx_dur = dur_table[ctx_tid]
        ctx_cd = rng.choice([1, 8], size=n_ctx, p=[0.1, 0.9])
        ctx_ad = rng.choice([0, 42], size=n_ctx, p=[0.15, 0.85])
        ctx_chisq = rng.uniform(5.0, 40.0, size=n_ctx)
        ctx_sg = rng.uniform(0.5, 8.0, size=n_ctx)

        ctx = HollowRateContext(outer_window=30.0, inner_window=2.0)
        self.assertTrue(ctx.do)

        # Self-context evaluation
        got = ctx.evaluate(
            ctx_t,
            ctx_tid,
            ctx_dur,
            ctx_chisq=ctx_chisq,
            ctx_chisq_dof=ctx_cd,
            ctx_sg_chisq=ctx_sg,
            ctx_cont_chisq_dof=ctx_ad,
        )
        ref_tid, ref_ts, ref_hi = _reference_hollow_rates(
            ctx_t, ctx_dur, ctx_t, ctx_tid, ctx_dur, ctx_chisq, ctx_cd, ctx_sg, ctx_ad
        )
        np.testing.assert_allclose(
            got["hollow_rate_tid"], ref_tid, rtol=1e-6, atol=1e-6
        )
        np.testing.assert_allclose(
            got["hollow_rate_tid_same"], ref_ts, rtol=1e-6, atol=1e-6
        )
        np.testing.assert_allclose(
            got["hollow_min_lr_hi"], ref_hi, rtol=1e-6, atol=1e-6
        )

        # External context evaluation on HDF5 files (mimicking FULL_DATA -> INJECTIONS)
        eval_t = np.array([1040.0, 1120.0, 1380.0, 2000.0])
        eval_tid = np.array([3, 19, 35, 0])
        eval_dur = dur_table[eval_tid]
        ref_ext = _reference_hollow_rates(
            eval_t,
            eval_dur,
            ctx_t,
            ctx_tid,
            ctx_dur,
            ctx_chisq,
            ctx_cd,
            ctx_sg,
            ctx_ad,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            ctx_path = os.path.join(tmpdir, "full.hdf")
            inj_path = os.path.join(tmpdir, "inj.hdf")
            with h5py.File(ctx_path, "w") as f:
                g = f.create_group("H1")
                g["end_time"] = ctx_t
                g["template_id"] = ctx_tid
                g["template_duration"] = ctx_dur
                g["chisq"] = ctx_chisq
                g["chisq_dof"] = ctx_cd
                g["sg_chisq"] = ctx_sg
                g["cont_chisq_dof"] = ctx_ad
            with h5py.File(inj_path, "w") as f:
                g = f.create_group("H1")
                g["end_time"] = eval_t
                g["template_id"] = eval_tid
                g["template_duration"] = eval_dur

            ctx_ext = HollowRateContext(outer_window=30.0, context_file=ctx_path)
            with h5py.File(inj_path, "r") as f_inj:
                got_ext = ctx_ext.evaluate_hdf_group(f_inj, "H1")
            np.testing.assert_allclose(
                got_ext["hollow_rate_tid"], ref_ext[0], rtol=1e-6, atol=1e-6
            )
            np.testing.assert_allclose(
                got_ext["hollow_rate_tid_same"], ref_ext[1], rtol=1e-6, atol=1e-6
            )
            np.testing.assert_allclose(
                got_ext["hollow_min_lr_hi"], ref_ext[2], rtol=1e-6, atol=1e-6
            )

    def test_context_ranking_ablations_and_nan_safety(self):
        trigs = {
            "snr": np.array([12.0, 12.0, 12.0], dtype=np.float32),
            "chisq": np.array([14.0, 14.0, 14.0], dtype=np.float32),
            "chisq_dof": np.array([8, 8, 8], dtype=np.int32),
            "sg_chisq": np.array([1.0, 1.0, 1.0], dtype=np.float32),
            "cont_chisq": np.array([20.0, 20.0, 20.0], dtype=np.float32),
            "cont_chisq_dof": np.array([21, 21, 0], dtype=np.int32),
            "hollow_rate_tid": np.array([0.5, 8.0, 0.5], dtype=np.float32),
            "hollow_rate_tid_same": np.array([0.2, 4.0, 0.2], dtype=np.float32),
            "hollow_min_lr_hi": np.array([0.0, 2.0, 0.0], dtype=np.float32),
            "time_reversed_asym": np.array([10.0, 1.5, np.nan], dtype=np.float32),
        }
        base = get_sngls_ranking_from_trigs(trigs, "newsnr_sgveto_autochisq")
        combo = get_sngls_ranking_from_trigs(trigs, "newsnr_sgveto_autochisq_context")
        a1_only = get_sngls_ranking_from_trigs(trigs, "newsnr_sgveto_autochisq_hollow")
        b2_only = get_sngls_ranking_from_trigs(
            trigs, "newsnr_sgveto_autochisq_timereversed"
        )

        # Clean signal (idx 0) and follow-up NaN (idx 2) suffer zero penalty
        np.testing.assert_allclose(combo[0], base[0], rtol=1e-6)
        np.testing.assert_allclose(combo[2], base[2], rtol=1e-6)
        # Glitch (idx 1) is penalized by both A1 and B2 more strongly than either alone
        self.assertLess(combo[1], a1_only[1])
        self.assertLess(combo[1], b2_only[1])
        self.assertLess(a1_only[1], base[1])
        self.assertLess(b2_only[1], base[1])

        # Weight ablation kwargs on _context match standalone aliases and baseline
        np.testing.assert_allclose(
            get_sngls_ranking_from_trigs(
                trigs, "newsnr_sgveto_autochisq_context", b2_weight=0.0
            ),
            a1_only,
            rtol=1e-6,
        )
        np.testing.assert_allclose(
            get_sngls_ranking_from_trigs(
                trigs, "newsnr_sgveto_autochisq_context", a1_weight=0.0
            ),
            b2_only,
            rtol=1e-6,
        )
        np.testing.assert_allclose(
            newsnr_sgveto_autochisq_context(
                trigs["snr"],
                trigs["chisq"] / (2.0 * trigs["chisq_dof"] - 2.0),
                trigs["sg_chisq"],
                np.where(
                    trigs["cont_chisq_dof"] > 0,
                    trigs["cont_chisq"] / np.maximum(trigs["cont_chisq_dof"], 1),
                    1.0,
                ),
                a1_weight=0.0,
                b2_weight=0.0,
            ),
            newsnr_sgveto_autochisq(
                trigs["snr"],
                trigs["chisq"] / (2.0 * trigs["chisq_dof"] - 2.0),
                trigs["sg_chisq"],
                np.where(
                    trigs["cont_chisq_dof"] > 0,
                    trigs["cont_chisq"] / np.maximum(trigs["cont_chisq_dof"], 1),
                    1.0,
                ),
            ),
            rtol=1e-6,
        )

    def test_b2_offset_preserves_near_threshold_signal_scale(self):
        # Near threshold (SNR ~ 6.2), a clean signal typically has tra ~ 2.2
        # due to the Gaussian max-over-lag floor (~4.0), while a glitch has tra <= 0.
        snr = np.array([6.2, 10.0], dtype=np.float64)
        br = np.ones(2, dtype=np.float64)
        sg = np.ones(2, dtype=np.float64)
        ac = np.ones(2, dtype=np.float64)
        tra = np.array([2.2, -1.0], dtype=np.float64)

        base = newsnr_sgveto_autochisq(snr, br, sg, ac)
        no_offset = newsnr_sgveto_autochisq_context(
            snr, br, sg, ac, time_reversed_asym=tra, a1_weight=0.0, b2_offset=0.0
        )
        with_offset = newsnr_sgveto_autochisq_context(
            snr, br, sg, ac, time_reversed_asym=tra, a1_weight=0.0, b2_offset=4.0
        )

        # Without offset, the clean SNR=6.2 trigger is pulled well below threshold
        self.assertLess(no_offset[0], 5.0)
        # With offset=4.0, 4.0 + 1.35 * 2.2 = 6.97 >= 6.2 -> zero penalty
        np.testing.assert_allclose(with_offset[0], base[0], rtol=1e-6)
        # Glitch with tra = -1.0 remains heavily penalized
        self.assertLess(with_offset[1], base[1] - 4.0)
        self.assertGreater(with_offset[1], no_offset[1])


if __name__ == "__main__":
    unittest.main()
