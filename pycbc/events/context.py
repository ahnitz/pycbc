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
"""Hollow-window background trigger context feature extraction."""

import numpy as np

from .eventmgr_cython import hollow_rate_counts_cython, hollow_window_counts_cython


class HollowRateContext:
    """Extract hollow-window background trigger-rate context features.

    For each candidate trigger at time ``t``, evaluates the density of context
    triggers in ``[t - outer, t - inner] U [t + inner, t + outer]``:

    - ``hollow_rate_tid``: distinct active templates per second across the
      hollow window (either combined ``'union'`` or symmetric gate-aware
      ``'min_lr'`` taking the minimum across active left/right sides).
    - ``hollow_rate_tid_same``: distinct active templates within
      ``|log10(duration / cand_duration)| <= log_dur_width`` per second.
    - ``hollow_min_lr_hi``: minimum active left/right rate of high-chi-squared
      context triggers (``rchisq > rchisq_thresh`` or ``sg_chisq > sg_thresh``).

    Parameters
    ----------
    outer_window : float, optional
        Outer half-width in seconds of the context window (default: None,
        disabling context extraction).
    inner_window : float, optional
        Inner exclusion half-width in seconds around the candidate trigger
        (default: None, using ``2.0`` s when enabled).
    log_dur_width : float, optional
        Maximum absolute ``log10`` template-duration ratio defining
        same-duration context templates (default: None, using ``0.5`` when
        enabled).
    rchisq_thresh : float, optional
        Reduced power chi-squared threshold marking high-chi-squared context
        triggers (default: None, using ``1.8`` when enabled).
    sg_thresh : float, optional
        Sine-Gaussian chi-squared threshold marking high-chi-squared context
        triggers (default: None, using ``4.0`` when enabled).
    context_file : str, optional
        Optional merged trigger HDF5 file supplying background context
        triggers (default: None, using the target trigger group itself).
    window_mode : str, optional
        How left and right hollow windows are combined: ``'union'`` combines
        both sides, while ``'min_lr'`` takes the minimum across active sides
        with single-side fallback across gates/boundaries (default: None, using
        ``'union'`` when enabled).
    normalize_median : bool, optional
        When True, divide output context rates by the baseline median rates of
        the valid context stream so features are dimensionless across detectors
        and template banks (default: None, disabled).
    """

    columns = (
        "hollow_rate_tid",
        "hollow_rate_tid_same",
        "hollow_min_lr_hi",
    )

    def __init__(
        self,
        outer_window=None,
        inner_window=None,
        log_dur_width=None,
        rchisq_thresh=None,
        sg_thresh=None,
        context_file=None,
        window_mode=None,
        normalize_median=None,
    ):
        self.do = outer_window is not None
        self.outer_window = float(outer_window) if outer_window is not None else None
        self.inner_window = float(inner_window) if inner_window is not None else 2.0
        self.log_dur_width = float(log_dur_width) if log_dur_width is not None else 0.5
        self.rchisq_thresh = float(rchisq_thresh) if rchisq_thresh is not None else 1.8
        self.sg_thresh = float(sg_thresh) if sg_thresh is not None else 4.0
        self.context_file = context_file
        self.window_mode = "union" if window_mode is None else str(window_mode)
        self.normalize_median = bool(normalize_median)

        if self.window_mode not in ("union", "min_lr"):
            raise ValueError(
                f"hollow_rate window_mode must be 'union' or 'min_lr', got {self.window_mode!r}"
            )

        if self.do:
            if self.inner_window <= 0.0:
                raise ValueError("hollow_rate inner_window must be positive")
            if self.outer_window <= self.inner_window:
                raise ValueError("hollow_rate outer_window must exceed inner_window")
            if self.log_dur_width < 0.0:
                raise ValueError("hollow_rate log_dur_width must be non-negative")

    @staticmethod
    def insert_option_group(parser):
        """Register CLI options for hollow-window trigger context extraction.

        Parameters
        ----------
        parser : argparse.ArgumentParser
            Command-line parser to update.
        """
        group = parser.add_argument_group("Hollow-Window Context Rates")
        group.add_argument(
            "--hollow-rate-outer-window",
            type=float,
            default=None,
            help="Optional outer half-width in seconds for hollow-window "
            "background trigger-rate context (default: None, disabling "
            "context extraction).",
        )
        group.add_argument(
            "--hollow-rate-inner-window",
            type=float,
            default=None,
            help="Optional inner exclusion half-width in seconds around the "
            "trigger time (default: None, using 2.0 s when enabled).",
        )
        group.add_argument(
            "--hollow-rate-log-dur-width",
            type=float,
            default=None,
            help="Optional maximum |log10(duration ratio)| for same-duration "
            "template rate (default: None, using 0.5 when enabled).",
        )
        group.add_argument(
            "--hollow-rate-rchisq-thresh",
            type=float,
            default=None,
            help="Optional reduced power chi-squared threshold marking "
            "high-chisq context triggers (default: None, using 1.8 when "
            "enabled).",
        )
        group.add_argument(
            "--hollow-rate-sg-thresh",
            type=float,
            default=None,
            help="Optional sine-Gaussian chi-squared threshold marking "
            "high-chisq context triggers (default: None, using 4.0 when "
            "enabled).",
        )
        group.add_argument(
            "--hollow-rate-context-file",
            type=str,
            default=None,
            help="Optional merged trigger HDF5 file supplying background "
            "context triggers (e.g. FULL_DATA merged triggers when merging "
            "injection triggers; default: None).",
        )
        group.add_argument(
            "--hollow-rate-mode",
            type=str,
            choices=("union", "min_lr"),
            default=None,
            help="Optional left/right hollow-window combination mode "
            "('union' combines both sides; 'min_lr' takes the minimum across "
            "active left/right sides with single-side fallback across gates; "
            "default: None, using 'union' when enabled).",
        )
        group.add_argument(
            "--hollow-rate-normalize-median",
            action="store_true",
            default=None,
            help="Optional flag to divide hollow context rates by the "
            "context stream baseline medians so features are dimensionless "
            "across detectors and template banks (default: None, disabled).",
        )

    @classmethod
    def from_cli(cls, args):
        """Construct a :class:`HollowRateContext` instance from CLI options.

        Parameters
        ----------
        args : argparse.Namespace
            Parsed command-line arguments.

        Returns
        -------
        HollowRateContext
            Configured context extractor instance.
        """
        return cls(
            outer_window=args.hollow_rate_outer_window,
            inner_window=args.hollow_rate_inner_window,
            log_dur_width=args.hollow_rate_log_dur_width,
            rchisq_thresh=args.hollow_rate_rchisq_thresh,
            sg_thresh=args.hollow_rate_sg_thresh,
            context_file=args.hollow_rate_context_file,
            window_mode=args.hollow_rate_mode,
            normalize_median=args.hollow_rate_normalize_median,
        )

    def _compute_window_rates(
        self,
        eval_t,
        eval_dur,
        ctx_t,
        dense_ctx_tid,
        ctx_dur_rank,
        unique_log_dur,
        hi_t,
        n_unique_tids,
        max_rank,
    ):
        """Evaluate raw unnormalized hollow-window rates for target arrays.

        Parameters
        ----------
        eval_t : numpy.ndarray
            Target candidate trigger GPS end times (float64).
        eval_dur : numpy.ndarray
            Target candidate template durations in seconds (float64).
        ctx_t : numpy.ndarray
            Sorted valid context trigger GPS end times (float64).
        dense_ctx_tid : numpy.ndarray
            Dense non-negative template indices aligned with ``ctx_t`` (int32).
        ctx_dur_rank : numpy.ndarray
            1-based Fenwick-tree duration ranks aligned with ``ctx_t`` (int32).
        unique_log_dur : numpy.ndarray
            Sorted unique ``log10`` context durations.
        hi_t : numpy.ndarray
            Sorted GPS end times of high-chi-squared context triggers.
        n_unique_tids : int
            Number of unique compressed context template IDs.
        max_rank : int
            Maximum 1-based Fenwick-tree rank.

        Returns
        -------
        dict of str to numpy.ndarray
            Raw context rate arrays (``hollow_rate_tid``,
            ``hollow_rate_tid_same``, ``hollow_min_lr_hi``) aligned to
            ``eval_t``.
        """
        n_eval = len(eval_t)
        zeros = np.zeros(n_eval, dtype=np.float32)
        if n_eval == 0:
            return {col: zeros.copy() for col in self.columns}

        inner = self.inner_window
        outer = self.outer_window
        half_sec = outer - inner
        win_sec = 2.0 * half_sec

        eval_log_dur = np.log10(np.maximum(eval_dur, 1e-4))
        eval_order = np.argsort(eval_t, kind="mergesort")
        sorted_eval_t = np.ascontiguousarray(eval_t[eval_order], dtype=np.float64)
        sorted_eval_ld = eval_log_dur[eval_order]
        eval_lo_rank = np.ascontiguousarray(
            np.searchsorted(
                unique_log_dur, sorted_eval_ld - self.log_dur_width, side="left"
            )
            + 1,
            dtype=np.int32,
        )
        eval_hi_rank = np.ascontiguousarray(
            np.searchsorted(
                unique_log_dur, sorted_eval_ld + self.log_dur_width, side="right"
            ),
            dtype=np.int32,
        )

        # Evaluate left/right high-chisq trigger counts in sorted order
        if len(hi_t) > 0:
            n_l_hi = np.searchsorted(
                hi_t, sorted_eval_t - inner, side="right"
            ) - np.searchsorted(hi_t, sorted_eval_t - outer, side="left")
            n_r_hi = np.searchsorted(
                hi_t, sorted_eval_t + outer, side="right"
            ) - np.searchsorted(hi_t, sorted_eval_t + inner, side="left")
        else:
            n_l_hi = np.zeros(n_eval, dtype=np.int64)
            n_r_hi = np.zeros(n_eval, dtype=np.int64)

        counts = np.zeros(n_unique_tids, dtype=np.int32)
        bit = np.zeros(max_rank + 1, dtype=np.int32)
        rate_tid = np.empty(n_eval, dtype=np.float32)
        rate_tid_same = np.empty(n_eval, dtype=np.float32)
        min_lr_hi = np.empty(n_eval, dtype=np.float32)

        if self.window_mode == "union":
            out_tid = np.empty(n_eval, dtype=np.int32)
            out_tid_same = np.empty(n_eval, dtype=np.int32)
            hollow_rate_counts_cython(
                sorted_eval_t,
                eval_lo_rank,
                eval_hi_rank,
                ctx_t,
                dense_ctx_tid,
                ctx_dur_rank,
                inner,
                outer,
                counts,
                bit,
                out_tid,
                out_tid_same,
            )
            rate_tid[eval_order] = out_tid / win_sec
            rate_tid_same[eval_order] = out_tid_same / win_sec
            min_lr_hi[eval_order] = (np.minimum(n_l_hi, n_r_hi) / half_sec).astype(
                np.float32
            )
            return {
                "hollow_rate_tid": rate_tid,
                "hollow_rate_tid_same": rate_tid_same,
                "hollow_min_lr_hi": min_lr_hi,
            }

        # Evaluate left and right windows separately for gate-aware min(L, R)
        l_tid = np.empty(n_eval, dtype=np.int32)
        l_same = np.empty(n_eval, dtype=np.int32)
        l_raw = np.empty(n_eval, dtype=np.int32)
        hollow_window_counts_cython(
            np.ascontiguousarray(sorted_eval_t - outer, dtype=np.float64),
            np.ascontiguousarray(sorted_eval_t - inner, dtype=np.float64),
            eval_lo_rank,
            eval_hi_rank,
            ctx_t,
            dense_ctx_tid,
            ctx_dur_rank,
            counts,
            bit,
            l_tid,
            l_same,
            l_raw,
        )

        counts.fill(0)
        bit.fill(0)
        r_tid = np.empty(n_eval, dtype=np.int32)
        r_same = np.empty(n_eval, dtype=np.int32)
        r_raw = np.empty(n_eval, dtype=np.int32)
        hollow_window_counts_cython(
            np.ascontiguousarray(sorted_eval_t + inner, dtype=np.float64),
            np.ascontiguousarray(sorted_eval_t + outer, dtype=np.float64),
            eval_lo_rank,
            eval_hi_rank,
            ctx_t,
            dense_ctx_tid,
            ctx_dur_rank,
            counts,
            bit,
            r_tid,
            r_same,
            r_raw,
        )

        # Treat a side with <3 valid triggers or an empty inner half as gated/edge
        mid = 0.5 * (inner + outer)
        n_l_close = np.searchsorted(
            ctx_t, sorted_eval_t - inner, side="right"
        ) - np.searchsorted(ctx_t, sorted_eval_t - mid, side="left")
        n_r_close = np.searchsorted(
            ctx_t, sorted_eval_t + mid, side="right"
        ) - np.searchsorted(ctx_t, sorted_eval_t + inner, side="left")
        l_active = (l_raw >= 3) & (n_l_close > 0)
        r_active = (r_raw >= 3) & (n_r_close > 0)

        only_r = (~l_active) & r_active
        only_l = l_active & (~r_active)
        comb_tid = np.where(
            only_r, r_tid, np.where(only_l, l_tid, np.minimum(l_tid, r_tid))
        )
        comb_same = np.where(
            only_r, r_same, np.where(only_l, l_same, np.minimum(l_same, r_same))
        )
        comb_hi = np.where(
            only_r, n_r_hi, np.where(only_l, n_l_hi, np.minimum(n_l_hi, n_r_hi))
        )

        rate_tid[eval_order] = (comb_tid / half_sec).astype(np.float32)
        rate_tid_same[eval_order] = (comb_same / half_sec).astype(np.float32)
        min_lr_hi[eval_order] = (comb_hi / half_sec).astype(np.float32)
        return {
            "hollow_rate_tid": rate_tid,
            "hollow_rate_tid_same": rate_tid_same,
            "hollow_min_lr_hi": min_lr_hi,
        }

    def evaluate(
        self,
        end_time,
        template_id,
        template_duration,
        ctx_end_time=None,
        ctx_template_id=None,
        ctx_template_duration=None,
        ctx_chisq=None,
        ctx_chisq_dof=None,
        ctx_sg_chisq=None,
        ctx_cont_chisq_dof=None,
    ):
        """Compute hollow-window context rate features for candidate triggers.

        Parameters
        ----------
        end_time : array_like
            Candidate trigger GPS end times.
        template_id : array_like
            Candidate trigger template indices.
        template_duration : array_like
            Candidate trigger template durations in seconds.
        ctx_end_time : array_like, optional
            Context trigger GPS end times (defaults to ``end_time``).
        ctx_template_id : array_like, optional
            Context trigger template indices (defaults to ``template_id``).
        ctx_template_duration : array_like, optional
            Context trigger template durations in seconds (defaults to
            ``template_duration``).
        ctx_chisq : array_like, optional
            Context trigger power chi-squared values.
        ctx_chisq_dof : array_like, optional
            Context trigger power chi-squared degrees of freedom.
        ctx_sg_chisq : array_like, optional
            Context trigger sine-Gaussian chi-squared values.
        ctx_cont_chisq_dof : array_like, optional
            Context trigger autocorrelation chi-squared degrees of freedom.

        Returns
        -------
        dict of str to numpy.ndarray
            Arrays ``'hollow_rate_tid'``, ``'hollow_rate_tid_same'``, and
            ``'hollow_min_lr_hi'`` of dtype ``np.float32`` aligned to
            ``end_time``.
        """
        eval_t = np.asarray(end_time, dtype=np.float64)
        eval_tid = np.asarray(template_id, dtype=np.int64)
        eval_dur = np.asarray(template_duration, dtype=np.float64)
        n_eval = len(eval_t)

        zeros = np.zeros(n_eval, dtype=np.float32)
        if not self.do or n_eval == 0:
            return {col: zeros.copy() for col in self.columns}

        ctx_t = (
            eval_t
            if ctx_end_time is None
            else np.asarray(ctx_end_time, dtype=np.float64)
        )
        ctx_tid = (
            eval_tid
            if ctx_template_id is None
            else np.asarray(ctx_template_id, dtype=np.int64)
        )
        ctx_dur = (
            eval_dur
            if ctx_template_duration is None
            else np.asarray(ctx_template_duration, dtype=np.float64)
        )
        if len(ctx_t) == 0:
            return {col: zeros.copy() for col in self.columns}

        # Filter context triggers to primary evaluated entries (chisq_dof > 1)
        if ctx_chisq_dof is not None:
            cd = np.asarray(ctx_chisq_dof, dtype=np.float64)
            valid = cd > 1.0
        else:
            valid = np.ones(len(ctx_t), dtype=bool)
            cd = None

        if not np.any(valid):
            return {col: zeros.copy() for col in self.columns}

        ctx_t = ctx_t[valid]
        ctx_tid = ctx_tid[valid]
        ctx_dur = ctx_dur[valid]
        ctx_order = np.argsort(ctx_t, kind="mergesort")
        ctx_t = np.ascontiguousarray(ctx_t[ctx_order], dtype=np.float64)
        ctx_tid = ctx_tid[ctx_order]
        ctx_dur = ctx_dur[ctx_order]

        # Build high-chisq time index and template/duration lookup tables
        hi_mask = np.zeros(len(ctx_t), dtype=bool)
        if ctx_chisq is not None and cd is not None:
            chisq_v = np.asarray(ctx_chisq, dtype=np.float64)[valid][ctx_order]
            rchisq = chisq_v / np.maximum(1.0, 2.0 * cd[valid][ctx_order] - 2.0)
            hi_mask |= rchisq > self.rchisq_thresh
        if ctx_sg_chisq is not None:
            sg_v = np.asarray(ctx_sg_chisq, dtype=np.float32)[valid][ctx_order]
            if ctx_cont_chisq_dof is not None:
                ad_v = np.asarray(ctx_cont_chisq_dof, dtype=np.int32)[valid][ctx_order]
                sg_v = np.where(ad_v > 0, sg_v, 1.0)
            hi_mask |= sg_v > self.sg_thresh
        hi_t = ctx_t[hi_mask] if np.any(hi_mask) else np.empty(0, dtype=np.float64)

        # Map template durations to sorted 1-based Fenwick-tree ranks
        ctx_log_dur = np.log10(np.maximum(ctx_dur, 1e-4))
        unique_log_dur, ctx_inv = np.unique(ctx_log_dur, return_inverse=True)
        ctx_dur_rank = np.ascontiguousarray(ctx_inv + 1, dtype=np.int32)
        max_rank = len(unique_log_dur)

        # Compress template IDs to dense non-negative indices for the sliding table
        _, dense_ctx_tid = np.unique(ctx_tid, return_inverse=True)
        dense_ctx_tid = np.ascontiguousarray(dense_ctx_tid, dtype=np.int32)
        n_unique_tids = int(dense_ctx_tid.max()) + 1

        rates = self._compute_window_rates(
            eval_t,
            eval_dur,
            ctx_t,
            dense_ctx_tid,
            ctx_dur_rank,
            unique_log_dur,
            hi_t,
            n_unique_tids,
            max_rank,
        )

        # Normalize rates by baseline context medians for bank/IFO invariance
        if self.normalize_median:
            base_idx = np.linspace(
                0, len(ctx_t) - 1, min(len(ctx_t), 20000), dtype=np.int64
            )
            base_rates = self._compute_window_rates(
                ctx_t[base_idx],
                ctx_dur[base_idx],
                ctx_t,
                dense_ctx_tid,
                ctx_dur_rank,
                unique_log_dur,
                hi_t,
                n_unique_tids,
                max_rank,
            )
            med_tid = float(np.median(base_rates["hollow_rate_tid"]))
            med_same = float(np.median(base_rates["hollow_rate_tid_same"]))
            if med_tid > 0.0:
                rates["hollow_rate_tid"] = (
                    rates["hollow_rate_tid"] / np.float32(med_tid)
                )
                rates["hollow_min_lr_hi"] = (
                    rates["hollow_min_lr_hi"] / np.float32(med_tid)
                )
            if med_same > 0.0:
                rates["hollow_rate_tid_same"] = (
                    rates["hollow_rate_tid_same"] / np.float32(med_same)
                )

        return rates

    def evaluate_hdf_group(self, trig_file, ifo):
        """Compute hollow-window context features for ``ifo`` in ``trig_file``.

        Parameters
        ----------
        trig_file : h5py.File
            Open HDF5 merged trigger file positioned with ``ifo`` datasets.
        ifo : str
            Detector group name (e.g. ``'H1'``).

        Returns
        -------
        dict of str to numpy.ndarray
            Mapping from context column name to ``np.float32`` arrays aligned to
            ``trig_file[f'{ifo}/end_time']``.
        """
        grp = trig_file[ifo]
        end_time = grp["end_time"][:]
        template_id = grp["template_id"][:]
        template_duration = grp["template_duration"][:]

        if self.context_file is not None:
            import h5py

            with h5py.File(self.context_file, "r") as ctx_f:
                if ifo not in ctx_f:
                    return {
                        col: np.zeros(len(end_time), dtype=np.float32)
                        for col in self.columns
                    }
                cgrp = ctx_f[ifo]
                return self.evaluate(
                    end_time,
                    template_id,
                    template_duration,
                    ctx_end_time=cgrp["end_time"][:],
                    ctx_template_id=cgrp["template_id"][:],
                    ctx_template_duration=cgrp["template_duration"][:],
                    ctx_chisq=cgrp["chisq"][:] if "chisq" in cgrp else None,
                    ctx_chisq_dof=cgrp["chisq_dof"][:] if "chisq_dof" in cgrp else None,
                    ctx_sg_chisq=cgrp["sg_chisq"][:] if "sg_chisq" in cgrp else None,
                    ctx_cont_chisq_dof=cgrp["cont_chisq_dof"][:]
                    if "cont_chisq_dof" in cgrp
                    else None,
                )

        return self.evaluate(
            end_time,
            template_id,
            template_duration,
            ctx_chisq=grp["chisq"][:] if "chisq" in grp else None,
            ctx_chisq_dof=grp["chisq_dof"][:] if "chisq_dof" in grp else None,
            ctx_sg_chisq=grp["sg_chisq"][:] if "sg_chisq" in grp else None,
            ctx_cont_chisq_dof=grp["cont_chisq_dof"][:]
            if "cont_chisq_dof" in grp
            else None,
        )
