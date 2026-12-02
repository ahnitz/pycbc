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
"""Hierarchical ratio/FIR matched filtering and multi-detector follow-up."""

import bisect
import collections
import logging
import multiprocessing as mp
import time

import numpy as np

from pycbc.filter.matchedfilter import get_cutoff_indices
from pycbc.libutils import import_optional
from pycbc.types import FrequencySeries, TimeSeries, complex64, float32

logger = logging.getLogger(__name__)

_mf_search = import_optional("matchedfilter.search")
_mf_td = import_optional("matchedfilter.time_domain")

# Module-level reference and worker function used by fork-based multiprocessing
# to dispatch individual top-level template hierarchies across worker processes.
_WORKER_CONTROL = None


def _run_top_worker(top_idx):
    t0 = time.perf_counter()
    triggers, followup = _WORKER_CONTROL.run_top(
        top_idx, veto_callback=_WORKER_CONTROL.veto_callback
    )
    return (
        int(top_idx),
        _WORKER_CONTROL._last_template_count,
        time.perf_counter() - t0,
        triggers,
        followup,
        _WORKER_CONTROL._followup_time,
    )


class MatchedFilterRatioControl:
    """
    Control class for hierarchical ratio/FIR matched filtering and
    multi-detector follow-up using ``matchedfilter``.

    Parameters
    ----------
    bank : RatioFilterBank
        The hierarchical ratio/FIR template bank.
    segments : dict of list of FrequencySeries
        Mapping from detector name to list of frequency-domain data segments
        (each with ``.psd`` and ``.analyze`` attached).
    snr_threshold : float
        SNR threshold for primary trigger generation.
    high_frequency_cutoff : float, optional
        High frequency cutoff in Hz (defaults to Nyquist).
    cluster_window : float, optional
        Length of time-clustering window in seconds (default: 0.0).
    group_keep_loudest : int, optional
        Maximum number of loudest primary triggers (by ``|snr|``) to retain per
        leaf group within ``±cluster_window`` before evaluating signal
        consistency and secondary follow-up (default: None, retaining all
        primary triggers in the leaf group).
    followup_snr_threshold : float, optional
        Secondary detector SNR threshold for follow-up triggers (default: None,
        meaning 0.0 when follow-up is enabled via ``followup_bin_width`` and
        ``followup_num_bins``).
    followup_bin_width : float, optional
        Width in seconds of each bin in the follow-up window (default: None).
        Both ``followup_bin_width`` and ``followup_num_bins`` must be provided
        to enable secondary follow-up.
    followup_num_bins : int, optional
        Number of bins in the follow-up window (default: None). Both
        ``followup_bin_width`` and ``followup_num_bins`` must be provided to
        enable secondary follow-up.
    followup_keep_loudest : int, optional
        Maximum number of loudest bin peaks (by ``|snr|``) to retain per
        primary trigger and secondary detector before evaluating signal
        consistency (default: None, retaining all bin peaks).
    false_dismissal : float, optional
        Tolerated probability of missing a signal at ``snr_threshold`` in the
        hierarchical leaf filter (default: 1e-3).
    cores : int, optional
        Number of CPU cores to use for multiprocessing over top-level templates
        (default: 1).
    fd_prefilter : {'gaussian', 'hyperbolic'}, optional
        Optional frequency-domain whitened strain prefilter mode (default:
        None, disabling prefiltering / equivalent to ``'gaussian'``).
    fd_prefilter_delta : float, optional
        Saturation scale ``delta`` in whitened standard deviations for
        ``fd_prefilter='hyperbolic'`` (default: None; required and positive when
        ``fd_prefilter='hyperbolic'``).
    td_prefilter : {'gaussian', 'hyperbolic'}, optional
        Optional time-domain whitened strain prefilter mode (default: None,
        disabling prefiltering / equivalent to ``'gaussian'``).
    td_prefilter_delta : float, optional
        Saturation scale ``delta`` in whitened standard deviations for
        ``td_prefilter='hyperbolic'`` (default: None; required and positive when
        ``td_prefilter='hyperbolic'``).
    unclipped_vetoes : bool, optional
        When True and ``fd_prefilter`` or ``td_prefilter`` is ``'hyperbolic'``,
        evaluate signal-consistency vetoes on the unclipped overwhitened strain
        ``st / st.psd`` while keeping matched-filter SNR thresholding on the
        prefiltered strain (default: False).
    followup_only_ifos : sequence of str, optional
        Optional detector names that skip primary trigger generation and are
        filtered only in follow-up windows around primary triggers from other
        detectors (default: None, running primary search on all detectors).
    """

    def __init__(
        self,
        bank,
        segments,
        snr_threshold,
        high_frequency_cutoff=None,
        cluster_window=0.0,
        group_keep_loudest=None,
        followup_snr_threshold=None,
        followup_bin_width=None,
        followup_num_bins=None,
        followup_keep_loudest=None,
        false_dismissal=1e-3,
        cores=1,
        fd_prefilter=None,
        fd_prefilter_delta=None,
        td_prefilter=None,
        td_prefilter_delta=None,
        unclipped_vetoes=False,
        followup_only_ifos=None,
    ):
        self.bank = bank
        self.segments = segments
        self.instruments = list(segments.keys())
        self.seg_ifos = [ifo for ifo in self.instruments if len(segments[ifo]) > 0]
        self.followup_only_ifos = (
            set(followup_only_ifos) if followup_only_ifos is not None else set()
        )
        self.primary_ifos = [
            ifo for ifo in self.seg_ifos if ifo not in self.followup_only_ifos
        ]
        self._seg_index = {
            ifo: {id(st): idx for idx, st in enumerate(segments[ifo])}
            for ifo in self.seg_ifos
        }
        self.threshold = float(snr_threshold)
        self.delta_f = float(bank.delta_f)
        self.sample_rate = (
            float(round(1.0 / segments[self.seg_ifos[0]][0].delta_t))
            if self.seg_ifos
            else float(bank.sample_rate)
        )
        self.f_high = high_frequency_cutoff
        self.cluster_window_samples = (
            round(float(cluster_window) * int(self.sample_rate))
            if cluster_window
            else 0
        )
        self.group_keep_loudest = group_keep_loudest
        self.followup_threshold = followup_snr_threshold
        self.followup_bin_width = followup_bin_width
        self.followup_num_bins = followup_num_bins
        self.followup_keep_loudest = followup_keep_loudest
        self.do_followup = (
            followup_bin_width is not None and followup_num_bins is not None
        )
        self.followup_window = (
            max(1, round(self.followup_bin_width * self.sample_rate))
            * int(self.followup_num_bins)
            / self.sample_rate
            if self.do_followup
            else 0.0
        )
        self.cores = max(1, int(cores or 1))
        self.veto_callback = None
        self.detector_time = sum(
            (st.analyze.stop - st.analyze.start) / self.sample_rate
            for ifo in self.primary_ifos
            for st in self.segments[ifo]
        )
        self.followup_time = dict.fromkeys(self.instruments)
        self._last_template_count = 0

        # Verify that the bank's FIR tap sample rate is an integer multiple of data rate
        exact_dec = float(bank.sample_rate) / self.sample_rate
        self.decimation = round(exact_dec)
        if abs(exact_dec - self.decimation) > 1e-5 or self.decimation < 1:
            raise ValueError(
                f"Bank sample rate ({bank.sample_rate} Hz) must be an integer "
                f"multiple of data sample rate ({self.sample_rate} Hz)."
            )

        for mode_name, mode_val, delta_val in (
            ("fd_prefilter", fd_prefilter, fd_prefilter_delta),
            ("td_prefilter", td_prefilter, td_prefilter_delta),
        ):
            if mode_val not in (None, "gaussian", "hyperbolic"):
                raise ValueError(
                    f"Unknown {mode_name}: {mode_val!r} "
                    "(expected None, 'gaussian', or 'hyperbolic')."
                )
            if mode_val == "hyperbolic" and (
                delta_val is None
                or not np.isfinite(float(delta_val))
                or float(delta_val) <= 0.0
            ):
                raise ValueError(
                    f"{mode_name}_delta must be positive when {mode_name}='hyperbolic'."
                )
        self.fd_prefilter = fd_prefilter
        self.fd_prefilter_delta = (
            float(fd_prefilter_delta) if fd_prefilter_delta is not None else None
        )
        self.td_prefilter = td_prefilter
        self.td_prefilter_delta = (
            float(td_prefilter_delta) if td_prefilter_delta is not None else None
        )
        self.unclipped_vetoes = bool(unclipped_vetoes)
        self._use_unclipped_vetoes = self.unclipped_vetoes and (
            self.fd_prefilter == "hyperbolic" or self.td_prefilter == "hyperbolic"
        )

        # Configure leaf TimeDomainFilterBank options and pre-overwhiten segments
        self.leaf_options = {
            "tap_sample_rate": int(bank.sample_rate),
            "data_sample_rate": int(self.sample_rate),
            "false_dismissal": float(false_dismissal),
            "binsize": self.cluster_window_samples or None,
        }
        self._decimated_psds = {}
        self.overwhitened = {}
        for ifo in self.seg_ifos:
            ow_segs = []
            for st in segments[ifo]:
                ow = self._overwhiten_segment(st)
                st.overwhitened = st / st.psd if self._use_unclipped_vetoes else ow
                ow_segs.append(ow)
            self.overwhitened[ifo] = ow_segs

    def _overwhiten_segment(self, st):
        """Return overwhitened data for segment ``st``, applying optional FD/TD
        variance-renormalized hyperbolic whitened prefiltering.
        """
        if self.fd_prefilter != "hyperbolic" and self.td_prefilter != "hyperbolic":
            return st / st.psd

        n_series = (len(st) - 1) * 2
        f_low = float(
            getattr(self.bank, "min_f_lower", None)
            or getattr(self.bank, "f_lower", 0.0)
            or 0.0
        )
        kmin, kmax = get_cutoff_indices(f_low, self.f_high, st.delta_f, n_series)
        psd = st.psd.numpy().astype(np.float64)
        arr = st.numpy().astype(np.complex128).copy()
        band = np.zeros(len(arr), dtype=bool)
        band[kmin:kmax] = psd[kmin:kmax] > 0.0
        if not np.any(band):
            return FrequencySeries(
                np.zeros(len(arr), dtype=np.complex64),
                delta_f=st.delta_f,
                epoch=st.epoch,
            )

        # Apply frequency-domain radial hyperbolic soft-limiter before TD transform
        if self.fd_prefilter == "hyperbolic":
            delta_fd = self.fd_prefilter_delta
            r_nodes, r_weights = np.polynomial.laguerre.laggauss(64)
            sigma_fd = float(
                np.sqrt(np.sum(r_weights * r_nodes / (1.0 + r_nodes / (delta_fd**2))))
            )
            fd_scale = np.sqrt(psd[band] / (2.0 * float(st.delta_f)))
            z_fd = arr[band] / fd_scale
            z_fd = z_fd / np.sqrt(1.0 + (np.abs(z_fd) / delta_fd) ** 2) / sigma_fd
            arr[band] = z_fd * fd_scale

        # Apply time-domain hyperbolic soft-limiter on unit-variance whitened strain
        if self.td_prefilter == "hyperbolic":
            delta_td = self.td_prefilter_delta
            x_nodes, x_weights = np.polynomial.hermite_e.hermegauss(64)
            sigma_td = float(
                np.sqrt(
                    np.sum(
                        (x_weights / np.sqrt(2.0 * np.pi))
                        * (x_nodes**2)
                        / (1.0 + (x_nodes / delta_td) ** 2)
                    )
                )
            )
            td_norm = float(np.sqrt(np.sum(band) * float(st.delta_f)))
            w_fd = np.zeros_like(arr)
            w_fd[band] = arr[band] / np.sqrt(psd[band])
            w_ts = (
                FrequencySeries(w_fd, delta_f=st.delta_f, copy=False)
                .to_timeseries()
                .numpy()
                / td_norm
            )
            w_ts = w_ts / np.sqrt(1.0 + (w_ts / delta_td) ** 2) / sigma_td
            w_back = (
                TimeSeries(w_ts * td_norm, delta_t=st.delta_t, copy=False)
                .to_frequencyseries()
                .numpy()
            )
            arr[band] = w_back[band] * np.sqrt(psd[band])

        ow = np.zeros_like(arr)
        ow[band] = arr[band] / psd[band]
        return FrequencySeries(
            ow.astype(np.complex64), delta_f=st.delta_f, epoch=st.epoch
        )

    @staticmethod
    def insert_option_group(parser):
        """Add Ratio/FIR matched-filter and multi-detector follow-up options."""
        group = parser.add_argument_group("Ratio Filter Options")
        group.add_argument(
            "--snr-threshold",
            type=float,
            default=5.5,
            help="SNR threshold for primary trigger generation (default: 5.5).",
        )
        group.add_argument(
            "--high-frequency-cutoff",
            type=float,
            help="Optional high frequency cutoff in Hz (defaults to Nyquist).",
        )
        group.add_argument(
            "--cluster-window",
            type=float,
            default=0.0,
            help="Optional length of clustering window in seconds (default: 0.0).",
        )
        group.add_argument(
            "--group-keep-loudest",
            type=int,
            help="Optional maximum number of loudest primary triggers to "
            "retain per leaf group within +/- --cluster-window before "
            "signal-consistency and secondary follow-up (default: keep all).",
        )
        group.add_argument(
            "--ratio-filter-false-dismissal",
            type=float,
            default=1e-3,
            metavar="PROB",
            help="Optional tolerated probability of missing a signal at the "
            "SNR threshold (default: 1e-3).",
        )
        group.add_argument(
            "--followup-snr-threshold",
            type=float,
            help="Optional secondary detector SNR threshold for follow-up "
            "triggers (defaults to 0.0 when follow-up is enabled via "
            "--followup-bin-width and --followup-num-bins).",
        )
        group.add_argument(
            "--followup-bin-width",
            type=float,
            help="Optional width in seconds of each bin in the follow-up "
            "window (required together with --followup-num-bins to enable "
            "secondary follow-up; default: disabled).",
        )
        group.add_argument(
            "--followup-num-bins",
            type=int,
            help="Optional number of bins in the follow-up window (required "
            "together with --followup-bin-width to enable secondary "
            "follow-up; default: disabled).",
        )
        group.add_argument(
            "--followup-keep-loudest",
            type=int,
            help="Optional maximum number of loudest follow-up bin peaks to "
            "retain per primary trigger and secondary detector (default: keep "
            "all bin peaks).",
        )
        group.add_argument(
            "--cores",
            type=int,
            default=1,
            help="Optional number of CPU cores to use for multiprocessing "
            "over top templates (default: 1).",
        )
        group.add_argument(
            "--fd-whitened-prefilter",
            choices=["gaussian", "hyperbolic"],
            default=None,
            help="Optional frequency-domain whitened strain prefilter "
            "('gaussian' or 'hyperbolic'). Default: None (disabled / gaussian).",
        )
        group.add_argument(
            "--fd-whitened-prefilter-delta",
            type=float,
            default=None,
            help="Optional saturation scale delta (in whitened standard "
            "deviations) when --fd-whitened-prefilter='hyperbolic' "
            "(default: None).",
        )
        group.add_argument(
            "--td-whitened-prefilter",
            choices=["gaussian", "hyperbolic"],
            default=None,
            help="Optional time-domain whitened strain prefilter "
            "('gaussian' or 'hyperbolic'). Default: None (disabled / gaussian).",
        )
        group.add_argument(
            "--td-whitened-prefilter-delta",
            type=float,
            default=None,
            help="Optional saturation scale delta (in whitened standard "
            "deviations) when --td-whitened-prefilter='hyperbolic' "
            "(default: None).",
        )
        group.add_argument(
            "--unclipped-vetoes",
            action="store_true",
            default=False,
            help="Optional flag to evaluate signal-consistency vetoes on the "
            "unclipped overwhitened strain while filtering SNR on the FD/TD "
            "prefiltered strain (default: False).",
        )
        group.add_argument(
            "--followup-only-ifos",
            nargs="+",
            default=None,
            help="Optional detector names (e.g., V1) that skip primary trigger "
            "generation and are filtered only in secondary follow-up windows "
            "around primary triggers from other detectors (default: None).",
        )
        return group

    @classmethod
    def from_cli(cls, args, bank, segments):
        """Construct ``MatchedFilterRatioControl`` from parsed CLI options."""
        return cls(
            bank,
            segments,
            snr_threshold=args.snr_threshold,
            high_frequency_cutoff=args.high_frequency_cutoff,
            cluster_window=args.cluster_window,
            group_keep_loudest=args.group_keep_loudest,
            followup_snr_threshold=args.followup_snr_threshold,
            followup_bin_width=args.followup_bin_width,
            followup_num_bins=args.followup_num_bins,
            followup_keep_loudest=args.followup_keep_loudest,
            false_dismissal=args.ratio_filter_false_dismissal,
            cores=args.cores,
            fd_prefilter=args.fd_whitened_prefilter,
            fd_prefilter_delta=args.fd_whitened_prefilter_delta,
            td_prefilter=args.td_whitened_prefilter,
            td_prefilter_delta=args.td_whitened_prefilter_delta,
            unclipped_vetoes=args.unclipped_vetoes,
            followup_only_ifos=args.followup_only_ifos,
        )

    def run(self, veto_callback=None, top_indices=None, start_time=None):
        """
        Run the hierarchical FIR search across ``top_indices`` and return
        ``(triggers, has_followup)``.

        Parameters
        ----------
        veto_callback : callable, optional
            Signal-consistency callback evaluated on candidate batches.
        top_indices : sequence of int, optional
            Top-level reference indices to filter (defaults to
            ``self.bank.top_indices``).
        start_time : float, optional
            Program start ``time.time()`` timestamp used to report cumulative
            throughput from the start of the program (defaults to the start of
            ``run()``).

        Returns
        -------
        triggers : dict of dict of np.ndarray
            Per-detector trigger column arrays.
        has_followup : dict of int
            Per-detector count of follow-up batches evaluated.
        """
        triggers = {ifo: collections.defaultdict(list) for ifo in self.instruments}
        has_followup = dict.fromkeys(self.instruments, 0)
        self.followup_time = {
            ifo: (
                np.zeros(len(self.bank.table), dtype=np.float64)
                if (ifo in self.followup_only_ifos and self.do_followup)
                else None
            )
            for ifo in self.instruments
        }
        if not self.primary_ifos:
            return triggers, has_followup

        if top_indices is None:
            top_indices = [int(x) for x in self.bank.top_indices]
        else:
            top_indices = [int(x) for x in top_indices]

        if start_time is None:
            start_time = time.time()
        num_tops = len(top_indices)
        n_workers = min(self.cores, max(1, num_tops))
        cores_per_worker = float(self.cores) / n_workers
        completed_templates = 0

        def _collect(results_iter):
            nonlocal completed_templates
            for step, (
                top_idx,
                num_templates,
                round_elapsed,
                worker_trigs,
                worker_followup,
                worker_fup_time,
            ) in enumerate(results_iter, start=1):
                completed_templates += num_templates
                program_elapsed = max(time.time() - start_time, 1e-9)
                round_rate = (num_templates * self.detector_time) / (
                    cores_per_worker * max(round_elapsed, 1e-9)
                )
                program_rate = (completed_templates * self.detector_time) / (
                    self.cores * program_elapsed
                )
                logger.info(
                    "Top template %d/%d (id=%d, %d templates) in %.2f s | "
                    "round throughput: %.0f templates/core | "
                    "program throughput: %.0f templates/core (elapsed %.2f s)",
                    step,
                    num_tops,
                    top_idx,
                    num_templates,
                    round_elapsed,
                    round_rate,
                    program_rate,
                    program_elapsed,
                )
                for ifo in self.instruments:
                    for col, arr in worker_trigs[ifo].items():
                        if len(arr) > 0:
                            triggers[ifo][col].append(arr)
                    has_followup[ifo] += worker_followup[ifo]
                for ifo, gid_map in worker_fup_time.items():
                    arr = self.followup_time.get(ifo)
                    if arr is not None:
                        for gid, dur in gid_map.items():
                            arr[gid] += dur

        if n_workers > 1:
            global _WORKER_CONTROL
            logger.info(
                "Filtering %d top templates across %d detector(s) "
                "(%.1f s detector data, %d cores)...",
                num_tops,
                len(self.seg_ifos),
                self.detector_time,
                n_workers,
            )
            self.veto_callback = veto_callback
            _WORKER_CONTROL = self
            try:
                self.bank.close_filehandler()
                with mp.get_context("fork").Pool(processes=n_workers) as pool:
                    _collect(pool.imap_unordered(_run_top_worker, top_indices))
            finally:
                _WORKER_CONTROL = None
                self.veto_callback = None
        else:
            logger.info(
                "Filtering %d top templates across %d detector(s) "
                "(%.1f s detector data)...",
                num_tops,
                len(self.seg_ifos),
                self.detector_time,
            )

            def _serial_results():
                for idx in top_indices:
                    t0 = time.perf_counter()
                    worker_trigs, worker_followup = self.run_top(
                        idx, veto_callback=veto_callback
                    )
                    yield (
                        idx,
                        self._last_template_count,
                        time.perf_counter() - t0,
                        worker_trigs,
                        worker_followup,
                        self._followup_time,
                    )

            _collect(_serial_results())

        collapsed = {
            ifo: {
                col: np.concatenate(arrs) if arrs else np.empty(0)
                for col, arrs in triggers[ifo].items()
            }
            for ifo in self.instruments
        }
        return collapsed, has_followup

    def run_top(self, top_idx, veto_callback=None):
        """Filter a single top-level reference template hierarchy across all
        segments and detectors, returning ``(triggers, followup_counts)``.
        """
        self.veto_callback = veto_callback
        self._triggers = {
            ifo: collections.defaultdict(list) for ifo in self.instruments
        }
        self._followup = dict.fromkeys(self.instruments, 0)
        self._followup_time = {
            ifo: {} for ifo in self.followup_only_ifos if ifo in self.seg_ifos
        }

        if not self.primary_ifos:
            return {ifo: {} for ifo in self.instruments}, self._followup

        # Build the Inner/Leaf filter tree below this top-level reference template
        children, self._groups = self.bank.build_children(int(top_idx))
        self._last_template_count = sum(
            len(fine_indices) for fine_indices, _, _ in self._groups.values()
        )
        if not self._groups:
            return {ifo: {} for ifo in self.instruments}, self._followup

        # Decompress and band-limit the top-level reference waveform
        self.top_template = self.bank.get_coarse_template(int(top_idx))
        first_seg = self.segments[self.primary_ifos[0]][0]
        n_series = (len(first_seg) - 1) * 2
        kmin, kmax = get_cutoff_indices(
            self.top_template.f_lower,
            self.f_high,
            self.delta_f,
            n_series,
        )
        self.top_template[:kmin] = 0
        self.top_template[kmax:] = 0

        # Calibrate the leaf gates on each detector's own noise spectrum: one
        # expected signal power profile per detector, from its first segment's PSD
        profiles = {
            ifo: (
                _mf_td.reference_profile(
                    self.top_template,
                    self.segments[ifo][0].psd,
                    float(self.top_template.f_lower or 0.0),
                    float(self.f_high or 0.0),
                    self.delta_f,
                ),
                self.delta_f,
            )
            for ifo in self.seg_ifos
        }
        self.root = _mf_search.Root(
            self.top_template,
            (kmin, kmax),
            children=children,
            profile=profiles,
            node_id=int(top_idx),
        )
        self.search = _mf_search.HierarchicalSearch(
            [self.root],
            threshold=self.threshold,
            leaf_options=self.leaf_options,
        )

        self._fine_correlations = {}
        self._ref_blocks = {}
        self._root_series_cache = {}
        self._ancestor_banks = {}
        self._batch = None

        # Normalize each segment's root C2R IFFT output to unit-variance SNR
        inputs = {
            ifo: _mf_search.BlockInput(
                self.overwhitened[ifo],
                [(st.analyze.start, st.analyze.stop) for st in segs],
                lambda _root, chunk, segs=segs: (
                    2.0
                    * segs[chunk].delta_f
                    * segs[chunk].delta_t
                    / (
                        np.sqrt(self.top_template.sigmasq(segs[chunk].psd))
                        * self.decimation
                    )
                ),
                tags=list(segs),
            )
            for ifo in self.primary_ifos
            for segs in (self.segments[ifo],)
        }
        self.search.run(inputs, on_peaks=self._on_peaks)

        # Concatenate per-batch trigger lists into flat arrays per detector
        collapsed = {
            ifo: {
                col: np.concatenate(arrs) if arrs else np.empty(0)
                for col, arrs in self._triggers[ifo].items()
            }
            for ifo in self.instruments
        }
        return collapsed, self._followup

    def _root_series(self, ifo, stilde, unclipped=False):
        """Return lazily cached root SNR series for ``(ifo, stilde, unclipped)``."""
        key = (ifo, id(stilde), bool(unclipped))
        ref_snr = self._root_series_cache.get(key)
        if ref_snr is None:
            k0, k1 = self.root.band
            n_root = 2 * (len(stilde) - 1)
            scale = (
                2.0
                * float(stilde.delta_f)
                * float(stilde.delta_t)
                / (
                    np.sqrt(float(self.top_template.sigmasq(stilde.psd)))
                    * self.decimation
                )
            )
            if unclipped:
                ow = stilde.overwhitened.numpy()
            else:
                ow = self.overwhitened[ifo][self._seg_index[ifo][id(stilde)]].numpy()
            prod = np.zeros(len(stilde), dtype=np.complex128)
            prod[k0:k1] = np.conj(self.root.spectrum[k0:k1]) * ow[k0:k1]
            ref_snr = (np.fft.irfft(prod, n=n_root) * (scale * n_root)).astype(
                np.float32
            )
            self._root_series_cache[key] = ref_snr
        return ref_snr

    def _parent_block(self, ifo, cid, stilde, tstart, length, unclipped=False):
        """Return parent SNR slice ``[tstart : tstart + length]`` for leaf group
        ``cid``, applying any intermediate ``Inner`` FIR stages.
        """
        ref_root = self._root_series(ifo, stilde, unclipped=unclipped)
        _, _, ancestors = self._groups[cid]
        if not ancestors:
            return ref_root[tstart : tstart + length]

        # Lazily construct one TimeDomainFilterBank per ancestor FIR stage for cid
        stages = self._ancestor_banks.get(cid)
        if stages is None:
            stages = [
                (
                    _mf_td.TimeDomainFilterBank(
                        np.ascontiguousarray(
                            taps[:cnt],
                            dtype=(
                                np.complex64 if np.iscomplexobj(taps) else np.float32
                            ),
                        )[None, :],
                        np.array([cnt], dtype=np.int64),
                        engine="corr",
                    ),
                    int(cnt),
                    bool(np.iscomplexobj(taps)),
                )
                for taps, cnt in ancestors
            ]
            self._ancestor_banks[cid] = stages

        # Correlate only the local slice padded by the cumulative ancestor tap reach
        pad = sum(cnt for _, cnt, _ in stages)
        lo = max(0, tstart - pad)
        hi = min(len(ref_root), tstart + length + pad)
        cur = ref_root[lo:hi]
        w0 = tstart - lo
        w1 = w0 + length
        for idx, (bank, _, is_cplx) in enumerate(stages):
            rem_pad = sum(cnt for _, cnt, _ in stages[idx + 1 :])
            win = [(max(0, w0 - rem_pad), min(len(cur), w1 + rem_pad))]
            out = bank.correlate_series(cur, windows=win, template_index=0)
            cur = (
                out.real.astype(np.float32)
                if (np.isrealobj(cur) and not is_cplx)
                else out
            )
        return cur[w0:w1]

    def fine_correlation(self, j, reach=0):
        """Return ``(corr, index)`` for trigger ``j`` in the current batch over
        one leaf FFT block around the trigger, re-centering if ``reach`` extends
        into the FIR wrap-around region.
        """
        ifo, leaf_bank, cid, local_idxs, t_idxs, tstarts, ref_snr, stilde = self._batch
        i = int(local_idxs[j])
        t = int(t_idxs[j])
        tstart = int(tstarts[j])
        n = leaf_bank.get_block_length(i)
        half = int(leaf_bank.effective_data_counts[i]) // 2
        seg_len = len(ref_snr) if ref_snr is not None else 2 * (len(stilde) - 1)

        # Re-center the FFT block if the requested reach enters the FIR wrap region
        if t - reach - tstart < half or t + reach - tstart >= n - half:
            tstart = min(max(t - n // 2, 0), seg_len - n)
        if t - reach - tstart < half or t + reach - tstart >= n - half:
            return None, None

        # Multiply the leaf FIR spectrum by the FFT of the parent SNR block
        key = (ifo, id(stilde), cid, i, tstart)
        if key not in self._fine_correlations:
            block_key = (ifo, id(stilde), cid, tstart, n)
            if block_key not in self._ref_blocks:
                ref_block = (
                    ref_snr[tstart : tstart + n]
                    if (ref_snr is not None and not self._use_unclipped_vetoes)
                    else self._parent_block(
                        ifo,
                        cid,
                        stilde,
                        tstart,
                        n,
                        unclipped=self._use_unclipped_vetoes,
                    )
                )
                self._ref_blocks[block_key] = np.fft.fft(ref_block).astype(np.complex64)
            corr = FrequencySeries(
                leaf_bank.get_filter_f(i) * self._ref_blocks[block_key] / n,
                delta_f=self.sample_rate / n,
            )
            self._fine_correlations[key] = corr
        return self._fine_correlations[key], t - tstart

    def _on_peaks(self, ctx):
        """Record primary triggers for each detector and follow up surviving
        primaries in secondary detectors.
        """
        self._fine_correlations.clear()
        self._ref_blocks.clear()
        primaries = {
            ifo: self._record_triggers(ctx, ifo, res) for ifo, res in ctx.peaks.items()
        }
        has_fup_targets = len(ctx.channels) > 1 or any(
            ifo in self.seg_ifos for ifo in self.followup_only_ifos
        )
        if self.do_followup and has_fup_targets:
            self._follow_up_secondaries(ctx, primaries)

    def _record_triggers(
        self, ctx, ifo, res, is_followup=False, stilde=None, ref_snr=None
    ):
        """Apply ``self.veto_callback`` (if set) to ``res`` and append surviving
        triggers for ``ifo``.
        """
        ids_local = res.template_indices
        t_idxs = res.sample_indices
        if len(ids_local) == 0:
            return ids_local, t_idxs

        # Map leaf-local template indices and sample lags to fine-bank indices and times
        coarse_index = ctx.leaf.node_id
        fine_indices, shifts, _ = self._groups[coarse_index]
        if stilde is None:
            stilde = ctx.tags[ifo]
        if ref_snr is None and ifo in ctx.channels:
            ref_snr = ctx.series(ifo)
        snrs = res.snr
        tstarts = res.block_starts
        phys_t = t_idxs - (shifts[ids_local] if shifts is not None else 0)
        gids = fine_indices[ids_local]

        # Thin primary triggers per leaf group within +/- cluster_window if configured
        if (
            not is_followup
            and self.group_keep_loudest is not None
            and len(ids_local) > self.group_keep_loudest
        ):
            win = self.cluster_window_samples
            kept_times = []
            sel = []
            for j in np.argsort(np.abs(snrs))[::-1]:
                t_j = int(phys_t[j])
                lo = bisect.bisect_left(kept_times, t_j - win)
                hi = bisect.bisect_right(kept_times, t_j + win)
                if hi - lo < self.group_keep_loudest:
                    bisect.insort(kept_times, t_j)
                    sel.append(j)
            sel = np.sort(sel)
            ids_local = ids_local[sel]
            t_idxs = t_idxs[sel]
            snrs = snrs[sel]
            tstarts = tstarts[sel]
            phys_t = phys_t[sel]
            gids = gids[sel]

        # Evaluate signal-consistency vetoes on the trigger batch and filter survivors
        vals = {}
        if self.veto_callback is not None:
            leaf_bank = self.search.leaf_bank(self.root, ctx.leaf, ifo)
            self._batch = (
                ifo,
                leaf_bank,
                coarse_index,
                ids_local,
                t_idxs,
                tstarts,
                ref_snr,
                stilde,
            )

            def _template(j):
                tmplt = self.bank.reconstruct_fine_template(
                    self.top_template,
                    coarse_index,
                    ids_local[j],
                    leaf_bank,
                )
                step = round(tmplt.delta_f / stilde.delta_f)
                psd_key = (id(stilde.psd), step, len(tmplt))
                dec_psd = self._decimated_psds.get(psd_key)
                if dec_psd is None:
                    dec_psd = stilde.psd[::step][: len(tmplt)]
                    self._decimated_psds[psd_key] = dec_psd
                tmplt.psd = dec_psd
                return tmplt

            group_ids = np.full(len(ids_local), coarse_index, dtype=np.int64)
            kept, vals = self.veto_callback(
                snrs,
                phys_t,
                group_ids,
                _template,
                self.fine_correlation,
                stilde=stilde,
                is_followup=is_followup,
            )
            if not np.all(kept):
                ids_local = ids_local[kept]
                t_idxs = t_idxs[kept]
                snrs = snrs[kept]
                phys_t = phys_t[kept]
                gids = gids[kept]
                vals = {k: v[kept] for k, v in vals.items()}
                if len(ids_local) == 0:
                    return ids_local, t_idxs

        # Convert segment-relative sample indices to cumulative indices and record
        offset = (
            stilde.cumulative_index - stilde.analyze.start
            if getattr(stilde, "analyze", None) is not None
            else 0
        )
        sigmasq = self.top_template.sigmasq(stilde.psd) * (
            self.bank.sigma_rescale(gids) ** 2
        )
        batch = {
            "template_id": gids,
            "time_index": (phys_t + offset).astype(np.int64),
            "snr": snrs.astype(complex64),
            "sigmasq": sigmasq.astype(float32),
            "is_followup": np.full(len(ids_local), is_followup, dtype=bool),
            **vals,
        }
        for col, arr in batch.items():
            self._triggers[ifo][col].append(arr)
        return ids_local, t_idxs

    def _follow_up_secondaries(self, ctx, primaries):
        """Refilter surviving primary triggers from each primary detector in all
        other active detectors (including follow-up-only detectors) across the
        configured follow-up window.
        """
        bs = max(1, round(self.followup_bin_width * self.sample_rate))
        wlen = self.followup_num_bins * bs
        half = (self.followup_num_bins // 2) * bs + bs // 2
        fup_thresh = (
            0.0 if self.followup_threshold is None else float(self.followup_threshold)
        )
        cid = ctx.leaf.node_id

        # Follow up surviving primaries from each primary IFO in all other IFOs
        for ifo_a in ctx.channels:
            ids, t_idxs = primaries[ifo_a]
            if len(ids) == 0:
                continue
            st_a = ctx.tags[ifo_a]
            t0_a, dt_a = float(st_a.start_time), float(st_a.delta_t)
            for ifo_b in self.seg_ifos:
                if ifo_b == ifo_a:
                    continue
                is_fup_only = ifo_b in self.followup_only_ifos
                if not is_fup_only and ifo_b not in ctx.channels:
                    continue
                target_segs = (
                    self.segments[ifo_b] if is_fup_only else (ctx.tags[ifo_b],)
                )
                leaf_bank = (
                    self.search.leaf_bank(self.root, ctx.leaf, ifo_b)
                    if is_fup_only
                    else None
                )
                fine_indices = self._groups[cid][0] if is_fup_only else None
                profile_b = (
                    self.search._call_profile(self.root, ifo_b) if is_fup_only else None
                )
                for st_b in target_segs:
                    t0_b, dt_b = float(st_b.start_time), float(st_b.delta_t)
                    v0, v1 = st_b.analyze.start, st_b.analyze.stop
                    n_root = 2 * (len(st_b) - 1) if is_fup_only else 0
                    for local_id, t_a in zip(ids, t_idxs, strict=False):
                        t_center = round((t0_a + int(t_a) * dt_a - t0_b) / dt_b)
                        if is_fup_only and (
                            t_center + half <= v0 or t_center - half >= v1
                        ):
                            continue
                        # Shift window by integer bins to stay in ifo_b's valid region
                        raw_start = t_center - half
                        if raw_start + wlen > v1:
                            raw_start -= ((raw_start + wlen - v1 + bs - 1) // bs) * bs
                        if raw_start < v0:
                            raw_start += ((v0 - raw_start + bs - 1) // bs) * bs
                        start = raw_start
                        stop = start + ((min(start + wlen, v1) - start) // bs) * bs
                        if start >= stop:
                            continue
                        self._followup[ifo_b] += 1
                        if is_fup_only:
                            idx_local = int(local_id)
                            gid = int(fine_indices[idx_local])
                            self._followup_time[ifo_b][gid] = (
                                self._followup_time[ifo_b].get(gid, 0.0)
                                + (stop - start) * dt_b
                            )
                            pad = max(
                                int(leaf_bank.get_block_length(idx_local)),
                                int(leaf_bank.effective_data_counts[idx_local]),
                            )
                            lo = max(0, start - pad)
                            hi = min(n_root, stop + pad)
                            parent_slice = self._parent_block(
                                ifo_b, cid, st_b, lo, hi - lo, unclipped=False
                            )
                            res = leaf_bank.filter_series(
                                parent_slice,
                                windows=slice(start - lo, stop - lo),
                                binsize=bs,
                                threshold=fup_thresh,
                                template_index=idx_local,
                                profile=profile_b,
                            )
                            if res.snr.size:
                                res = res._replace(
                                    sample_indices=res.sample_indices + lo,
                                    block_starts=res.block_starts + lo,
                                )
                        else:
                            res = ctx.refilter(
                                ifo_b,
                                windows=slice(start, stop),
                                binsize=bs,
                                threshold=fup_thresh,
                                template_index=int(local_id),
                            )
                        if res.snr.size:
                            if (
                                self.followup_keep_loudest is not None
                                and res.snr.size > self.followup_keep_loudest
                            ):
                                keep_idx = np.sort(
                                    np.argpartition(
                                        np.abs(res.snr), -self.followup_keep_loudest
                                    )[-self.followup_keep_loudest :]
                                )
                                res = type(res)(*(arr[keep_idx] for arr in res))
                            self._record_triggers(
                                ctx,
                                ifo_b,
                                res,
                                is_followup=True,
                                stilde=st_b,
                                ref_snr=None,
                            )
