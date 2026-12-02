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
"""Time-reversed template chirp-asymmetry signal-consistency test."""

import numpy as np

from pycbc.opt import LimitedSizeDict


class SingleDetTimeReversed:
    """Evaluate forward- vs. time-reversed whitened template asymmetry.

    Parameters
    ----------
    window : float, optional
        Half-width in seconds of the lag search window around the trigger time
        (default: None, disabling the test).
    snr_threshold : float, optional
        Minimum absolute matched-filter SNR required to evaluate the test
        (default: None, evaluating all triggers when enabled).
    snippet_duration : float, optional
        Duration in seconds of the centered whitened snippet (default: None,
        using ``4.0`` seconds when enabled).
    min_self_asymmetry : float, optional
        Minimum denominator floor ``1 - self_rev`` in the asymmetry ratio
        (default: None, using ``0.25`` when enabled).
    """

    name = "timereversed"
    columns = {"time_reversed_asym": np.float32}
    default_values = {"time_reversed_asym": np.nan}

    def __init__(
        self,
        window=None,
        snr_threshold=None,
        snippet_duration=None,
        min_self_asymmetry=None,
    ):
        self.do = window is not None
        self.window = float(window) if window is not None else None
        self.snr_threshold = float(snr_threshold) if snr_threshold is not None else None
        self.snippet_duration = (
            float(snippet_duration) if snippet_duration is not None else 4.0
        )
        self.min_self_asymmetry = (
            float(min_self_asymmetry) if min_self_asymmetry is not None else 0.25
        )
        if self.do and self.window <= 0.0:
            raise ValueError("time_reversed window must be positive")
        if self.snippet_duration <= 0.0:
            raise ValueError("time_reversed snippet_duration must be positive")
        if self.min_self_asymmetry <= 0.0:
            raise ValueError("time_reversed min_self_asymmetry must be positive")
        self._strain_cache = LimitedSizeDict(size_limit=16)
        self._template_cache = LimitedSizeDict(size_limit=512)

    @staticmethod
    def insert_option_group(parser):
        """Register CLI options for the time-reversed chirp-asymmetry test.

        Parameters
        ----------
        parser : argparse.ArgumentParser
            Command-line parser to update.
        """
        group = parser.add_argument_group("Time-Reversed Chirp Asymmetry")
        group.add_argument(
            "--time-reversed-window",
            type=float,
            default=None,
            help="Optional half-width in seconds of the lag search window "
            "for the time-reversed chirp-asymmetry test (default: None, "
            "disabling the test).",
        )
        group.add_argument(
            "--time-reversed-snr-threshold",
            type=float,
            default=None,
            help="Optional minimum |SNR| threshold to evaluate the "
            "time-reversed asymmetry test (default: None, evaluating all "
            "surviving triggers when enabled).",
        )

    @classmethod
    def from_cli(cls, args, **kwargs):
        """Construct a :class:`SingleDetTimeReversed` instance from CLI options.

        Parameters
        ----------
        args : argparse.Namespace
            Parsed command-line arguments.
        **kwargs
            Unused keyword arguments accepted for chain compatibility.

        Returns
        -------
        SingleDetTimeReversed
            Configured test instance.
        """
        return cls(
            window=args.time_reversed_window,
            snr_threshold=args.time_reversed_snr_threshold,
        )

    @staticmethod
    def _analytic_xcorr(d_fft, t_fft, n_samples):
        """Compute complex analytic cross-correlation envelope over ``n_samples``."""
        half = n_samples // 2
        prod = d_fft * np.conj(t_fft)
        full = np.zeros(n_samples, dtype=np.complex128)
        full[0] = prod[0]
        full[1:half] = 2.0 * prod[1:half]
        full[half] = prod[half]
        return np.abs(np.fft.ifft(full))

    def _whitened_strain(self, stilde, f_low):
        """Return lazily cached whitened strain time series for ``stilde``."""
        key = (id(stilde), float(f_low))
        cached = self._strain_cache.get(key)
        if cached is not None:
            return cached

        psd = stilde.psd.numpy().astype(np.float64)
        n_seg = (len(stilde) - 1) * 2
        df = float(stilde.delta_f)
        freqs = np.arange(len(stilde), dtype=np.float64) * df
        band = (freqs >= float(f_low)) & (psd > 0.0)
        band[0] = False
        if len(band) > 1:
            band[-1] = False

        overwhitened = getattr(stilde, "overwhitened", None)
        w_fd = np.zeros(len(stilde), dtype=np.complex128)
        if overwhitened is not None:
            w_fd[band] = overwhitened.numpy()[band] * np.sqrt(psd[band])
        else:
            w_fd[band] = stilde.numpy()[band] / np.sqrt(psd[band])

        w_ts = (np.fft.irfft(w_fd, n=n_seg) * np.sqrt(2.0 * n_seg * df)).astype(
            np.float32
        )
        self._strain_cache[key] = w_ts
        return w_ts

    def _template_spectra(self, template, psd, n_snippet, f_low):
        """Return lazily cached forward/reversed template spectra and self-overlap."""
        params = getattr(template, "params", None)
        template_id = getattr(params, "template_hash", id(template))
        key = (id(psd), template_id, int(n_snippet), float(f_low))
        cached = self._template_cache.get(key)
        if cached is not None:
            return cached

        df_t = float(template.delta_f)
        psd_arr = psd.numpy().astype(np.float64)
        freqs = np.arange(len(template), dtype=np.float64) * df_t
        band = (freqs >= float(f_low)) & (psd_arr > 0.0)
        band[0] = False
        if len(band) > 1:
            band[-1] = False

        h_fd = np.zeros(len(template), dtype=np.complex128)
        h_fd[band] = template.numpy()[band] / np.sqrt(psd_arr[band])
        h_w = np.fft.irfft(h_fd, n=n_snippet) * np.sqrt(2.0 * n_snippet * df_t)
        norm = float(np.linalg.norm(h_w))
        if not np.isfinite(norm) or norm <= 0.0:
            return None
        h_unit = np.roll((h_w / norm).astype(np.float32), n_snippet // 2)
        h_rev = np.roll(h_unit[::-1], 1)

        h_fft = np.fft.rfft(h_unit).astype(np.complex64)
        h_rev_fft = np.fft.rfft(h_rev).astype(np.complex64)
        c_self = self._analytic_xcorr(h_fft, h_rev_fft, n_snippet)
        lag = min(
            n_snippet // 2 - 1,
            max(0, round(self.window * float(n_snippet) * df_t)),
        )
        sl = np.r_[n_snippet - lag : n_snippet, 0 : lag + 1]
        self_rev = float(np.max(c_self[sl]))
        result = (h_fft, h_rev_fft, self_rev, sl)
        self._template_cache[key] = result
        return result

    def evaluate_batch(self, batch, j):
        """Evaluate forward- vs. time-reversed asymmetry for trigger ``j``.

        Parameters
        ----------
        batch : types.SimpleNamespace
            Trigger batch context provided by :class:`SignalConsistencyChain`.
        j : int
            Index of the trigger within ``batch`` to evaluate.

        Returns
        -------
        dict or None
            Mapping ``{'time_reversed_asym': np.float32}``, or ``None`` if the
            test is disabled or skipped.
        """
        if not self.do:
            return None
        if self.snr_threshold is not None and abs(batch.snr[j]) < self.snr_threshold:
            return None
        stilde = batch.stilde
        if stilde is None or getattr(stilde, "psd", None) is None:
            return None

        sample_rate = float((len(stilde) - 1) * 2) * float(stilde.delta_f)
        n_snippet = round(self.snippet_duration * sample_rate)
        n_snippet += n_snippet % 2

        try:
            template = batch.template(j, block_length=n_snippet)
        except TypeError:
            template = batch.template(j)
        psd_t = getattr(template, "psd", None)
        if psd_t is None:
            psd_t = stilde.psd
        n_tmpl = (len(template) - 1) * 2
        if n_tmpl != n_snippet:
            if n_tmpl <= n_snippet or n_tmpl % n_snippet != 0:
                return None
            step = n_tmpl // n_snippet
            from pycbc.types import FrequencySeries

            f_low_t = getattr(template, "f_lower", 0.0)
            params_t = getattr(template, "params", None)
            template = FrequencySeries(
                template.numpy()[::step][: n_snippet // 2 + 1],
                delta_f=float(template.delta_f) * step,
                copy=False,
            )
            template.f_lower = f_low_t
            template.params = params_t
            psd_t = FrequencySeries(
                psd_t.numpy()[::step][: n_snippet // 2 + 1],
                delta_f=float(psd_t.delta_f) * step,
                copy=False,
            )

        f_low = float(getattr(template, "f_lower", 0.0) or 0.0)
        tmpl_data = self._template_spectra(template, psd_t, n_snippet, f_low)
        if tmpl_data is None:
            return None
        h_fft, h_rev_fft, self_rev, lag_slice = tmpl_data

        # Slice centered whitened strain snippet around the physical trigger index
        w_ts = self._whitened_strain(stilde, f_low)
        center = int(batch.time_index[j])
        lo = center - n_snippet // 2
        hi = lo + n_snippet
        if lo >= 0 and hi <= len(w_ts):
            d_win = w_ts[lo:hi]
        else:
            d_win = np.zeros(n_snippet, dtype=np.float32)
            src_lo = max(0, lo)
            src_hi = min(len(w_ts), hi)
            if src_hi > src_lo:
                d_win[src_lo - lo : src_hi - lo] = w_ts[src_lo:src_hi]

        d_fft = np.fft.rfft(d_win).astype(np.complex64)
        c_fwd = self._analytic_xcorr(d_fft, h_fft, n_snippet)
        c_rev = self._analytic_xcorr(d_fft, h_rev_fft, n_snippet)
        fwd_max = float(np.max(c_fwd[lag_slice]))
        rev_max = float(np.max(c_rev[lag_slice]))
        asymmetry = (fwd_max - rev_max) / max(self.min_self_asymmetry, 1.0 - self_rev)
        return {"time_reversed_asym": np.float32(asymmetry)}
