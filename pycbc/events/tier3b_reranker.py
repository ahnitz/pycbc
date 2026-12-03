"""Optional bounded Tier 3b CNN glitch reranker for single-detector triggers.

Maps the compact 1D/2D Residual CNN glitchiness logit into a bounded
multiplicative penalty in ``[penalty_floor, 1.0]`` applied to ``newsnr`` so
loud astrophysical signals retain unbounded ranking separation while
non-Gaussian blips and scattered-light artifacts are suppressed.
"""

from typing import Any, List, Optional, Sequence, Tuple

import numpy as np
from pycbc.libutils import import_optional

torch = import_optional("torch")

_DEFAULT_PENALTY_FLOOR = 0.25
_DEFAULT_LOGIT_MIDPOINT = -3.0
_DEFAULT_LOGIT_SLOPE = 3.0
_DEFAULT_DEADBAND_LOGIT = 0.0
_DEFAULT_NUM_THREADS = 4


def _build_resnet_1d2d() -> Any:
    """Construct the CompactResNet1D2D PyTorch module lazily.

    Returns
    -------
    torch.nn.Module
        Unloaded 1D time-series + 2D STFT residual CNN matching the frozen
        Track C ``tier3b_fold*.pt`` architecture (107,185 parameters).
    """
    nn = torch.nn
    F = torch.nn.functional

    class ResBlock1D(nn.Module):
        """Compact 1D residual block with optional strided downsampling."""

        def __init__(self, in_ch: int, out_ch: int, stride: int = 1):
            super().__init__()
            self.conv1 = nn.Conv1d(
                in_ch, out_ch, kernel_size=5, stride=stride, padding=2, bias=False
            )
            self.bn1 = nn.BatchNorm1d(out_ch)
            self.conv2 = nn.Conv1d(
                out_ch, out_ch, kernel_size=5, stride=1, padding=2, bias=False
            )
            self.bn2 = nn.BatchNorm1d(out_ch)
            if stride != 1 or in_ch != out_ch:
                self.shortcut = nn.Sequential(
                    nn.Conv1d(in_ch, out_ch, kernel_size=1, stride=stride, bias=False),
                    nn.BatchNorm1d(out_ch),
                )
            else:
                self.shortcut = nn.Identity()

        def forward(self, x: Any) -> Any:
            out = F.silu(self.bn1(self.conv1(x)))
            out = self.bn2(self.conv2(out))
            return F.silu(out + self.shortcut(x))

    class ResBlock2D(nn.Module):
        """Compact 2D residual block for STFT spectrograms."""

        def __init__(self, in_ch: int, out_ch: int, stride: int = 1):
            super().__init__()
            self.conv1 = nn.Conv2d(
                in_ch, out_ch, kernel_size=3, stride=stride, padding=1, bias=False
            )
            self.bn1 = nn.BatchNorm2d(out_ch)
            self.conv2 = nn.Conv2d(
                out_ch, out_ch, kernel_size=3, stride=1, padding=1, bias=False
            )
            self.bn2 = nn.BatchNorm2d(out_ch)
            if stride != 1 or in_ch != out_ch:
                self.shortcut = nn.Sequential(
                    nn.Conv2d(in_ch, out_ch, kernel_size=1, stride=stride, bias=False),
                    nn.BatchNorm2d(out_ch),
                )
            else:
                self.shortcut = nn.Identity()

        def forward(self, x: Any) -> Any:
            out = F.silu(self.bn1(self.conv1(x)))
            out = self.bn2(self.conv2(out))
            return F.silu(out + self.shortcut(x))

    class CompactResNet1D2D(nn.Module):
        """Compact dual-branch 1D time-series + 2D STFT Residual CNN."""

        def __init__(self):
            super().__init__()
            self.stem1d = nn.Sequential(
                nn.Conv1d(6, 24, kernel_size=7, stride=2, padding=3, bias=False),
                nn.BatchNorm1d(24),
                nn.SiLU(),
            )
            self.b1_1 = ResBlock1D(24, 32, stride=2)
            self.b1_2 = ResBlock1D(32, 48, stride=2)
            self.b1_3 = ResBlock1D(48, 64, stride=2)

            self.stem2d = nn.Sequential(
                nn.Conv2d(2, 16, kernel_size=3, stride=1, padding=1, bias=False),
                nn.BatchNorm2d(16),
                nn.SiLU(),
            )
            self.b2_1 = ResBlock2D(16, 24, stride=2)
            self.b2_2 = ResBlock2D(24, 32, stride=2)

            self.head = nn.Sequential(
                nn.Dropout(0.25),
                nn.Linear(192, 48),
                nn.SiLU(),
                nn.Dropout(0.15),
                nn.Linear(48, 1),
            )

        def forward(self, x1d: Any, x2d: Any) -> Any:
            f1 = self.b1_3(self.b1_2(self.b1_1(self.stem1d(x1d))))
            p1 = torch.cat([f1.mean(dim=-1), f1.amax(dim=-1)], dim=1)
            f2 = self.b2_2(self.b2_1(self.stem2d(x2d)))
            p2 = torch.cat([f2.mean(dim=(2, 3)), f2.amax(dim=(2, 3))], dim=1)
            return self.head(torch.cat([p1, p2], dim=1)).squeeze(-1)

    return CompactResNet1D2D()


class Tier3bCNNGlitchReranker:
    """Optional bounded multiplicative CNN reranker for single-detector triggers.

    When ``checkpoint_paths`` is ``None`` (the default), the reranker is
    disabled, never accesses optional ``torch`` APIs, and acts as an exact
    identity no-op (``penalty = 1.0``, ``newsnr_adj = newsnr``).

    When enabled with one or more ``tier3b_fold*.pt`` checkpoints, it evaluates
    the compact 1D/2D Residual CNN on ``[-2, +2] s`` at ``2048 Hz`` snippets
    (``residual_w``, ``rho_complex``, ``h_w``) and maps the ensemble logit ``z``
    into a bounded multiplicative factor ``penalty in [penalty_floor, 1.0]``:
    for ``z >= deadband_logit``, ``penalty == 1.0`` (preserving stationary
    triggers un-penalized); below ``deadband_logit``, ``penalty`` decays
    smoothly toward ``penalty_floor`` via a normalized logistic curve.

    Parameters
    ----------
    checkpoint_paths : sequence of str, optional
        Paths to saved PyTorch ``state_dict`` checkpoint files. Omitting or
        passing ``None`` disables the reranker cleanly.
    penalty_floor : float, optional
        Minimum multiplicative factor in ``(0, 1]`` applied to ``newsnr``.
        Default is ``None`` (uses ``0.25`` when enabled).
    logit_midpoint : float, optional
        Logistic inflection point on the CNN logit. Default is ``None``
        (uses ``-3.0`` when enabled).
    logit_slope : float, optional
        Logistic steepness parameter (> 0). Default is ``None`` (uses ``3.0``
        when enabled).
    deadband_logit : float, optional
        CNN logit threshold at or above which ``penalty`` equals ``1.0``
        exactly. Default is ``None`` (uses ``0.0`` when enabled).
    num_threads : int, optional
        Number of CPU threads for PyTorch inference when enabled. Default is
        ``None`` (uses ``4`` when enabled).
    """

    def __init__(
        self,
        checkpoint_paths: Optional[Sequence[str]] = None,
        penalty_floor: Optional[float] = None,
        logit_midpoint: Optional[float] = None,
        logit_slope: Optional[float] = None,
        deadband_logit: Optional[float] = None,
        num_threads: Optional[int] = None,
    ):
        self.checkpoint_paths: Optional[List[str]] = (
            [str(p) for p in checkpoint_paths] if checkpoint_paths else None
        )
        self.enabled: bool = (
            self.checkpoint_paths is not None and len(self.checkpoint_paths) > 0
        )

        # Keep disabled state free of arbitrary defaults unless explicitly enabled
        self.penalty_floor: Optional[float] = (
            float(penalty_floor)
            if penalty_floor is not None
            else (_DEFAULT_PENALTY_FLOOR if self.enabled else None)
        )
        self.logit_midpoint: Optional[float] = (
            float(logit_midpoint)
            if logit_midpoint is not None
            else (_DEFAULT_LOGIT_MIDPOINT if self.enabled else None)
        )
        self.logit_slope: Optional[float] = (
            float(logit_slope)
            if logit_slope is not None
            else (_DEFAULT_LOGIT_SLOPE if self.enabled else None)
        )
        self.deadband_logit: Optional[float] = (
            float(deadband_logit)
            if deadband_logit is not None
            else (_DEFAULT_DEADBAND_LOGIT if self.enabled else None)
        )
        self.num_threads: Optional[int] = (
            int(num_threads)
            if num_threads is not None
            else (_DEFAULT_NUM_THREADS if self.enabled else None)
        )

        if self.penalty_floor is not None and not (0.0 < self.penalty_floor <= 1.0):
            raise ValueError(
                f"penalty_floor must be in (0, 1], got {self.penalty_floor}"
            )
        if self.logit_slope is not None and self.logit_slope <= 0.0:
            raise ValueError(f"logit_slope must be > 0, got {self.logit_slope}")

        self._models: List[Any] = []
        self._hann_win: Any = None
        if self.enabled:
            self._load_models()

    @classmethod
    def insert_option_group(cls, parser: Any) -> Any:
        """Add optional Tier 3b CNN reranker CLI flags to an argument parser.

        All options default to ``None``; omitting ``--tier3b-cnn-checkpoints``
        cleanly disables the reranker without requiring ``torch``.

        Parameters
        ----------
        parser : argparse.ArgumentParser or optparse.OptionParser
            CLI parser instance supporting ``add_argument_group``.

        Returns
        -------
        object
            The created option group.
        """
        group = parser.add_argument_group(
            "Optional Tier 3b Bounded CNN Reranker",
            "Optional bounded multiplicative glitch reranker. Omitting "
            "--tier3b-cnn-checkpoints cleanly disables this stage.",
        )
        group.add_argument(
            "--tier3b-cnn-checkpoints",
            nargs="+",
            default=None,
            help="Optional list of Tier 3b CNN .pt checkpoint paths. "
            "Default None disables the reranker.",
        )
        group.add_argument(
            "--tier3b-penalty-floor",
            type=float,
            default=None,
            help="Optional minimum multiplicative penalty in (0, 1] applied "
            "to newsnr when enabled (default None disables or uses 0.25).",
        )
        group.add_argument(
            "--tier3b-logit-midpoint",
            type=float,
            default=None,
            help="Optional logistic midpoint on CNN logit when enabled "
            "(default None disables or uses -3.0).",
        )
        group.add_argument(
            "--tier3b-logit-slope",
            type=float,
            default=None,
            help="Optional logistic slope (> 0) on CNN logit when enabled "
            "(default None disables or uses 3.0).",
        )
        group.add_argument(
            "--tier3b-deadband-logit",
            type=float,
            default=None,
            help="Optional CNN logit deadband above which penalty equals 1.0 "
            "exactly (default None disables or uses 0.0 when enabled).",
        )
        group.add_argument(
            "--tier3b-num-threads",
            type=int,
            default=None,
            help="Optional CPU PyTorch inference thread count when enabled "
            "(default None uses 4).",
        )
        return group

    @classmethod
    def from_cli(cls, args: Any) -> "Tier3bCNNGlitchReranker":
        """Instantiate :class:`Tier3bCNNGlitchReranker` from parsed CLI args.

        Parameters
        ----------
        args : argparse.Namespace
            Parsed CLI arguments produced by a parser configured with
            :meth:`insert_option_group`.

        Returns
        -------
        Tier3bCNNGlitchReranker
            Configured reranker instance (disabled if checkpoint paths are
            omitted / ``None``).
        """
        return cls(
            checkpoint_paths=args.tier3b_cnn_checkpoints,
            penalty_floor=args.tier3b_penalty_floor,
            logit_midpoint=args.tier3b_logit_midpoint,
            logit_slope=args.tier3b_logit_slope,
            deadband_logit=args.tier3b_deadband_logit,
            num_threads=args.tier3b_num_threads,
        )

    def _load_models(self) -> None:
        """Load frozen PyTorch checkpoints and precompute STFT Hann window."""
        torch.set_num_threads(self.num_threads)
        self._hann_win = torch.hann_window(256, dtype=torch.float32)
        models: List[Any] = []
        for ckpt in self.checkpoint_paths:
            model = _build_resnet_1d2d()
            state = torch.load(ckpt, map_location="cpu", weights_only=True)
            model.load_state_dict(state)
            model.eval()
            models.append(model)
        self._models = models

    def preprocess_snippets(
        self,
        residual_w: np.ndarray,
        rho_complex: np.ndarray,
        h_w: np.ndarray,
    ) -> Tuple[Any, Any]:
        """Convert 2048 Hz ``[-2, +2] s`` snippets to 1D and 2D CNN tensors.

        Parameters
        ----------
        residual_w : numpy.ndarray
            Whitened residual ``d_w - A * h_w`` of shape ``(B, 8192)``.
        rho_complex : numpy.ndarray
            Complex matched-filter SNR series of shape ``(B, 8192)``.
        h_w : numpy.ndarray
            Whitened unit-norm template of shape ``(B, 8192)``.

        Returns
        -------
        tuple
            ``(x1d, x2d)`` PyTorch tensors of shapes ``(B, 6, 2048)`` and
            ``(B, 2, 32, 64)``.
        """
        if not self.enabled:
            raise RuntimeError("Cannot preprocess tensors when reranker is disabled.")
        F = torch.nn.functional

        res_arr = np.asarray(residual_w, dtype=np.float32)
        h_arr = np.asarray(h_w, dtype=np.float32)
        rho_arr = np.asarray(rho_complex)
        if res_arr.ndim == 1:
            res_arr = res_arr[None, :]
            h_arr = h_arr[None, :]
            rho_arr = rho_arr[None, :]
        if res_arr.shape[1] != 8192 or h_arr.shape[1] != 8192 or rho_arr.shape[1] != 8192:
            raise ValueError(
                f"Expected 8192-sample snippets ([-2, +2] s at 2048 Hz), "
                f"got shapes {res_arr.shape}, {rho_arr.shape}, {h_arr.shape}"
            )

        b = res_arr.shape[0]
        if b == 0:
            return (
                torch.empty((0, 6, 2048), dtype=torch.float32),
                torch.empty((0, 2, 32, 64), dtype=torch.float32),
            )
        h_scaled = h_arr * np.float32(np.sqrt(8192.0))
        rc_re = rho_arr.real.astype(np.float32)
        rc_im = rho_arr.imag.astype(np.float32)
        rc_abs = np.hypot(rc_re, rc_im)

        # Peak normalization of complex SNR within central +/- 8 ms window
        peak = (
            np.max(rc_abs[:, 4096 - 16 : 4096 + 17], axis=1, keepdims=True)
            + np.float32(1e-6)
        )

        # Downsample 8192 -> 2048 (512 Hz) via 4-sample blocks
        r_blk = res_arr.reshape(b, 2048, 4)
        res_signed = np.arcsinh(np.float32(2.0) * np.mean(r_blk, axis=2))
        res_rms = (
            np.log1p(np.sqrt(np.mean(r_blk * r_blk, axis=2) + np.float32(1e-8)))
            - np.float32(0.6)
        )
        re_512 = np.mean((rc_re / peak).reshape(b, 2048, 4), axis=2)
        im_512 = np.mean((rc_im / peak).reshape(b, 2048, 4), axis=2)
        abs_512 = np.mean((rc_abs / peak).reshape(b, 2048, 4), axis=2)
        h_512 = np.clip(
            np.float32(2.0) * np.mean(h_scaled.reshape(b, 2048, 4), axis=2),
            -5.0,
            5.0,
        )

        x1d = np.stack(
            [res_signed, res_rms, re_512, im_512, abs_512, h_512], axis=1
        ).astype(np.float32)
        x1d_t = torch.from_numpy(x1d)

        # 2D STFT over full 2048 Hz snippet, pooled 4x in frequency -> (B, 2, 32, 64)
        stft_r = torch.stft(
            torch.from_numpy(res_arr),
            n_fft=256,
            hop_length=128,
            window=self._hann_win,
            return_complex=True,
        )
        stft_h = torch.stft(
            torch.from_numpy(h_scaled),
            n_fft=256,
            hop_length=128,
            window=self._hann_win,
            return_complex=True,
        )
        pow_r = torch.log1p((stft_r[:, 1:129, :64].abs() ** 2) / 128.0)
        pow_h = torch.log1p((stft_h[:, 1:129, :64].abs() ** 2) / 128.0)
        x2d_t = F.avg_pool2d(torch.stack([pow_r, pow_h], dim=1), kernel_size=(4, 1))
        return x1d_t, x2d_t

    def predict_logits(
        self,
        residual_w: np.ndarray,
        rho_complex: np.ndarray,
        h_w: np.ndarray,
        batch_size: int = 256,
    ) -> np.ndarray:
        """Predict ensemble CNN logits (higher = more signal-like).

        Parameters
        ----------
        residual_w : numpy.ndarray
            Whitened residual snippets of shape ``(B, 8192)``.
        rho_complex : numpy.ndarray
            Complex SNR snippets of shape ``(B, 8192)``.
        h_w : numpy.ndarray
            Whitened template snippets of shape ``(B, 8192)``.
        batch_size : int, optional
            Inference mini-batch size. Default is ``256``.

        Returns
        -------
        numpy.ndarray
            1-D ``float64`` array of ensemble logits. Returns zeros if the
            reranker is disabled.
        """
        res_arr = np.asarray(residual_w)
        n_items = int(res_arr.shape[0]) if res_arr.ndim > 1 else 1
        if not self.enabled:
            return np.zeros(n_items, dtype=np.float64)

        x1d_t, x2d_t = self.preprocess_snippets(residual_w, rho_complex, h_w)
        if x1d_t.shape[0] == 0:
            return np.zeros(0, dtype=np.float64)
        preds = np.zeros(x1d_t.shape[0], dtype=np.float64)
        with torch.no_grad():
            for model in self._models:
                chunks = []
                for start in range(0, x1d_t.shape[0], batch_size):
                    end = min(start + batch_size, x1d_t.shape[0])
                    chunks.append(model(x1d_t[start:end], x2d_t[start:end]).cpu().numpy())
                preds += np.concatenate(chunks, axis=0).astype(np.float64)
        preds /= float(len(self._models))
        return preds

    def compute_penalty(self, cnn_logits: np.ndarray) -> np.ndarray:
        """Map CNN logits into a bounded multiplicative penalty in ``[floor, 1.0]``.

        Parameters
        ----------
        cnn_logits : numpy.ndarray
            1-D array of CNN logits (higher = more signal-like).

        Returns
        -------
        numpy.ndarray
            Multiplicative penalty factors in ``[penalty_floor, 1.0]``.
        """
        z = np.asarray(cnn_logits, dtype=np.float64)
        if not self.enabled:
            return np.ones_like(z, dtype=np.float64)

        floor = self.penalty_floor
        arg = np.clip(self.logit_slope * (z - self.logit_midpoint), -40.0, 40.0)
        sig = 1.0 / (1.0 + np.exp(-arg))

        if self.deadband_logit is not None:
            db_arg = float(
                np.clip(
                    self.logit_slope * (self.deadband_logit - self.logit_midpoint),
                    -40.0,
                    40.0,
                )
            )
            sig_db = 1.0 / (1.0 + np.exp(-db_arg))
            scaled = np.clip(sig / max(sig_db, 1e-12), 0.0, 1.0)
            penalty = np.where(
                z >= self.deadband_logit, 1.0, floor + (1.0 - floor) * scaled
            )
        else:
            penalty = floor + (1.0 - floor) * sig

        return np.where(np.isfinite(z), np.clip(penalty, floor, 1.0), 1.0)

    def rerank(
        self,
        newsnr: np.ndarray,
        residual_w: Optional[np.ndarray] = None,
        rho_complex: Optional[np.ndarray] = None,
        h_w: Optional[np.ndarray] = None,
        precomputed_logits: Optional[np.ndarray] = None,
        batch_size: int = 256,
    ) -> Tuple[np.ndarray, Optional[np.ndarray], np.ndarray]:
        """Apply bounded multiplicative Tier 3b CNN reranking to ``newsnr``.

        Parameters
        ----------
        newsnr : numpy.ndarray
            Baseline or upstream re-weighted SNR vector.
        residual_w : numpy.ndarray, optional
            Whitened residual snippets ``(B, 8192)`` when ``precomputed_logits``
            is not provided.
        rho_complex : numpy.ndarray, optional
            Complex SNR snippets ``(B, 8192)`` when ``precomputed_logits`` is
            not provided.
        h_w : numpy.ndarray, optional
            Whitened template snippets ``(B, 8192)`` when ``precomputed_logits``
            is not provided.
        precomputed_logits : numpy.ndarray, optional
            Optional precomputed CNN logits for calibration sweeps.
        batch_size : int, optional
            Inference mini-batch size. Default is ``256``.

        Returns
        -------
        tuple
            ``(newsnr_adj, cnn_logits, penalty)`` where ``newsnr_adj`` equals
            ``newsnr * penalty``. When disabled, returns ``(newsnr, None, ones)``.
        """
        base = np.asarray(newsnr, dtype=np.float64)
        if not self.enabled:
            return base.copy(), None, np.ones_like(base, dtype=np.float64)

        if precomputed_logits is not None:
            logits = np.asarray(precomputed_logits, dtype=np.float64)
        else:
            if residual_w is None or rho_complex is None or h_w is None:
                raise ValueError(
                    "Provide residual_w, rho_complex, and h_w when precomputed_logits is None."
                )
            logits = self.predict_logits(
                residual_w, rho_complex, h_w, batch_size=batch_size
            )

        penalty = self.compute_penalty(logits)
        return base * penalty, logits, penalty
