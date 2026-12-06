# Copyright (C) 2026  Alex Nitz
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
"""Fast, zero-setup distance and spectral orbital-phase marginalization."""

import math

import numpy as np
from scipy.special import i0e

from pycbc.distributions import Uniform, UniformPowerLaw

_X8, _W8 = np.polynomial.legendre.leggauss(8)
_X16, _W16 = np.polynomial.legendre.leggauss(16)
_LOG_W8 = np.log(_W8)
_LOG_W16 = np.log(_W16)


def _trapezoid(y, x):
    """Integrate y(x) via trapezoid rule across NumPy 1.x and 2.x."""
    fn = getattr(np, "trapezoid", None)
    if fn is not None:
        return fn(y, x)
    return np.sum(0.5 * (y[1:] + y[:-1]) * (x[1:] - x[:-1]))


def _resolve_distance_prior(
    dist_prior=None,
    dist_locs=None,
    dist_density=None,
    dmin=None,
    dmax=None,
):
    """Build a vectorized ``(log_pdf, dmin, dmax)`` adapter for distance.

    Supports PyCBC univariate distance distributions (with fast NumPy paths
    for ``Uniform``, ``UniformRadius``, and ``UniformPowerLaw``), custom
    callables ``log_pdf(d)`` (when ``dmin`` and ``dmax`` are given), or
    tabulated ``(dist_locs, dist_density)`` pairs.
    """
    if dist_prior is not None:
        if hasattr(dist_prior, "bounds") and hasattr(dist_prior, "logpdf"):
            if "distance" in dist_prior.bounds:
                pmin, pmax = dist_prior.bounds["distance"]
                pname = "distance"
            else:
                pname = dist_prior.params[0]
                pmin, pmax = dist_prior.bounds[pname]
            dmin = float(pmin) if dmin is None else float(dmin)
            dmax = float(pmax) if dmax is None else float(dmax)

            if isinstance(dist_prior, Uniform):
                lognorm = float(dist_prior._lognorm)

                def log_pdf(d):
                    d_arr = np.asarray(d, dtype=np.float64)
                    out = np.full_like(d_arr, lognorm)
                    out[(d_arr < dmin) | (d_arr > dmax)] = -np.inf
                    return out

                return log_pdf, dmin, dmax

            if isinstance(dist_prior, UniformPowerLaw):
                lognorm = float(dist_prior._lognorm)
                power = float(dist_prior.dim - 1.0)

                def log_pdf(d):
                    d_arr = np.asarray(d, dtype=np.float64)
                    out = np.full_like(d_arr, -np.inf)
                    ok = (d_arr >= dmin) & (d_arr <= dmax) & (d_arr > 0.0)
                    out[ok] = lognorm + power * np.log(d_arr[ok])
                    return out

                return log_pdf, dmin, dmax

            def log_pdf(d):
                d_arr = np.asarray(d, dtype=np.float64)
                return np.asarray(dist_prior.logpdf(**{pname: d_arr}), dtype=np.float64)

            return log_pdf, dmin, dmax

        if callable(dist_prior):
            if dmin is None or dmax is None:
                raise ValueError(
                    "dmin and dmax must be provided when dist_prior is a callable"
                )
            return dist_prior, float(dmin), float(dmax)

        raise TypeError(f"Unsupported dist_prior type: {type(dist_prior)}")

    if dist_locs is not None and dist_density is not None:
        locs = np.asarray(dist_locs, dtype=np.float64)
        dens = np.asarray(dist_density, dtype=np.float64)
        if locs.ndim != 1 or dens.ndim != 1 or locs.size != dens.size or locs.size < 2:
            raise ValueError(
                "dist_locs and dist_density must be 1D arrays of matching length >= 2"
            )
        if locs[1] < locs[0]:
            order = np.argsort(locs)
            locs = locs[order]
            dens = dens[order]
        area = float(_trapezoid(dens, locs))
        if area <= 0.0 or not np.isfinite(area):
            raise ValueError("dist_density must have positive finite integral")
        dens = dens / area
        dmin = float(locs[0]) if dmin is None else float(dmin)
        dmax = float(locs[-1]) if dmax is None else float(dmax)

        def log_pdf(d):
            d_arr = np.asarray(d, dtype=np.float64)
            interp = np.interp(d_arr, locs, dens, left=0.0, right=0.0)
            out = np.full_like(d_arr, -np.inf)
            ok = (d_arr >= dmin) & (d_arr <= dmax) & (interp > 0.0)
            out[ok] = np.log(interp[ok])
            return out

        return log_pdf, dmin, dmax

    raise ValueError("Either dist_prior or (dist_locs, dist_density) must be provided")


def _logsumexp_axis1(arr):
    """Overflow-safe row-wise logsumexp handling all-(-inf) rows."""
    m = arr.max(axis=1)
    ok = np.isfinite(m)
    out = np.full(arr.shape[0], -np.inf, dtype=np.float64)
    if np.any(ok):
        out[ok] = m[ok] + np.log(np.exp(arr[ok] - m[ok, None]).sum(axis=1))
    return out


def _gl_eval(sh, hh, d_nodes, log_w_nodes, log_pdf, phase):
    """Evaluate log integrand + quadrature log-weights at distance nodes."""
    u = 1.0 / d_nodes
    if phase:
        x = np.abs(sh) * u
        ll = x + np.log(i0e(x)) - 0.5 * hh * u * u
    else:
        ll = sh * u - 0.5 * hh * u * u
    return ll + log_pdf(d_nodes) + log_w_nodes


def _gl_log_panels(d_a, d_b, x_nodes, log_w_nodes):
    """Gauss-Legendre nodes and log(Jacobian * weight) in y = ln(d_L)."""
    la = np.log(d_a)
    lb = np.log(d_b)
    ym = 0.5 * (la + lb)[:, None]
    yh = 0.5 * (lb - la)[:, None]
    d_nodes = np.exp(ym + yh * x_nodes[None, :])
    lw_nodes = np.log(yh * d_nodes) + log_w_nodes[None, :]
    return d_nodes, lw_nodes


def _gl_u_panels(u_a, u_b, x_nodes, log_w_nodes):
    """Gauss-Legendre nodes and log(Jacobian * weight) in u = 1 / d_L."""
    mid = 0.5 * (u_a + u_b)[:, None]
    half = 0.5 * (u_b - u_a)[:, None]
    u_nodes = mid + half * x_nodes[None, :]
    d_nodes = 1.0 / u_nodes
    lw_nodes = np.log(half * d_nodes * d_nodes) + log_w_nodes[None, :]
    return d_nodes, lw_nodes


def _eval_tails_y8(sh, hh, dmin, dmax, d_hi, d_lo, log_pdf, phase):
    """Evaluate 8-pt GL in y = ln(d_L) on [dmin, d_hi] and [d_lo, dmax]."""
    out = np.full(sh.shape[0], -np.inf, dtype=np.float64)
    lt_ok = d_hi > dmin * (1.0 + 1e-12)
    if np.any(lt_ok):
        d_l, lw_l = _gl_log_panels(
            np.full(np.sum(lt_ok), dmin), d_hi[lt_ok], _X8, _LOG_W8
        )
        out[lt_ok] = _logsumexp_axis1(
            _gl_eval(sh[lt_ok, None], hh[lt_ok, None], d_l, lw_l, log_pdf, phase)
        )
    ut_ok = d_lo < dmax * (1.0 - 1e-12)
    if np.any(ut_ok):
        d_u, lw_u = _gl_log_panels(
            d_lo[ut_ok], np.full(np.sum(ut_ok), dmax), _X8, _LOG_W8
        )
        val_u = _logsumexp_axis1(
            _gl_eval(sh[ut_ok, None], hh[ut_ok, None], d_u, lw_u, log_pdf, phase)
        )
        out[ut_ok] = np.logaddexp(out[ut_ok], val_u)
    return out


def marginalize_distance_gl(
    sh,
    hh,
    dref=1.0,
    dmin=None,
    dmax=None,
    dist_prior=None,
    dist_locs=None,
    dist_density=None,
    phase=False,
    tail_snr_threshold=10.0,
    _resolved_prior=None,
):
    """Zero-setup vectorized 3-region composite Gauss-Legendre distance integral.

    Integrates :math:`\\int_{d_{\\min}}^{d_{\\max}} \\pi(d_L)
    \\exp(\\ell(d_L))\\,dd_L` for ``phase=False``
    (:math:`\\ell(d_L) = r\\,\\Re(S_h) - \\frac{1}{2}r^2 H_h`, with
    :math:`r = d_{\\text{ref}} / d_L`) or ``phase=True``
    (:math:`\\ell(d_L) = r|S_h| + \\ln I_{0,e}(r|S_h|) - \\frac{1}{2}r^2 H_h`).

    Returns a Python ``float`` when ``sh`` and ``hh`` are scalars (or 0-d
    arrays), or a ``numpy.ndarray`` matching the broadcasted input shape.
    """
    if _resolved_prior is None:
        log_pdf, dmin, dmax = _resolve_distance_prior(
            dist_prior=dist_prior,
            dist_locs=dist_locs,
            dist_density=dist_density,
            dmin=dmin,
            dmax=dmax,
        )
    else:
        log_pdf, dmin, dmax = _resolved_prior

    is_scalar = np.ndim(sh) == 0 and np.ndim(hh) == 0
    sh_b, hh_b = np.broadcast_arrays(np.asarray(sh), np.asarray(hh, dtype=np.float64))
    out_shape = sh_b.shape

    sh_real = np.abs(sh_b) if phase else np.real(sh_b)
    sh_flat = np.asarray(sh_real, dtype=np.float64).ravel() * float(dref)
    hh_flat = np.asarray(hh_b, dtype=np.float64).ravel() * float(dref) ** 2

    out = np.zeros(sh_flat.size, dtype=np.float64)
    pos = hh_flat > 0.0
    if not np.any(pos):
        return float(out[0]) if is_scalar else out.reshape(out_shape)

    shp = sh_flat[pos]
    hhp = hh_flat[pos]
    umin = 1.0 / dmax
    umax = 1.0 / dmin
    sig_u = 1.0 / np.sqrt(hhp)
    amp = np.abs(shp) if phase else shp
    uhat = amp / hhp
    uc = np.clip(uhat, umin, umax)

    ulo = np.maximum(umin, uc - 7.0 * sig_u)
    uhi = np.minimum(umax, uc + 7.0 * sig_u)

    if not phase:
        neg = shp < 0.0
        if np.any(neg):
            b = hhp[neg] * umin - shp[neg]
            du = (-b + np.sqrt(b * b + 50.0 * hhp[neg])) / hhp[neg]
            ulo[neg] = umin
            uhi[neg] = np.minimum(umax, umin + np.minimum(du, 7.0 * sig_u[neg]))

    d_hi = 1.0 / uhi
    d_lo = 1.0 / ulo
    snr = amp * sig_u

    need_tail = (
        (snr < tail_snr_threshold)
        | (ulo <= umin * (1.0 + 1e-12))
        | (uhi >= umax * (1.0 - 1e-12))
    )
    broad = (uhi / ulo) > 2.5

    res_p = np.full(shp.size, -np.inf, dtype=np.float64)

    # Region 1 (interior narrow peak): 16-pt GL in u = 1 / d_L
    m_narrow = ~broad
    if np.any(m_narrow):
        d_p, lw_p = _gl_u_panels(ulo[m_narrow], uhi[m_narrow], _X16, _LOG_W16)
        v_p = _logsumexp_axis1(
            _gl_eval(
                shp[m_narrow, None],
                hhp[m_narrow, None],
                d_p,
                lw_p,
                log_pdf,
                phase,
            )
        )
        tail_mask = need_tail[m_narrow]
        if np.any(tail_mask):
            idx = np.flatnonzero(m_narrow)[tail_mask]
            v_t = _eval_tails_y8(
                shp[idx], hhp[idx], dmin, dmax, d_hi[idx], d_lo[idx], log_pdf, phase
            )
            v_p[tail_mask] = np.logaddexp(v_p[tail_mask], v_t)
        res_p[m_narrow] = v_p

    # Region 1 (broad / boundary peak): split at geometric midpoint in ln(d_L)
    if np.any(broad):
        d_mid = np.sqrt(d_hi[broad] * d_lo[broad])
        d1, lw1 = _gl_log_panels(d_hi[broad], d_mid, _X16, _LOG_W16)
        d2, lw2 = _gl_log_panels(d_mid, d_lo[broad], _X16, _LOG_W16)
        v1 = _logsumexp_axis1(
            _gl_eval(shp[broad, None], hhp[broad, None], d1, lw1, log_pdf, phase)
        )
        v2 = _logsumexp_axis1(
            _gl_eval(shp[broad, None], hhp[broad, None], d2, lw2, log_pdf, phase)
        )
        v_b = np.logaddexp(v1, v2)
        v_t = _eval_tails_y8(
            shp[broad], hhp[broad], dmin, dmax, d_hi[broad], d_lo[broad], log_pdf, phase
        )
        res_p[broad] = np.logaddexp(v_b, v_t)

    out[pos] = res_p
    return float(out[0]) if is_scalar else out.reshape(out_shape)


def make_distance_marg_quadrature(
    dref=1.0,
    dmin=None,
    dmax=None,
    dist_prior=None,
    dist_locs=None,
    dist_density=None,
    phase=False,
    tail_snr_threshold=10.0,
):
    """Create a zero-setup callable ``quad_marg(sh, hh, bounds_check=True)``."""
    resolved = _resolve_distance_prior(
        dist_prior=dist_prior,
        dist_locs=dist_locs,
        dist_density=dist_density,
        dmin=dmin,
        dmax=dmax,
    )

    def quad_wrapper(sh, hh, bounds_check=True):  # noqa: ARG001
        return marginalize_distance_gl(
            sh,
            hh,
            dref=dref,
            phase=phase,
            tail_snr_threshold=tail_snr_threshold,
            _resolved_prior=resolved,
        )

    return quad_wrapper


def _choose_n_phi(c_n, q_n, max_order, n_phi=None, rho_max=None):
    """Choose power-of-two FFT grid size resolving peak width ~ 1 / (2 rho_max)."""
    if n_phi is not None:
        n_phi = int(n_phi)
        min_n = 2 * max_order + 2
        if n_phi < min_n:
            raise ValueError(f"n_phi={n_phi} too small for harmonic order {max_order}")
        return n_phi

    if rho_max is None:
        n_idx = np.arange(c_n.shape[-1], dtype=np.float64)
        harm_weight = np.maximum(1.0, 0.5 * n_idx)
        s_bound = np.sum(np.abs(c_n) * harm_weight, axis=-1)
        if q_n is None:
            raise ValueError("Either q_n or rho_max must be provided")
        if q_n.shape[-1] == 1:
            h_min = np.real(q_n[..., 0])
            q_mod = 0.0
        else:
            m_max = (q_n.shape[-1] - 1) // 2
            n_coarse = max(16, 2 ** math.ceil(math.log2(max(2 * m_max + 2, 16))))
            xq = np.zeros((*q_n.shape[:-1], n_coarse // 2 + 1), dtype=np.complex128)
            xq[..., 0] = n_coarse * np.real(q_n[..., m_max])
            if m_max > 0:
                xq[..., 1 : m_max + 1] = (n_coarse / 2.0) * (
                    q_n[..., m_max - 1 :: -1] + np.conj(q_n[..., m_max + 1 :])
                )
            hh_c = np.fft.irfft(xq, n=n_coarse, axis=-1)
            h_min = np.maximum(hh_c.min(axis=-1), 1e-300)
            k_idx = np.arange(1, m_max + 1, dtype=np.float64)
            q_mod = np.sum(k_idx * np.abs(q_n[..., m_max + 1 :]), axis=-1)
        h_sqrt = np.sqrt(np.maximum(h_min, 1e-300))
        rho_max = float(np.max((s_bound + q_mod) / h_sqrt))

    rho_eff = max(float(rho_max), 1.0)
    target = max(64.0, 16.0 * rho_eff, float(2 * max_order + 2))
    return 1 << math.ceil(math.log2(target))


def phase_grid_from_harmonics(c_n, q_n, n_phi=None, rho_max=None):
    """Evaluate ``S_h(phi_r)`` and ``H_h(phi_r)`` on an equispaced grid via ``irfft``.

    Parameters
    ----------
    c_n : array_like, shape (..., n_c + 1)
        Fourier coefficients of :math:`S_h(\\phi_0) = \\Re\\sum_{n=0}^{n_c}
        C_n e^{-i n \\phi_0}`.
    q_n : array_like, shape (..., 2 * m_c + 1)
        Two-sided Fourier coefficients of :math:`H_h(\\phi_0) =
        \\sum_{n=-m_c}^{m_c} Q_n e^{-i n \\phi_0}` ordered from
        ``n = -m_c`` to ``n = +m_c``.
    n_phi : int, optional
        Grid size. Defaults to
        ``max(64, 2**ceil(log2(16 * rho_max)))``.
    rho_max : float, optional
        Upper bound on SNR used to size ``n_phi`` when ``n_phi`` is None.

    Returns
    -------
    sh_grid, hh_grid : ndarray, shape (..., n_phi)
    n_phi : int
    """
    c_arr = np.asarray(c_n, dtype=np.complex128)
    q_arr = np.asarray(q_n, dtype=np.complex128)
    n_c = c_arr.shape[-1] - 1
    if q_arr.shape[-1] % 2 != 1:
        raise ValueError("q_n must have odd length (2*m_c + 1) covering n = -m_c..+m_c")
    m_c = (q_arr.shape[-1] - 1) // 2
    max_order = max(n_c, m_c)

    n_phi = _choose_n_phi(c_arr, q_arr, max_order, n_phi=n_phi, rho_max=rho_max)
    n_spec = n_phi // 2 + 1

    xc = np.zeros((*c_arr.shape[:-1], n_spec), dtype=np.complex128)
    xc[..., 0] = n_phi * np.real(c_arr[..., 0])
    if n_c > 0:
        xc[..., 1 : n_c + 1] = (n_phi / 2.0) * np.conj(c_arr[..., 1:])
    sh_grid = np.fft.irfft(xc, n=n_phi, axis=-1)

    xq = np.zeros((*q_arr.shape[:-1], n_spec), dtype=np.complex128)
    xq[..., 0] = n_phi * np.real(q_arr[..., m_c])
    if m_c > 0:
        xq[..., 1 : m_c + 1] = (n_phi / 2.0) * (
            q_arr[..., m_c - 1 :: -1] + np.conj(q_arr[..., m_c + 1 :])
        )
    hh_grid = np.maximum(np.fft.irfft(xq, n=n_phi, axis=-1), 0.0)

    return sh_grid, hh_grid, n_phi


def phase_grid_from_16pt(sh_16, hh_16, n_phi=None, rho_max=None):
    """Refine 16-pt equispaced ``(sh_16, hh_16)`` via zero-padded ``irfft``."""
    s16 = np.asarray(sh_16, dtype=np.float64)
    h16 = np.asarray(hh_16, dtype=np.float64)
    if s16.shape[-1] != 16 or h16.shape[-1] != 16:
        raise ValueError("sh_16 and hh_16 must have length 16 along the last axis")
    if n_phi is None:
        if rho_max is None:
            rho_16 = np.max(np.abs(s16) / np.sqrt(np.maximum(h16, 1e-300)))
            rho_max = max(1.25 * float(rho_16), 1.0)
        target = max(64.0, 16.0 * float(rho_max))
        n_phi = 1 << math.ceil(math.log2(target))

    xs = np.fft.rfft(s16, axis=-1)
    xh = np.fft.rfft(h16, axis=-1)
    n_spec = n_phi // 2 + 1
    pad_s = np.zeros((*s16.shape[:-1], n_spec), dtype=np.complex128)
    pad_h = np.zeros((*h16.shape[:-1], n_spec), dtype=np.complex128)
    scale = n_phi / 16.0
    pad_s[..., :8] = scale * xs[..., :8]
    pad_h[..., :8] = scale * xh[..., :8]
    pad_s[..., 8] = 0.5 * scale * xs[..., 8]
    pad_h[..., 8] = 0.5 * scale * xh[..., 8]
    sh_grid = np.fft.irfft(pad_s, n=n_phi, axis=-1)
    hh_grid = np.maximum(np.fft.irfft(pad_h, n=n_phi, axis=-1), 0.0)
    return sh_grid, hh_grid, n_phi


def marginalize_phase_fft(
    c_n,
    q_n,
    distance=1.0,
    dref=1.0,
    n_phi=None,
    rho_max=None,
):
    """Exact spectral marginalization over orbital phase ``phi_0`` at fixed distance."""
    is_scalar = np.ndim(c_n) == 1 and np.ndim(q_n) == 1
    sh_grid, hh_grid, n_phi = phase_grid_from_harmonics(
        c_n, q_n, n_phi=n_phi, rho_max=rho_max
    )
    r = float(dref) / np.asarray(distance, dtype=np.float64)
    if np.ndim(r) > 0:
        r = r[..., None]
    ll = r * sh_grid - 0.5 * (r * r) * hh_grid
    ll_2d = ll.reshape(-1, n_phi)
    out = _logsumexp_axis1(ll_2d) - math.log(n_phi)
    if is_scalar:
        return float(out[0])
    return out.reshape(sh_grid.shape[:-1])


def marginalize_phase_distance_fft(
    c_n,
    q_n,
    dref=1.0,
    dmin=None,
    dmax=None,
    dist_prior=None,
    dist_locs=None,
    dist_density=None,
    n_phi=None,
    rho_max=None,
    prune_delta=25.0,
    tail_snr_threshold=10.0,
):
    """Exact spectral ``phi_0`` FFT + bin pruning + composite GL ``d_L`` integral.

    Parameters
    ----------
    c_n : array_like, shape (..., n_c + 1)
        Harmonic coefficients of :math:`S_h(\\phi_0)` at ``dref``.
    q_n : array_like, shape (..., 2 * m_c + 1)
        Two-sided harmonic coefficients of :math:`H_h(\\phi_0)` at ``dref``.
    dref : float, optional
        Fiducial distance at which ``c_n`` and ``q_n`` are evaluated (default 1.0).
    prune_delta : float, optional
        Keep ``phi_0`` bins whose estimated distance-marginalized log-weight
        lies within ``prune_delta`` nats of the peak bin (default 25.0).
    """
    resolved = _resolve_distance_prior(
        dist_prior=dist_prior,
        dist_locs=dist_locs,
        dist_density=dist_density,
        dmin=dmin,
        dmax=dmax,
    )
    log_pdf, dmin_val, dmax_val = resolved

    is_scalar = np.ndim(c_n) == 1 and np.ndim(q_n) == 1
    sh_grid, hh_grid, n_phi = phase_grid_from_harmonics(
        c_n, q_n, n_phi=n_phi, rho_max=rho_max
    )
    out_shape = sh_grid.shape[:-1]
    sh_2d = sh_grid.reshape(-1, n_phi)
    hh_2d = hh_grid.reshape(-1, n_phi)
    n_batch = sh_2d.shape[0]

    # Estimate distance-marginalized log-weight per bin (peak + dmax tail) for pruning
    dref_f = float(dref)
    s_u = sh_2d * dref_f
    h_u = hh_2d * (dref_f * dref_f)
    umin = 1.0 / dmax_val
    umax = 1.0 / dmin_val
    h_safe = np.maximum(h_u, 1e-300)
    uc = np.clip(s_u / h_safe, umin, umax)
    dc = 1.0 / uc
    sig_d = np.minimum(
        dmax_val - dmin_val,
        math.sqrt(2.0 * math.pi) / (np.sqrt(h_safe) * uc * uc),
    )
    l_peak = (
        s_u * uc - 0.5 * h_u * uc * uc + log_pdf(dc) + np.log(np.maximum(sig_d, 1e-300))
    )
    l_tail = (
        s_u * umin
        - 0.5 * h_u * umin * umin
        + float(log_pdf(dmax_val))
        + math.log(dmax_val - dmin_val)
    )
    l_est = np.maximum(l_peak, l_tail)
    keep = l_est >= (l_est.max(axis=1, keepdims=True) - float(prune_delta))

    # Guarantee at least one bin per row
    empty = ~np.any(keep, axis=1)
    if np.any(empty):
        keep[empty, l_est[empty].argmax(axis=1)] = True

    row_idx, col_idx = np.nonzero(keep)
    sh_kept = sh_2d[row_idx, col_idx]
    hh_kept = hh_2d[row_idx, col_idx]

    log_d_marg = marginalize_distance_gl(
        sh_kept,
        hh_kept,
        dref=dref_f,
        phase=False,
        tail_snr_threshold=tail_snr_threshold,
        _resolved_prior=resolved,
    )

    counts = keep.sum(axis=1)
    starts = np.empty(n_batch, dtype=np.intp)
    starts[0] = 0
    if n_batch > 1:
        starts[1:] = np.cumsum(counts[:-1])

    row_max = np.maximum.reduceat(log_d_marg, starts)
    exp_terms = np.exp(log_d_marg - row_max[row_idx])
    row_sum = np.add.reduceat(exp_terms, starts)
    out = row_max + np.log(row_sum) - math.log(n_phi)

    if is_scalar:
        return float(out[0])
    return out.reshape(out_shape)
