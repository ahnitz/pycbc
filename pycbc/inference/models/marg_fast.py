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
_LOG_W8, _LOG_W16 = np.log(_W8), np.log(_W16)


def _row_logsumexp(arr):
    m, out = arr.max(axis=1), np.full(arr.shape[0], -np.inf, dtype=np.float64)
    if np.any(ok := np.isfinite(m)):
        out[ok] = m[ok] + np.log(np.exp(arr[ok] - m[ok, None]).sum(axis=1))
    return out


def _pl_logpdf(ln0, pwr, d0, d1):
    def log_pdf(d):
        da = np.asarray(d, dtype=np.float64)
        ok = (da >= d0) & (da <= d1) & (da > 0.0)
        out = np.full_like(da, -np.inf)
        out[ok] = ln0 if pwr == 0.0 else ln0 + pwr * np.log(da[ok])
        return out

    return log_pdf


def _resolve_distance_spec(
    dist_prior=None, dist_locs=None, dist_density=None, dmin=None, dmax=None
):
    """Return ``(log_pdf, dmin, dmax, powerlaw_meta)`` for distance integration."""
    dp, locs, dens = dist_prior, dist_locs, dist_density
    if dp is not None:
        if hasattr(dp, "bounds") and hasattr(dp, "logpdf"):
            pn = "distance" if "distance" in dp.bounds else dp.params[0]
            d0 = float(dp.bounds[pn][0] if dmin is None else dmin)
            d1 = float(dp.bounds[pn][1] if dmax is None else dmax)
            if isinstance(dp, (Uniform, UniformPowerLaw)):
                ln0 = float(dp._lognorm)
                pwr = 0.0 if isinstance(dp, Uniform) else float(dp.dim - 1.0)
                return _pl_logpdf(ln0, pwr, d0, d1), d0, d1, (ln0, pwr)
            lp = lambda d: np.asarray(dp.logpdf(**{pn: np.asarray(d, float)}), float)  # noqa: E731
            return lp, d0, d1, None
        if callable(dp) and dmin is not None and dmax is not None:
            return dp, float(dmin), float(dmax), None
        raise ValueError("Unsupported dist_prior or missing (dmin, dmax)")
    if locs is None or dens is None:
        raise ValueError("Either dist_prior or (dist_locs, dist_density) required")
    la, da = np.asarray(locs, float), np.asarray(dens, float)
    if la.ndim != 1 or da.ndim != 1 or la.size != da.size or la.size < 2:
        raise ValueError("dist_locs and dist_density must match and have size >= 2")
    if la[1] < la[0]:
        o = np.argsort(la)
        la, da = la[o], da[o]
    trap = getattr(np, "trapezoid", None)
    a0 = trap(da, la) if trap else np.sum(0.5 * (da[1:] + da[:-1]) * np.diff(la))
    if (area := float(a0)) <= 0.0 or not np.isfinite(area):
        raise ValueError("dist_density must have positive finite integral")
    da, l0, l1 = da / area, la[0], la[-1]
    d0, d1 = float(l0 if dmin is None else dmin), float(l1 if dmax is None else dmax)

    def _tab(d):
        a = np.asarray(d, float)
        itp = np.interp(a, la, da, 0.0, 0.0)
        ok = (a >= d0) & (a <= d1) & (itp > 0.0)
        return np.where(ok, np.log(np.maximum(itp, 1e-300)), -np.inf)

    return _tab, d0, d1, None


def _gl_seg(sh, hh, da, db, gx, glw, log_pdf, phase, u_mode=False):
    a, b = (da, db) if u_mode else (np.log(da), np.log(db))
    m, h = 0.5 * (a + b)[:, None], 0.5 * (b - a)[:, None]
    arg = m + h * gx[None]
    dn = 1.0 / arg if u_mode else np.exp(arg)
    lwn = np.log(h * (dn * dn if u_mode else dn)) + glw[None]
    u = arg if u_mode else 1.0 / dn
    x = np.abs(sh[:, None]) * u if phase else None
    ll = (x + np.log(i0e(x)) if phase else sh[:, None] * u) - 0.5 * hh[:, None] * u * u
    return _row_logsumexp(ll + log_pdf(dn) + lwn)


def _gl_python(s, h, dr, d0, d1, lp, ph, ts):
    sf, hf, out = s * float(dr), h * float(dr) ** 2, np.zeros(s.size, float)
    if not np.any(pos := hf > 0.0):
        return out
    sp, hp = sf[pos], hf[pos]
    u0, u1, sg = 1.0 / d1, 1.0 / d0, 1.0 / np.sqrt(hp)
    amp = np.abs(sp) if ph else sp
    uc = np.clip(amp / hp, u0, u1)
    lo, hi = np.maximum(u0, uc - 7.0 * sg), np.minimum(u1, uc + 7.0 * sg)
    if not ph and np.any(neg := sp < 0.0):
        b = hp[neg] * u0 - sp[neg]
        du = (-b + np.sqrt(b * b + 50.0 * hp[neg])) / hp[neg]
        lo[neg], hi[neg] = u0, np.minimum(u1, u0 + np.minimum(du, 7.0 * sg[neg]))
    d_hi, d_lo = 1.0 / hi, 1.0 / lo
    nt = (amp * sg < ts) | (lo <= u0 * (1 + 1e-12)) | (hi >= u1 * (1 - 1e-12))
    br, res = (hi / lo) > 2.5, np.full(sp.size, -np.inf, float)
    if np.any(mn := ~br):
        res[mn] = _gl_seg(sp[mn], hp[mn], lo[mn], hi[mn], _X16, _LOG_W16, lp, ph, True)
    if np.any(br):
        dm = np.sqrt(d_hi[br] * d_lo[br])
        v1 = _gl_seg(sp[br], hp[br], d_hi[br], dm, _X16, _LOG_W16, lp, ph)
        v2 = _gl_seg(sp[br], hp[br], dm, d_lo[br], _X16, _LOG_W16, lp, ph)
        res[br] = np.logaddexp(v1, v2)
    if np.any(m := nt & (d_hi > d0 * (1 + 1e-12))):
        o = np.full(int(np.sum(m)), d0)
        res[m] = np.logaddexp(
            res[m], _gl_seg(sp[m], hp[m], o, d_hi[m], _X8, _LOG_W8, lp, ph)
        )
    if np.any(m := nt & (d_lo < d1 * (1 - 1e-12))):
        o = np.full(int(np.sum(m)), d1)
        res[m] = np.logaddexp(
            res[m], _gl_seg(sp[m], hp[m], d_lo[m], o, _X8, _LOG_W8, lp, ph)
        )
    out[pos] = res
    return out


def marginalize_distance_gl(
    sh, hh, dref=1.0, phase=False, tail_snr_threshold=10.0, **kw
):
    """Zero-setup vectorized 3-region composite Gauss-Legendre distance integral."""
    sp = kw.pop("_resolved_prior", None) or _resolve_distance_spec(**kw)
    is_s = np.ndim(sh) == 0 and np.ndim(hh) == 0
    sb, hb = np.broadcast_arrays(np.asarray(sh), np.asarray(hh, float))
    sr = np.ascontiguousarray(np.abs(sb) if phase else np.real(sb), float).ravel()
    hr = np.ascontiguousarray(hb, float).ravel()
    out = _gl_python(sr, hr, dref, sp[1], sp[2], sp[0], phase, tail_snr_threshold)
    return float(out[0]) if is_s else out.reshape(sb.shape)


def make_distance_marg_quadrature(dref=1.0, phase=False, tail_snr_threshold=10.0, **kw):
    """Create a zero-setup callable ``quad_marg(sh, hh, bounds_check=True)``."""
    r = _resolve_distance_spec(**kw)
    return lambda s, h, bounds_check=True: marginalize_distance_gl(  # noqa: ARG005
        s, h, dref, phase, tail_snr_threshold, _resolved_prior=r
    )


def _q_irfft(q, n):
    m, x = (q.shape[-1] - 1) // 2, np.zeros((*q.shape[:-1], n // 2 + 1), np.complex128)
    x[..., 0] = n * np.real(q[..., m])
    if m > 0:
        x[..., 1 : m + 1] = (0.5 * n) * (q[..., m - 1 :: -1] + np.conj(q[..., m + 1 :]))
    return np.maximum(np.fft.irfft(x, n=n, axis=-1), 0.0)


def _choose_n_phi(c, q, mo, n_phi=None, rho_max=None):
    if n_phi is not None:
        if int(n_phi) < 2 * mo + 2:
            raise ValueError(f"n_phi={n_phi} too small for harmonic order {mo}")
        return int(n_phi)
    if rho_max is None:
        if q is None:
            raise ValueError("Either q_n or rho_max must be provided")
        w = np.maximum(1.0, 0.5 * np.arange(c.shape[-1], dtype=float))
        sb, m = np.sum(np.abs(c) * w, axis=-1), (q.shape[-1] - 1) // 2
        if q.shape[-1] == 1:
            hm, qm = np.real(q[..., 0]), 0.0
        else:
            nc = max(16, 2 ** math.ceil(math.log2(max(2 * m + 2, 16))))
            hm = np.maximum(_q_irfft(q, nc).min(axis=-1), 1e-300)
            qm = np.sum(np.arange(1, m + 1, dtype=float) * np.abs(q[..., m + 1 :]), -1)
        rho_max = float(np.max((sb + qm) / np.sqrt(np.maximum(hm, 1e-300))))
    n_lo = max(64.0, 16.0 * max(float(rho_max), 1.0), 2.0 * mo + 2.0)
    return 1 << math.ceil(math.log2(n_lo))


def phase_grid_from_harmonics(c_n, q_n, n_phi=None, rho_max=None):
    """Evaluate ``S_h(phi_0)`` and ``H_h(phi_0)`` on an equispaced grid."""
    c, q = np.asarray(c_n, np.complex128), np.asarray(q_n, np.complex128)
    if q.shape[-1] % 2 != 1:
        raise ValueError("q_n must have odd length (2*m_c + 1)")
    nc, mc = c.shape[-1] - 1, (q.shape[-1] - 1) // 2
    n = _choose_n_phi(c, q, max(nc, mc), n_phi=n_phi, rho_max=rho_max)
    xc = np.zeros((*c.shape[:-1], n // 2 + 1), np.complex128)
    xc[..., 0] = n * np.real(c[..., 0])
    if nc > 0:
        xc[..., 1 : nc + 1] = (0.5 * n) * np.conj(c[..., 1:])
    return np.fft.irfft(xc, n=n, axis=-1), _q_irfft(q, n), n


def marginalize_phase_fft(c_n, q_n, distance=1.0, dref=1.0, n_phi=None, rho_max=None):
    """Exact spectral marginalization over orbital phase ``phi_0`` at fixed distance."""
    is_s = np.ndim(c_n) == 1 and np.ndim(q_n) == 1
    sg, hg, n = phase_grid_from_harmonics(c_n, q_n, n_phi, rho_max)
    r = float(dref) / np.asarray(distance, float)
    r = r[..., None] if np.ndim(r) > 0 else r
    out = _row_logsumexp((r * sg - 0.5 * r * r * hg).reshape(-1, n)) - math.log(n)
    return float(out[0]) if is_s else out.reshape(sg.shape[:-1])


def marginalize_phase_distance_fft(
    c_n, q_n, dref=1.0, n_phi=None, rho_max=None, prune_delta=25.0, **kw
):
    """Exact spectral ``phi_0`` FFT + bin pruning + composite GL ``d_L`` integral."""
    ts, res = kw.pop("tail_snr_threshold", 10.0), _resolve_distance_spec(**kw)
    lp, d0, d1 = res[:3]
    is_s = np.ndim(c_n) == 1 and np.ndim(q_n) == 1
    sg, hg, n = phase_grid_from_harmonics(c_n, q_n, n_phi, rho_max)
    s2, h2, nb, dr = sg.reshape(-1, n), hg.reshape(-1, n), sg.size // n, float(dref)
    su, hu, u0 = s2 * dr, h2 * (dr * dr), 1.0 / d1
    hs = np.maximum(hu, 1e-300)
    uc = np.clip(su / hs, u0, 1.0 / d0)
    sd = np.minimum(d1 - d0, math.sqrt(2.0 * math.pi) / (np.sqrt(hs) * uc * uc))
    lpk = su * uc - 0.5 * hu * uc * uc + lp(1.0 / uc) + np.log(np.maximum(sd, 1e-300))
    ltl = su * u0 - 0.5 * hu * u0 * u0 + float(lp(d1)) + math.log(d1 - d0)
    le = np.maximum(lpk, ltl)
    keep = le >= (le.max(axis=1, keepdims=True) - float(prune_delta))
    if np.any(emp := ~np.any(keep, axis=1)):
        keep[emp, le[emp].argmax(axis=1)] = True
    ri, ci = np.nonzero(keep)
    ld = marginalize_distance_gl(s2[ri, ci], h2[ri, ci], dr, 0, ts, _resolved_prior=res)
    st = np.zeros(nb, dtype=np.intp)
    if nb > 1:
        st[1:] = np.cumsum(keep.sum(axis=1)[:-1])
    rm = np.maximum.reduceat(ld, st)
    out = rm + np.log(np.add.reduceat(np.exp(ld - rm[ri]), st)) - math.log(n)
    return float(out[0]) if is_s else out.reshape(sg.shape[:-1])
