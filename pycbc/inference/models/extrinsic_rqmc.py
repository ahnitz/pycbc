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
"""Joint 3D coherent RQMC extrinsic marginalizer for CBC waveforms."""

import math
from collections import namedtuple

import numpy as np
from scipy.special import logsumexp, ndtr, ndtri
from scipy.stats import qmc

import pycbc.inference.models.marg_fast as mf
from pycbc.constants import C_SI
from pycbc.detector import Detector
from pycbc.inference.models.relbin_cpu import (
    marg_tc_phi_dist_det_c,
    sample_psi_marg_phi_dist_c,
)
from pycbc.inference.models.tools import _patterns
from pycbc.waveform.waveform_modes import j_to_source_frame

_BR8, _GL_CACHE = np.array([int(f"{i:08b}"[::-1], 2) for i in range(256)], np.uint8), {}
_TH_15 = np.arccos(_CTH_15 := np.linspace(-0.99, 0.99, 15))
_POS_15, _NEG_15 = _CTH_15 >= 0.0, _CTH_15 < 0.0
_F = "intrinsic_state ra dec cos_theta_jn tc_vals psi_j log_pi3 log_q3 log_w5 "
ExtrinsicEvaluationCache = namedtuple(
    "ExtrinsicEvaluationCache", f"{_F}cp cn q0 qpn qnp logl_sky logl_marg vess"
)
_F3 = "intrinsic_state ra dec cos_theta_jn psi_j tc_grid log_w_tc cp cn q0 qpn qnp "
Extrinsic3DCache = namedtuple("Extrinsic3DCache", f"{_F3}logl_tc logl_3d")


def _gl_rule(n):
    if n not in _GL_CACHE:
        x, w = np.polynomial.legendre.leggauss(n)
        _GL_CACHE[n] = (x, np.log(w))
    return _GL_CACHE[n]


def _bitrev32(a):
    b = a.view(np.uint8).reshape(*a.shape, 4)[..., ::-1]
    return np.ascontiguousarray(_BR8[b]).view(np.uint32).reshape(a.shape)


def _tn(val, mu, sig, lo=-1.0, hi=1.0, kind=0):
    if isinstance(mu, (int, float)) and isinstance(sig, (int, float)):
        isq2 = -0.7071067811865475 / sig
        fa, fb = 0.5 * math.erfc((lo - mu) * isq2), 0.5 * math.erfc((hi - mu) * isq2)
        zn = fb - fa if fb - fa > 1e-300 else 1e-300
    else:
        fa, fb = ndtr((lo - mu) / sig), ndtr((hi - mu) / sig)
        zn = np.maximum(fb - fa, 1e-300)
    if kind == 2:
        u = np.clip(fa + np.clip(val, 1e-12, 1.0 - 1e-12) * zn, 1e-15, 1.0 - 1e-15)
        return np.clip(mu + sig * ndtri(u), lo, hi)
    z = (val - mu) / sig
    if kind == 0:
        return np.clip((ndtr(z) - fa) / zn, 0.0, 1.0)
    v = np.exp(-0.5 * z * z) / (math.sqrt(2.0 * math.pi) * sig * zn)
    return np.where((val >= lo) & (val <= hi), v, 0.0)


def _stereo(yn, nr, e1, e2, fwd=True):
    if fwd:
        d = 1.0 + np.clip(nr @ yn, -1.0 + 1e-12, 1.0)
        y = np.column_stack((2.0 * (e1 @ yn) / d, 2.0 * (e2 @ yn) / d))
        return y, 2.0 * np.log(0.25 * (4.0 + y[:, 0] ** 2 + y[:, 1] ** 2))
    inv = 1.0 / (4.0 + (r2 := yn[:, 0] ** 2 + yn[:, 1] ** 2))
    nh = ((4.0 - r2) * inv) * nr[:, None]
    nh += (4.0 * inv * yn[:, 0]) * e1[:, None] + (4.0 * inv * yn[:, 1]) * e2[:, None]
    return nh / np.linalg.norm(nh, axis=0, keepdims=True)


def _iso_nhat(u_lon, u_sd):
    lon, sd = 2.0 * math.pi * np.clip(u_lon, 0.0, 1.0), 2.0 * u_sd - 1.0
    cd = np.sqrt(np.maximum(1.0 - sd * sd, 0.0))
    return np.array([cd * np.cos(lon), cd * np.sin(lon), sd])


def _sample_cdf(cdf, w, u):
    i = np.clip(np.searchsorted(cdf, u), 0, len(w) - 1)
    clo = np.where(i > 0, cdf[np.maximum(i - 1, 0)], 0.0)
    return i, np.clip((u - clo) / w[i], 0.0, 1.0)


def _tangent(nr):
    e1 = np.cross([0, 0, 1] if abs(nr[2]) < 0.9 else [1, 0, 0], nr)
    e1 /= np.linalg.norm(e1)
    return e1, np.cross(nr, e1)


def _norm_choice(lw, n, rng):
    if not np.any(ok := np.isfinite(lw)):
        return int(rng.integers(0, n))
    w = np.exp(np.where(ok, lw - float(np.max(lw[ok])), -np.inf))
    return int(rng.choice(n, p=w / np.sum(w)))


def _mix_sample_logp(u, ws, ms, ss, wu, lo=-1.0, hi=1.0):
    x, sp, c0 = np.empty_like(u, float), hi - lo, np.full_like(u, float(wu))
    if wu > 0.0 and np.any(mu := u < c0):
        x[mu] = lo + (u[mu] / float(wu)) * sp
    left = u >= c0
    for w, m, s in zip(ws, ms, ss, strict=True):
        wv_pos = np.any(w > 0.0) if not isinstance(w, (int, float)) else w > 0.0
        if wv_pos and np.any(mk := left & (u < c0 + w)):
            wv = w if isinstance(w, (int, float)) else w[mk]
            mv = m if isinstance(m, (int, float)) else m[mk]
            sv = s if isinstance(s, (int, float)) else s[mk]
            x[mk] = _tn((u[mk] - c0[mk]) / wv, mv, sv, lo, hi, 2)
            left[mk] = False
        c0 = c0 + w
    if np.any(left):
        x[left] = lo + np.clip(u[left], 0.0, 1.0) * sp
    pdf = np.full_like(x, float(wu) / sp, float)
    for w, m, s in zip(ws, ms, ss, strict=True):
        if np.any(w > 0.0) if not isinstance(w, (int, float)) else w > 0.0:
            pdf = pdf + w * _tn(x, m, s, lo, hi, 1)
    return x, np.log(np.maximum(np.where((x >= lo) & (x <= hi), pdf, 0.0), 1e-300))


def _trigfree_wt(dets, ifos, nh):
    """Trig-free F_+/F_x weights and geocentric delays from Earth-fixed nh (3, M)."""
    x, y, sd = nh[0], nh[1], nh[2]
    cd2 = np.maximum(x * x + y * y, 1e-300)
    c2g, s2g, sd2 = (x * x - y * y) / cd2, -2.0 * x * y / cd2, sd * sd
    wt, dte = np.empty((len(ifos), len(x)), complex), {}
    for di, ifo in enumerate(ifos):
        r = dets[ifo].response
        m, df = 0.5 * (r[0, 0] + r[1, 1]), 0.5 * (r[0, 0] - r[1, 1])
        dc, rs = df * c2g, r[0, 1] * s2g
        fp = (m - dc + rs) - (
            (m + dc - rs) * sd2 + r[2, 2] * cd2 - 2.0 * sd * (r[1, 2] * y + r[0, 2] * x)
        )
        fx = 2.0 * (sd * (df * s2g + r[0, 1] * c2g) - (r[1, 2] * x - r[0, 2] * y))
        wt[di] = 0.5 * (fp + 1j * fx)
        dte[ifo] = -np.asarray(dets[ifo].location, float).dot(nh) / C_SI
    return wt, dte


def _pmf_sample(w, u, lo, h):
    """Sample piecewise-constant density on [lo, lo + h] bins along last axis."""
    uc = np.clip(u, 0.0, 1.0 - 1e-12)
    if w.ndim == 1:
        bi, fr = _sample_cdf(np.cumsum(w), w, uc)
        l0 = lo[bi] if np.ndim(lo) == 1 else lo + bi * h
        return l0 + fr * h, np.log(np.maximum(w[bi] / h, 1e-300))
    cdf, rows = np.cumsum(w, axis=1), np.arange(len(u))
    bi = np.clip(
        [np.searchsorted(cdf[m], uc[m]) for m in range(len(u))], 0, w.shape[1] - 1
    )
    clo = np.where(bi > 0, cdf[rows, np.maximum(bi - 1, 0)], 0.0)
    wi = w[rows, bi]
    l0 = (
        lo[bi]
        if np.ndim(lo) == 1
        else (lo + bi * h if np.ndim(lo) == 0 else lo[rows, bi])
    )
    fr = np.clip((uc - clo) / np.maximum(wi, 1e-300), 0.0, 1.0)
    return l0 + fr * h, np.log(np.maximum(wi / h, 1e-300))


def _b1_geom(loc, order):
    """Precompute 2-IFO cone or 3-IFO analytic delay->sky geometry."""
    d0, d1 = order[0], order[1]
    d12 = loc[d0] - loc[d1]
    t12_m = float(np.linalg.norm(d12) / C_SI)
    if len(order) >= 3:
        d13 = loc[d0] - loc[order[2]]
        e3 = np.cross(d12, d13)
        if (area := float(np.linalg.norm(e3))) > 1e-6:
            p = np.linalg.pinv(np.vstack([d12, d13]))
            s = (C_SI * C_SI) * (p.T @ p)
            cj = area * math.sqrt(float(s[1, 1])) / (C_SI * C_SI)
            return dict(
                n_ifo=3, order=order[:3], P=p, e3=e3 / area, S=s, t12_max=t12_m, c_j=cj
            )
    u12 = d12 / max(t12_m * C_SI, 1e-12)
    return dict(
        n_ifo=2, order=(d0, d1), u12=u12, vg=_tangent(u12), t12_max=t12_m, c_j=t12_m
    )


class JointExtrinsicMarginalizer:
    """3D Coherent Sky-Inclination RQMC + exact (tc, psi_J, phi_0, d_L)."""

    def __init__(self, rel_model, tc_bounds, d_bounds=None, **kw):
        rb = self.rb = rel_model
        self.ifos, self.n_ifo = rb.ifos, len(rb.ifos)
        self.tc_min, self.tc_max = float(tc_bounds[0]), float(tc_bounds[1])
        self.tc_center = 0.5 * (self.tc_min + self.tc_max)
        self.tc_span = self.tc_max - self.tc_min
        prs, sp, pi = (
            getattr(rb, "marginalized_extrinsic_priors", {}),
            getattr(rb, "static_params", {}),
            math.pi,
        )

        def _b(key, k, df):
            if k in kw:
                return tuple(map(float, kw[k]))
            if hasattr(pr := prs.get(key), "bounds"):
                return tuple(map(float, pr.bounds[key]))
            v = sp.get(key)
            if key == "polarization" and v is not None:
                return (float(v) - 1e-6, float(v) + 1e-6)
            return df

        self.ra_min, self.ra_max = _b("ra", "ra_bounds", (0.0, 2 * pi))
        self.dec_min, self.dec_max = _b("dec", "dec_bounds", (-0.5 * pi, 0.5 * pi))
        self.sin_dec_min = math.sin(self.dec_min)
        self.sin_dec_max = math.sin(self.dec_max)
        i0, i1 = _b("inclination", "incl_bounds", (0.0, pi))
        self.cos_incl_min, self.cos_incl_max = math.cos(i1), math.cos(i0)
        p0, p1 = _b("polarization", "pol_bounds", (0.0, pi))
        self.pol_period, self.n_rqmc = p1 - p0, int(kw.get("n_rqmc", 64))
        self.defensive_frac = float(kw.get("defensive_frac", 0.06))
        self.tail_snr_threshold = float(kw.get("tail_snr_threshold", 10.0))
        self.sky_mode = str(kw.get("sky_mode", "hybrid"))
        if self.sky_mode not in ("hybrid", "b0", "b1"):
            raise ValueError(f"Invalid sky_mode: {self.sky_mode!r}")
        self.freeze_sky_cache = bool(kw.get("freeze_sky_cache", False))
        self._rng = np.random.default_rng(kw.get("seed"))
        mp = bool(kw.get("marginalize_phase", False))
        if mp and (not rb.is_aligned_single_stream or rb.n_active_modes > 1):
            raise ValueError("marginalize_phase=True invalid for HM/precessing")
        self.marginalize_phase = mp
        d0a, d1a = (None, None) if d_bounds is None else map(float, d_bounds[:2])
        dp, dl, dd = kw.get("dist_prior"), kw.get("dist_locs"), kw.get("dist_density")
        if dp is None and dl is None:
            if d_bounds is None:
                raise ValueError("Must provide d_bounds or dist_prior")
            ln0 = math.log(3.0 / (d1a**3 - d0a**3))
            spec = (mf._pl_logpdf(ln0, 2.0, d0a, d1a), d0a, d1a, (ln0, 2.0))
        else:
            spec = mf._resolve_distance_spec(dp, dl, dd, d0a, d1a)
        self._dist_logpdf, self.dmin, self.dmax, plm = spec
        is_pl, (ln0, alpha) = plm is not None, plm or (0.0, 0.0)
        lp_tab, ln_d0, inv_dln = np.empty(1, float), 0.0, 0.0
        if not is_pl:
            ln_d0 = math.log(max(self.dmin, 1e-12))
            l1 = math.log(max(self.dmax, self.dmin * 1.01))
            t_d = np.exp(np.linspace(ln_d0, l1, 1024))
            lp_tab = np.ascontiguousarray(self._dist_logpdf(t_d), float)
            inv_dln = 1023.0 / max(l1 - ln_d0, 1e-12)
        if getattr(rb, "dist_locs", None) is None:
            dlg = np.linspace(self.dmin, self.dmax, 512)
            lpg = self._dist_logpdf(dlg)
            ddg = np.exp(np.where(np.isfinite(lpg), lpg - float(np.max(lpg)), -1e9))
            rb.dist_ref, rb.dist_locs = rb.reference_distance, dlg
            rb.dist_density = ddg / max(float(np.sum(ddg)) * (dlg[1] - dlg[0]), 1e-300)
            rb.dist_coarse = np.linspace(self.dmin, self.dmax, 100)
        self._mc0 = (
            rb.reference_distance,
            self.dmin,
            self.dmax,
            self.tail_snr_threshold,
        )
        self._mc1 = (mp and rb.is_aligned_single_stream, is_pl, ln0, alpha, lp_tab)
        self._mc2 = (ln_d0, inv_dln)
        self.dets = getattr(rb, "det", None) or {i: Detector(i) for i in self.ifos}
        self.gmst = float(next(iter(self.dets.values())).gmst_estimate(self.tc_center))
        self.loc = {i: np.asarray(self.dets[i].location, float) for i in self.ifos}
        self._geom_cache, self._max_q_m, self._sobol_cache = {}, rb._max_q_m, {}
        self._cond_active, self._cond_sig_c, self._d1_sky = False, 0.45, {}
        self._cond_mu_int = self._cond_mu_ext = self._cond_b = None
        self._sky_cache = self._cond_tc_peak = None
        self._cond_r2_ref, self._warm_count = 0.0, 0

    def _wt(self, nh):
        fp, fx, dt = _patterns(self.dets, nh)
        return np.array([0.5 * (fp[d] + 1j * fx[d]) for d in self.ifos]), dt

    def _next_sobol(self, n_rqmc=None):
        n = self.n_rqmc if n_rqmc is None else int(n_rqmc)
        if n not in self._sobol_cache:
            me = max(1, math.ceil(math.log2(max(n, 2))))
            ub = qmc.Sobol(d=5, scramble=False).random_base2(me)[:n]
            self._sobol_cache[n] = _bitrev32((ub * 4294967296.0).astype(np.uint32))
        rng, two, one = self._rng, np.uint32(2), np.uint32(1)
        s = rng.integers(0, 2**32, size=(1, 5), dtype=np.uint32)
        m1, m2 = rng.integers(0, 2**31, size=(2, 1, 5), dtype=np.uint32) * two + one
        with np.errstate(over="ignore"):
            x = self._sobol_cache[n] + s
            for sh, m in ((5, m1), (11, m2)):
                x = (x ^ (x << np.uint32(sh))) * m
            x ^= x << np.uint32(7)
        return (_bitrev32(x).astype(float) + 0.5) * (1.0 / 4294967296.0)

    def update_conditional_proposal(self, z_int, z_ext, logw):
        """Update block-Cholesky conditional shift mu_ext(z_int)."""
        zi = zi[:, None] if (zi := np.asarray(z_int, float)).ndim == 1 else zi
        ze = ze[:, None] if (ze := np.asarray(z_ext, float)).ndim == 1 else ze
        lw = np.asarray(logw, float)
        ok = np.isfinite(lw) & np.all(np.isfinite(zi), 1) & np.all(np.isfinite(ze), 1)
        if int(np.sum(ok)) < max(8, zi.shape[1] + 2):
            return
        w = np.exp(lw[ok] - float(np.max(lw[ok])))
        w /= float(np.sum(w))
        if (1.0 / float(np.sum(w * w))) < max(6.0, zi.shape[1] + 1.0):
            return
        di = zi[ok] - (mui := w @ zi[ok])[None]
        de = ze[ok] - (mue := w @ ze[ok])[None]
        cii = (di * w[:, None]).T @ di + 1e-6 * np.eye(di.shape[1])
        cei, cee = (de * w[:, None]).T @ di, (de * w[:, None]).T @ de
        bm = np.linalg.solve(cii, cei.T).T
        sc = math.sqrt(max(float((cee - bm @ cei.T)[0, 0]), 0.0025**2))
        self._cond_mu_int, self._cond_mu_ext, self._cond_b = mui, mue, bm
        self._cond_sig_c, self._cond_active = min(0.75, max(0.007, 1.4 * sc)), True

    def reset_conditional_proposal(self):
        """Revert to default symmetric cos(theta_JN) mixture."""
        self._cond_active = False
        self._cond_mu_int = self._cond_mu_ext = self._cond_b = None
        self._sky_cache = self._cond_tc_peak = None
        self._cond_r2_ref, self._warm_count = 0.0, 0

    def _predict_cos_th(self, z_int=None):
        if not self._cond_active or z_int is None:
            return None, self._cond_sig_c
        zi = np.asarray(z_int, float).ravel()
        if zi.shape[0] != self._cond_mu_int.shape[0]:
            return None, self._cond_sig_c
        mu = self._cond_mu_ext + self._cond_b @ (zi - self._cond_mu_int)
        return float(np.clip(mu[0], -0.995, 0.995)), self._cond_sig_c

    def _marg_c(self, cp, cn, q0, qpn, qnp, u_psi, lw_b, scr=0):
        ca = [np.ascontiguousarray(a, complex) for a in (cp, cn, q0, qpn, qnp)]
        up, lw = np.ascontiguousarray(u_psi, float), np.ascontiguousarray(lw_b, float)
        ag = (*ca, up, lw, *self._mc0, *self._mc1, *self._mc2, int(scr))
        return sample_psi_marg_phi_dist_c(*ag)

    def _screen_marg(self, st, th, wt, z_4d):
        c, cn, q0, qpn, qnp = self.rb.harmonics_from_z(st, th, wt, z_4d, True)
        z0 = np.zeros(len(th))
        return self._marg_c(c[:, 0], cn[:, 0], q0, qpn, qnp, np.empty(1), z0, 1)

    def _refine_sky_nr(self, nr, ev, vec, st, t_pk, sig_t, r2pk, muc):
        ep, mv = self.rb.data_epochs, 0.7 if muc is None else muc
        th5, la = np.full(5, math.acos(float(np.clip(mv, -0.99, 0.99)))), np.linalg
        e1, e2 = _tangent(nr)
        hs, sh = np.clip(1.6 * np.sqrt(ev), 0.001, 0.05), np.zeros(2)
        v0, v1 = hs[0] * vec[:, 0], hs[1] * vec[:, 1]
        dv = ((0, 0), v0, -v0, v1, -v1)
        pts = [(x := nr + d[0] * e1 + d[1] * e2) / la.norm(x) for d in dv]
        wt5, dt5 = self._wt(np.column_stack(pts))
        tc5 = self._tc_center_width(dt5, t_pk, sig_t, r2pk)[0]
        td5 = {i: tc5 + dt5[i] - ep[i] for i in self.ifos}
        z5 = self.rb.eval_z_at_times(st, td5)[:, :, None, :]
        e5 = self._screen_marg(st, th5, wt5, z5)
        for ax, (ip, im) in enumerate(((1, 2), (3, 4))):
            if (d2a := float(e5[ip] - 2 * e5[0] + e5[im])) < -1e-6:
                dl = max(-2.5, min(2.5, -0.5 * float(e5[ip] - e5[im]) / d2a))
                sh += (dl * hs[ax]) * vec[:, ax]
                ev[ax] = np.clip(1.05 * hs[ax] ** 2 / -d2a, 0.0007**2, 0.75**2)
        nr = (x := nr + sh[0] * e1 + sh[1] * e2) / la.norm(x)
        return nr, *_tangent(nr), ev

    def _sky_hit(self, kind, k, dt, r2, tol=0.002):
        sc = self._sky_cache
        if not sc or sc.get("kind") != kind or sc.get("k") != k:
            return None
        ok_r2 = abs(r2 - sc["r2"]) <= 0.3 * max(r2, 1.0)
        return sc if ok_r2 and float(np.max(np.abs(dt - sc["dt"]))) < tol else None

    def _draw_sky_d3(self, u0, u1, order, t_pk, sig_t, r2pk, f_obs, r2_tot, muc, st=0):
        la, ep, m_pts, df = np.linalg, self.rb.data_epochs, len(u0), self.defensive_frac
        wd, fh, k = min(df, 0.04), max(self.rb._f_het, 40.0), tuple(order[:3])
        d0, d1, d2 = k
        dt = np.array([(t_pk[d0] + ep[d0]) - (t_pk[d] + ep[d]) for d in (d1, d2)])
        if k not in self._geom_cache:
            b1, b2 = self.loc[d0] - self.loc[d1], self.loc[d0] - self.loc[d2]
            e3 = np.cross(b1, b2)
            self._geom_cache[k] = (la.pinv(np.vstack((b1, b2))), e3 / la.norm(e3))
        mpinv, e3 = self._geom_cache[k]
        np_v = mpinv @ (-C_SI * dt)
        if float(la.norm(np_v)) > 0.995:
            return (*self._draw_sky_d2(u0, u1, order, t_pk, sig_t, r2pk, st, muc), None)
        if sc := self._sky_hit(3, k, dt, r2_tot):
            regs, wc, nh_pk, mix_cold = (
                sc[x] for x in "regs wc nh_pk mix_cold".split()
            )
        else:
            np_p, eps = math.sqrt(max(1.0 - float(np.dot(np_v, np_v)), 1e-6)), 1e-3
            nrs = [nr / la.norm(nr) for nr in (np_v + np_p * e3, np_v - np_p * e3)]
            tgs = [_tangent(nr) for nr in nrs]
            ne = [nr + eps * v for nr, t in zip(nrs, tgs, strict=True) for v in t]
            wa, da = self._wt(np.column_stack(nrs + [v / la.norm(v) for v in ne]))
            wtr, dtr = wa[:, :2], {d: v[:2] for d, v in da.items()}
            cb = 1.05 / (2.0 * math.pi * fh)
            si = [
                max(1.5e-5, min(sig_t[d], cb / math.sqrt(r2pk[d]))) for d in self.ifos
            ]
            ws, wsum = (1.0 / np.array(si)) ** 2, 0.0
            wsum, loc_m = float(np.sum(ws)), np.array([self.loc[d] for d in self.ifos])
            fo_a = np.maximum([f_obs[d] for d in self.ifos], 0.05)[:, None]
            pwr0 = np.maximum(4.0 * np.real(wtr * np.conj(wtr)), 1e-8)
            pt0 = np.sum(pwr0, axis=0)
            ant = 1.5 * np.log(np.maximum(pt0, 1e-8))
            ant -= 0.15 * r2_tot * np.sum(((pwr0 / pt0[None] - fo_a) ** 2) / fo_a, 0)
            for d in order[3:]:
                dto = (t_pk[d0] + ep[d0]) - (t_pk[d] + ep[d])
                ant -= 0.5 * ((dtr[d0] - dtr[d] - dto) / sig_t[d]) ** 2
            ibest, regs, mix_cold = int(np.argmax(ant)), [], None
            cm0 = bool(st and not st.is_aligned_single_stream and r2_tot > 200)
            if muc is None and cm0:
                mix_cold = self._scan_costh_mix(st, nrs[ibest], t_pk, max(df, 0.08))
            mv_s = mix_cold[1][0] if mix_cold else (0.7 if muc is None else muc)
            ja_c = 0.08 + 0.25 * (mv_s * mv_s)
            for ir, (nr, (e1, e2)) in enumerate(zip(nrs, tgs, strict=True)):
                gs = (np.vstack((e1, e2)) @ loc_m.T) / C_SI
                dg = gs - ((gs @ ws) / wsum)[:, None]
                p = np.real((wt3 := wa[:, (ir, 2 + 2 * ir, 3 + 2 * ir)]) * np.conj(wt3))
                fr = p / np.maximum(p.sum(0, keepdims=True), 1e-12)
                ga = (fr[:, 1:] - fr[:, :1]) / eps
                hm = (dg * ws) @ dg.T + (ja_c * r2_tot) * ga.T @ (ga / fo_a)
                ev, vec = la.eigh(1.05 * la.inv(hm + 1.5 * np.eye(2)))
                ev = np.clip(ev, 0.0007**2, 0.75**2)
                if ir == ibest and cm0:
                    ag = (nr, ev, vec, st, t_pk, sig_t, r2pk, mv_s)
                    nr, e1, e2, ev = self._refine_sky_nr(*ag)
                sr, ld = (vec * ev) @ vec.T, float(np.log(ev).sum())
                regs.append((nr, e1, e2, la.cholesky(sr), la.inv(sr), ld))
            pr = np.clip(np.exp(np.clip(ant - float(np.max(ant)), -12.0, 0.0)), 0, 1)
            pr = np.clip(pr / np.sum(pr), 0.015, 0.985)
            wc = np.array([pr[0] * (1.0 - wd), pr[1] * (1.0 - wd), wd])
            nh_pk = regs[ibest][0]
            if r2_tot >= 16.0 and (self._cond_active or self._warm_count >= 16):
                ks3 = "kind k dt r2 regs wc nh_pk mix_cold".split()
                c3 = (3, k, dt, r2_tot, regs, wc, nh_pk, mix_cold)
                self._sky_cache = dict(zip(ks3, c3, strict=True))
        nh = np.empty((3, m_pts), float)
        m0, m1 = u0 < wc[0], (u0 >= wc[0]) & (u0 < wc[0] + wc[1])
        for mk, ir, uo in ((m0, 0, 0.0), (m1, 1, wc[0])):
            if np.any(mk):
                uu = np.clip((u0[mk] - uo) / wc[ir], 1e-12, 1.0 - 1e-12)
                rad, ang = np.sqrt(8.0 * (uu**-0.25 - 1.0)), (2.0 * math.pi) * u1[mk]
                ca = rad[:, None] * np.column_stack((np.cos(ang), np.sin(ang)))
                nh[:, mk] = _stereo(ca @ regs[ir][3].T, *regs[ir][:3], False)
        if np.any(m2 := ~(m0 | m1)):
            nh[:, m2] = _iso_nhat((u0[m2] - wc[0] - wc[1]) / wc[2], u1[m2])
        lp = np.empty((3, m_pts), float)
        for ir in range(2):
            yr, lj = _stereo(nh, *regs[ir][:3], True)
            qd = np.sum((yr @ regs[ir][4]) * yr, 1)
            c0 = math.log(wc[ir] / (2 * math.pi)) - 0.5 * regs[ir][5]
            lp[ir] = c0 - 5.0 * np.log1p(0.125 * qd) + lj
        lp[2] = math.log(wc[2] / (4.0 * math.pi))
        return nh, logsumexp(lp, axis=0), nh_pk, mix_cold

    def _draw_sky_d2(self, u0, u1, order, t_pk, sig_t, r2pk, st, _muc):
        wd, ep, m_pts = max(self.defensive_frac, 0.06), self.rb.data_epochs, len(u0)
        fh, k = max(self.rb._f_het, 40.0), tuple(sorted(order[:2]))
        if k not in self._geom_cache:
            b01 = self.loc[k[0]] - self.loc[k[1]]
            bl, uv = float(np.linalg.norm(b01)), np.cross(b01, [0.0, 0.0, 1.0])
            dh, uv = b01 / bl, uv / np.linalg.norm(uv)
            self._geom_cache[k] = (dh, uv, np.cross(dh, uv), bl / C_SI)
        dh, uv, vv, tmax = self._geom_cache[k]
        d0, d1 = k
        dt01 = (t_pk[d0] + ep[d0]) - (t_pk[d1] + ep[d1])
        mus, cb = float(np.clip(-dt01 / tmax, -0.998, 0.998)), 1.5 / (2 * math.pi * fh)
        s0, s1 = [max(2e-5, min(sig_t[d], cb / math.sqrt(r2pk[d]))) for d in k]
        sc = min(0.25, max(0.005, 1.35 * math.hypot(s0, s1) / tmax))
        r2_tot = float(sum(r2pk.values()))
        sw_f = 0.14 if r2_tot < 250.0 else 0.06
        sw = min(0.50, max(sw_f, 4.0 * sc))
        naz_c, sub = 64, 8
        naz = naz_c * sub
        daz_c, daz = 2.0 * math.pi / naz_c, 2.0 * math.pi / naz
        if sc_c := self._sky_hit(2, k, dt01, r2_tot):
            waz, caz, sel_nr = sc_c["waz"], sc_c["caz"], sc_c["sel_nr"]
        else:
            sr, th_s = math.sqrt(1.0 - mus * mus), np.arccos([-0.65, 0.65])

            def _score_az(az_arr):
                az_v = np.cos(az_arr) * uv[:, None] + np.sin(az_arr) * vv[:, None]
                nr_a = mus * dh[:, None] + sr * az_v
                wt_r, dte_r = self._wt(nr_a)
                n_a = len(az_arr)
                if self.n_ifo >= 3:
                    ta = t_pk[d0] + ep[d0] - dte_r[d0]
                    t0_r, c1 = (
                        0.5 * (ta + t_pk[d1] + ep[d1] - dte_r[d1]),
                        np.ones((n_a, 1)),
                    )
                    td_r = {
                        d: t_pk[d] * c1
                        if d in k
                        else (t0_r + dte_r[d] - ep[d])[:, None]
                        for d in self.ifos
                    }
                    zr3 = np.tile(self.rb.eval_z_at_times(st, td_r), (1, 2, 1, 1))
                else:
                    zr = self.rb.eval_z_at_times(
                        st, {d: [[t_pk[d]]] for d in self.ifos}
                    )
                    zr3 = np.broadcast_to(
                        zr, (self.n_ifo, 2 * n_a, 1, self.rb.n_streams)
                    )
                ls = self._screen_marg(
                    st, np.repeat(th_s, n_a), np.tile(wt_r, (1, 2)), zr3
                )
                return logsumexp(ls.reshape(2, n_a), 0) - math.log(2.0)

            ant_c = _score_az((np.arange(naz_c) + 0.5) * daz_c)
            top_c = np.argsort(ant_c)[-6:]
            if self.n_ifo >= 3:
                az_512 = (np.arange(naz) + 0.5) * daz
                az_v5 = np.cos(az_512) * uv[:, None] + np.sin(az_512) * vv[:, None]
                _, dte_5 = self._wt(mus * dh[:, None] + sr * az_v5)
                ta_5 = t_pk[d0] + ep[d0] - dte_5[d0]
                t0_5 = 0.5 * (ta_5 + t_pk[d1] + ep[d1] - dte_5[d1])
                d2 = order[2]
                di2, kd, kn = self.ifos.index(d2), self.rb._k_dom, self.rb._k_dom_n
                td2 = {
                    d: (t0_5 + dte_5[d] - ep[d]) if d == d2 else np.full(naz, t_pk[d])
                    for d in self.ifos
                }
                z_d2, ms = self.rb.eval_z_at_times(st, td2), self.rb._ensure_m_stack(st)
                zkd = z_d2[di2, :, kd]
                dn = max(float(ms[di2, kd, kd].real), 1e-30)
                r2_d2 = np.real(zkd * zkd.conj()) / dn
                if kn is not None:
                    zkn = z_d2[di2, :, kn]
                    dk_n = max(float(ms[di2, kn, kn].real), 1e-30)
                    r2_d2 = np.maximum(r2_d2, np.real(zkn * zkn.conj()) / dk_n)
                c_max_d2 = np.max(r2_d2.reshape(naz_c, sub), axis=1)
                top_c = np.unique(np.r_[top_c, np.argsort(c_max_d2)[-6:]])
            ref_bins = np.unique(
                np.concatenate([(top_c - 1) % naz_c, top_c, (top_c + 1) % naz_c])
            )
            fine_idx = (ref_bins[:, None] * sub + np.arange(sub)[None, :]).ravel()
            ant_f = np.repeat(ant_c, sub)
            ant_f[fine_idx] = _score_az((fine_idx + 0.5) * daz)
            beta = 0.75 if r2_tot > 120.0 else 0.65
            ea = np.exp(np.clip(beta * (ant_f - float(np.max(ant_f))), -14.0, 0.0))
            ea = 0.15 * np.roll(ea, -1) + 0.70 * ea + 0.15 * np.roll(ea, 1)
            waz, sel = (1.0 - wd) * (ea / np.sum(ea)) + wd / naz, []
            caz = np.cumsum(waz)
            for idx in np.argsort(ant_f)[::-1]:
                if all(min((idx - j) % naz, (j - idx) % naz) >= 4 * sub for j in sel):
                    sel.append(int(idx))
                    if len(sel) == 4:
                        break
            sel_az = (np.asarray(sel, float) + 0.5) * daz
            az_s = np.cos(sel_az) * uv[:, None] + np.sin(sel_az) * vv[:, None]
            sel_nr = mus * dh[:, None] + sr * az_s
            if r2_tot >= 16.0 and (self._cond_active or self._warm_count >= 16):
                ks2 = "kind k dt r2 waz caz sel_nr mixs".split()
                c2 = (2, k, dt01, r2_tot, waz, caz, sel_nr, None)
                self._sky_cache = dict(zip(ks2, c2, strict=True))
        wc = 0.88 * (1.0 - wd)
        nh, mc = np.empty((3, m_pts), float), u0 < (1.0 - wd)
        if np.any(mc):
            um, swc = u0[mc], 1.0 - wd - wc
            m1 = _tn(um / wc, mus, sc, -1, 1, 2)
            mv = np.where(um < wc, m1, _tn((um - wc) / swc, mus, sw, -1, 1, 2))
            bi, df = _sample_cdf(caz, waz, np.clip(u1[mc], 0.0, 1.0 - 1e-12))
            azv, stv = (bi + df) * daz, np.sqrt(np.maximum(1.0 - mv * mv, 0.0))
            cu, sv = np.cos(azv) * uv[:, None], np.sin(azv) * vv[:, None]
            nh[:, mc] = mv * dh[:, None] + stv * (cu + sv)
        if np.any(~mc):
            nh[:, ~mc] = _iso_nhat((u0[~mc] - (1.0 - wd)) / wd, u1[~mc])
        mua, phi_az = np.clip(dh @ nh, -1.0, 1.0), np.arctan2(vv @ nh, uv @ nh)
        ba = np.clip(np.floor((phi_az % (2.0 * math.pi)) / daz).astype(int), 0, naz - 1)
        qmu = 0.88 * _tn(mua, mus, sc, -1, 1, 1) + 0.12 * _tn(mua, mus, sw, -1, 1, 1)
        qp = (1.0 - wd) * qmu * (waz[ba] / daz) + wd / (4.0 * math.pi)
        return nh, np.log(np.maximum(qp, 1e-300)), sel_nr

    def _scan_costh_mix(self, st, nh_pk, t_pk, wd, r2pk=None):
        np_s, ep = 1 if nh_pk.ndim == 1 else nh_pk.shape[1], self.rb.data_epochs
        nh_a = nh_pk[:, None] if nh_pk.ndim == 1 else nh_pk
        wt_a, dte_a = self._wt(nh_a)
        use_sky_t = r2pk is not None and nh_pk.ndim == 2
        if use_sky_t:
            d0 = max(self.ifos, key=r2pk.__getitem__)
            t0_a = t_pk[d0] + ep[d0] - dte_a[d0]
            td_a = {d: (t0_a + dte_a[d] - ep[d])[:, None] for d in self.ifos}
            z_a = self.rb.eval_z_at_times(st, td_a)
            z15 = np.repeat(z_a, 15, axis=1)
        else:
            z_a = self.rb.eval_z_at_times(
                st, {d: np.array([[t_pk[d]]]) for d in self.ifos}
            )
            z15 = np.broadcast_to(z_a, (self.n_ifo, 15 * np_s, 1, self.rb.n_streams))
        w15_a = np.repeat(wt_a, 15, 1)
        scr = self._screen_marg(st, np.tile(_TH_15, np_s), w15_a, z15).reshape(np_s, 15)
        mixs, dc = [], float(_CTH_15[1] - _CTH_15[0])
        for k, ell in enumerate(scr):
            w15 = np.exp(ell - float(np.max(ell)))
            w15 /= max(float(np.sum(w15)), 1e-300)
            pos = _CTH_15 >= 0.0
            pw, nw = float(np.sum(w15[pos])), float(np.sum(w15[~pos]))
            if pw > 0.12 and nw > 0.12:
                ms, ss = [], []
                for mk, w in ((pos, pw), (~pos, nw)):
                    m = float(np.sum(w15[mk] * _CTH_15[mk]) / w)
                    v = float(np.sum(w15[mk] * (_CTH_15[mk] - m) ** 2) / w)
                    ms.append(m)
                    ss.append(min(0.65, max(0.08, 1.4 * math.sqrt(v))))
                mixs.append((((1 - wd) * pw, (1 - wd) * nw), tuple(ms), tuple(ss), wd))
                continue
            ct_g, el_g, d_g, s_flr = _CTH_15, ell, dc, 0.035
            if float(np.max(ell) - np.partition(ell, -3)[-3]) > 6.0:
                wt_k, s_flr = wt_a[:, k : k + 1], 0.004
                for nz in (9, 5):
                    c0 = float(ct_g[int(np.argmax(el_g))])
                    hw = d_g * (1 if nz == 9 else 2)
                    cz = np.linspace(max(-0.999, c0 - hw), min(0.999, c0 + hw), nz)
                    zk = z_a[:, k : k + 1] if use_sky_t else z_a
                    zz = np.broadcast_to(zk, (self.n_ifo, nz, 1, self.rb.n_streams))
                    w_z = np.repeat(wt_k, nz, 1)
                    el_g = self._screen_marg(st, np.arccos(cz), w_z, zz)
                    ct_g, d_g = cz, float(cz[1] - cz[0])
                    if float(np.max(el_g) - np.partition(el_g, -3)[-3]) <= 5.0:
                        break
            wg = np.exp(el_g - float(np.max(el_g)))
            wg /= max(float(np.sum(wg)), 1e-300)
            ic = min(max(int(np.argmax(el_g)), 1), len(ct_g) - 2)
            d2 = float(el_g[ic - 1] - 2 * el_g[ic] + el_g[ic + 1])
            d1 = float(0.5 * (el_g[ic + 1] - el_g[ic - 1]))
            mu = float(np.sum(wg * ct_g))
            sig = max(s_flr, 1.45 * math.sqrt(float(np.sum(wg * (ct_g - mu) ** 2))))
            if d2 < -1e-6:
                mu = float(np.clip(ct_g[ic] - (d1 / d2) * d_g, -0.998, 0.998))
                sig = min(0.65, max(s_flr, 1.35 / math.sqrt(-d2 / (d_g * d_g))))
            sw = min(0.65, max(0.15 if s_flr < 0.01 else 0.20, 3.5 * sig))
            mixs.append(((1.0 - wd - 0.08, 0.08), (mu, mu), (min(0.65, sig), sw), wd))
        return mixs if nh_pk.ndim == 2 else mixs[0]

    def _draw_3d_extrinsics(
        self, u, tpk, st, r2p, z_int=None, state=None, fixed_cos_theta_jn=None
    ):
        u0, u1, u2 = u[:, 0], u[:, 1], u[:, 2]
        cmin, cmax = self.cos_incl_min, self.cos_incl_max
        fix_c = None if fixed_cos_theta_jn is None else float(fixed_cos_theta_jn)
        vol = (self.ra_max - self.ra_min) * (self.sin_dec_max - self.sin_dec_min)
        if sum(r2p.values()) < 4.0:
            nh = _iso_nhat(u0, u1)
            cv = 1.0 if fix_c is not None else (cmax - cmin)
            cth = cmin + u2 * cv if fix_c is None else np.full(len(u0), fix_c, float)
            lq3 = np.full(len(u0), -math.log(4.0 * math.pi * cv), float)
        else:
            order = sorted(self.ifos, key=lambda d: -r2p[d])
            r2_tot = max(sum(r2p.values()), 1.0)
            f_obs = {d: r2p[d] / r2_tot for d in self.ifos}
            muc, sigc = self._predict_cos_th(z_int)
            if fix_c is not None:
                muc = fix_c
            ag, mix_cold = (u0, u1, order, tpk, st, r2p), None
            if self.n_ifo >= 3 and r2p[order[2]] >= 25.0:
                a4 = (*ag, f_obs, r2_tot, muc, state)
                nh, lq_sky, nh_pk, mix_cold = self._draw_sky_d3(*a4)
            elif self.n_ifo >= 2 and r2p[order[1]] >= 9.0:
                nh, lq_sky, nh_pk = self._draw_sky_d2(*ag, state, muc)
            else:
                if (di0 := self.ifos.index(order[0])) not in self._d1_sky:
                    re = np.linspace(self.ra_min, self.ra_max, 17)
                    se = np.linspace(self.sin_dec_min, self.sin_dec_max, 17)
                    rm, sm = 0.5 * (re[:-1] + re[1:]), 0.5 * (se[:-1] + se[1:])
                    rr, ss = np.meshgrid(rm, sm, indexing="ij")
                    df = np.arcsin(np.clip(ss.ravel(), -1.0, 1.0))
                    ln, cd = rr.ravel() - self.gmst, np.cos(df)
                    nd = np.array([cd * np.cos(ln), cd * np.sin(ln), np.sin(df)])
                    r3 = np.abs(self._wt(nd)[0][di0]) ** 3
                    w = (1.0 - (wd1 := self.defensive_frac)) * (r3 / np.sum(r3))
                    w += wd1 / 256.0
                    ar = (re[1] - re[0]) * (se[1] - se[0])
                    self._d1_sky[di0] = (re, se, w, np.cumsum(w), ar)
                re, se, w1, c1, ar = self._d1_sky[di0]
                pi, fx = _sample_cdf(c1, w1, u0)
                ir, isd = pi // 16, pi % 16
                sds = se[isd] + np.clip(u1, 0.0, 1.0) * (se[isd + 1] - se[isd])
                lons = re[ir] + fx * (re[ir + 1] - re[ir]) - self.gmst
                cds = np.sqrt(np.maximum(1.0 - sds * sds, 0.0))
                nh = np.array([cds * np.cos(lons), cds * np.sin(lons), sds])
                lq_sky, nh_pk = np.log(w1[pi] / ar), nh[:, int(np.argmax(w1[pi]))]
            if fix_c is not None:
                cth, lq3 = np.full(len(u0), fix_c, float), lq_sky
            else:
                wd = self.defensive_frac
                sw_c, sc_c = min(0.55, max(0.10, 4.0 * sigc)), self._sky_cache
                if muc is not None and (nh_pk.ndim == 1 or sigc < 0.35):
                    mx = ((1.0 - wd - 0.05, 0.05), (muc, muc), (sigc, sw_c), wd)
                    cth, lp_c = _mix_sample_logp(u2, *mx, cmin, cmax)
                elif nh_pk.ndim == 2:
                    if not (sc_c and sc_c.get("kind") == 2 and sc_c.get("mixs")):
                        mxs = self._scan_costh_mix(
                            state, nh_pk, tpk, max(wd, 0.12), r2pk=r2p
                        )
                        pk = [np.array([m[i] for m in mxs], float) for i in range(3)]
                        v_m = (*pk, float(mxs[0][3]))
                        if sc_c and sc_c.get("kind") == 2:
                            sc_c["mixs"] = v_m
                    else:
                        v_m = sc_c["mixs"]
                    wa_m, ma_m, sa_m, wd_m = v_m
                    sec = np.argmax(nh_pk.T @ nh, axis=0)
                    wv = (wa_m[sec, 0], wa_m[sec, 1])
                    mv, sv = (ma_m[sec, 0], ma_m[sec, 1]), (sa_m[sec, 0], sa_m[sec, 1])
                    cth, lp_c = _mix_sample_logp(u2, wv, mv, sv, wd_m, cmin, cmax)
                else:
                    mix = mix_cold or (sc_c and sc_c.get("mix1"))
                    if mix is None:
                        mix = self._scan_costh_mix(state, nh_pk, tpk, max(wd, 0.08))
                        if sc_c is not None:
                            sc_c["mix1"] = mix
                    cth, lp_c = _mix_sample_logp(u2, *mix, cmin, cmax)
                lq3 = lq_sky + lp_c
        dec = np.arcsin(np.clip(nh[2], -1.0, 1.0))
        ra = (np.arctan2(nh[1], nh[0]) + self.gmst) % (2.0 * math.pi)
        ok_b = (
            (ra >= self.ra_min)
            & (ra <= self.ra_max)
            & (dec >= self.dec_min)
            & (dec <= self.dec_max)
        )
        c_vol = 1.0 if fix_c is not None else (cmax - cmin)
        lpi3 = np.where(ok_b, -math.log(vol * c_vol), -np.inf)
        return ra, dec, nh, cth, lpi3, lq3

    def _tc_center_width(self, dte, t_pk, sig_t, r2pk):
        ep, d0 = self.rb.data_epochs, max(self.ifos, key=r2pk.__getitem__)
        tc0 = t_pk[d0] + ep[d0] - dte[d0]
        num, den, si = np.zeros_like(tc0), np.zeros_like(tc0), np.zeros_like(tc0)
        for d in self.ifos:
            tcd = t_pk[d] + ep[d] - dte[d]
            tl = max(0.0008, 4.0 * math.hypot(sig_t[d0], sig_t[d]))
            g = 1.0 if d == d0 else np.exp(-0.5 * ((tcd - tc0) / tl) ** 2)
            s2 = max(sig_t[d] ** 2, 1e-12)
            wd = (r2pk[d] / s2) * g
            num, den, si = num + wd * tcd, den + wd, si + g / s2
        tc_s = np.clip(num / np.maximum(den, 1e-30), self.tc_min, self.tc_max)
        return tc_s, 1.0 / np.sqrt(np.maximum(si, 1.0))

    def _use_b1_sky(self, r2pk, tpk):
        if self.sky_mode == "b0" or self.n_ifo < 2 or sum(r2pk.values()) < 4.0:
            return False
        if self.sky_mode == "b1":
            return True
        if self.sky_mode == "hybrid" and self.rb.n_streams > 10:
            return False
        if self.n_ifo < 3:
            return False
        order = sorted(self.ifos, key=lambda d: -r2pk[d])
        d0, d1, d2 = k = tuple(order[:3])
        if k not in self._geom_cache:
            b1, b2 = self.loc[d0] - self.loc[d1], self.loc[d0] - self.loc[d2]
            e3 = np.cross(b1, b2)
            en = float(np.linalg.norm(e3))
            if en <= 1e-6:
                return False
            self._geom_cache[k] = (np.linalg.pinv(np.vstack((b1, b2))), e3 / en)
        mpinv, _ = self._geom_cache[k]
        ep = self.rb.data_epochs
        dt = np.array([(tpk[d0] + ep[d0]) - (tpk[d] + ep[d]) for d in (d1, d2)])
        if float(np.linalg.norm(mpinv @ (-C_SI * dt))) > 0.99:
            return True
        return 16.0 <= r2pk[d2] < 35.0

    def _fast_coh_score(self, st, th, wt, zb):
        cp, cn, q0, _, _ = self.rb.harmonics_from_z(st, th, wt, zb, True)
        z2 = np.sum(np.abs(cp[:, 0]) ** 2 + np.abs(cn[:, 0]) ** 2, axis=1)
        return 0.5 * (z2 / np.maximum(np.real(q0[:, q0.shape[1] // 2]), 1e-30))

    def _marginalize_b1_sky(self, st, tpk, r2pk, u, fixed_cjn=None, return_cache=False):
        ep, dt_g, m_pts = self.rb.data_epochs, self.rb.dt_g, len(u)
        order = tuple(sorted(self.ifos, key=lambda d: -r2pk[d]))
        gk = ("b1", *order[: min(3, len(order))])
        gm = self._geom_cache.setdefault(gk, _b1_geom(self.loc, order))
        d0, i0 = gm["order"][0], self.ifos.index(gm["order"][0])
        i1 = self.ifos.index(gm["order"][1])
        tp0_i = tpk[d0] + ep[d0]
        t_grid = np.arange(
            max(self.tc_min - 0.030, tp0_i - 0.036),
            min(self.tc_max + 0.030, tp0_i + 0.036) + 0.5 * dt_g,
            dt_g,
        )
        z_win = self.rb.eval_z_at_times(st, {d: t_grid - ep[d] for d in self.ifos})
        kd, kn = self.rb._k_dom, self.rb._k_dom_n
        ms, pk = self.rb._ensure_m_stack(st), self.rb._pk_idx
        r2, eye_pk, npk = np.empty((self.n_ifo, len(t_grid))), np.eye(len(pk)), len(pk)
        for di in range(self.n_ifo):
            zkd = z_win[di, :, kd]
            s22 = np.real(zkd * zkd.conj()) / max(float(ms[di, kd, kd].real), 1e-30)
            if kn is not None:
                zkn = z_win[di, :, kn]
                s2n = np.real(zkn * zkn.conj()) / max(float(ms[di, kn, kn].real), 1e-30)
                s22 = np.maximum(s22, s2n)
            zm, mp = z_win[di][:, pk], ms[di][np.ix_(pk, pk)]
            reg = max(1e-4 * float(np.max(np.real(np.diag(mp)))), 1e-30) * eye_pk
            sol = np.linalg.solve(mp + reg, zm.T).T
            s_hm = np.real(np.sum(zm.conj() * sol, axis=1)) - 2.0 * max(0, npk - 1)
            r2[di] = np.maximum(np.where(s_hm > s22 + 6.0, s_hm, s22), 0.0)
        wd, wd_t = max(self.defensive_frac, 0.06), 0.04
        tau_flo, tau_fhi = self.tc_min - 0.026, self.tc_max + 0.026
        sl0 = (t_grid >= max(tau_flo + dt_g, tp0_i - 0.014)) & (
            t_grid <= min(tau_fhi - dt_g, tp0_i + 0.014)
        )
        if int(np.sum(sl0)) >= 2:
            tg0, r2_0 = t_grid[sl0], r2[i0, sl0]
            tg0_f = np.linspace(tg0[0], tg0[-1], 2 * len(tg0) - 1)
            h0 = float(tg0_f[1] - tg0_f[0])
            d0p = np.clip(np.interp(tg0_f, tg0, r2_0) - float(np.max(r2_0)), -25.0, 0.0)
            p0 = np.exp(0.45 * d0p)
            w0 = p0 / np.sum(p0)
            u0s = np.clip((u[:, 3] - wd_t) / (1.0 - wd_t), 0.0, 1.0 - 1e-12)
            tau_l, _ = _pmf_sample(w0, u0s, tg0_f[0] - 0.5 * h0, h0)
            u0b = np.clip(u[:, 3] / wd_t, 0.0, 1.0 - 1e-12)
            tau_b = tau_flo + u0b * (tau_fhi - tau_flo)
            tau0 = np.where(u[:, 3] >= wd_t, tau_l, tau_b)
            idx0 = np.clip(
                np.floor((tau0 - (tg0_f[0] - 0.5 * h0)) / h0).astype(int),
                0,
                len(tg0_f) - 1,
            )
            in0 = (tau0 >= tg0_f[0] - 0.5 * h0) & (tau0 <= tg0_f[-1] + 0.5 * h0)
            q0v = np.where(in0, (1.0 - wd_t) * w0[idx0] / h0, 0.0)
            lq0 = np.log(np.maximum(q0v + wd_t / (tau_fhi - tau_flo), 1e-300))
        else:
            tau0 = tau_flo + np.clip(u[:, 3], 0.0, 1.0 - 1e-12) * (tau_fhi - tau_flo)
            lq0 = np.full(m_pts, -math.log(tau_fhi - tau_flo))
        n12, nth, t12m = 320, 128, gm["t12_max"]
        h12 = 2.0 * t12m / n12
        hth = (2.0 * math.pi if gm["n_ifo"] == 2 else math.pi) / nth
        g12 = np.linspace(-t12m + 0.5 * h12, t12m - 0.5 * h12, n12)
        r2_1m = np.interp(
            tau0[:, None] - g12[None, :], t_grid, r2[i1], left=0.0, right=0.0
        )
        p12 = np.exp(
            0.45 * np.clip(r2_1m - np.max(r2_1m, axis=1, keepdims=True), -25.0, 0.0)
        )
        w12 = (1.0 - wd) * (p12 / np.sum(p12, axis=1, keepdims=True)) + wd / n12
        dt12, lq12 = _pmf_sample(w12, u[:, 0], g12 - 0.5 * h12, h12)
        if gm["n_ifo"] == 2:
            ct_c = np.clip(-dt12 / t12m, -1.0, 1.0)
            st_c = np.sqrt(np.maximum(1.0 - ct_c * ct_c, 0.0))
            phi = 2.0 * math.pi * u[:, 1]
            t_vec = (
                np.cos(phi) * gm["vg"][0][:, None] + np.sin(phi) * gm["vg"][1][:, None]
            )
            nh = ct_c * gm["u12"][:, None] + st_c * t_vec
            lq_tb, u2c = np.full(m_pts, -math.log(2.0 * math.pi)), u[:, 2]
        else:
            sm, k_top = gm["S"], min(32, nth)
            gth = np.linspace(
                -0.5 * math.pi + 0.5 * hth, 0.5 * math.pi - 0.5 * hth, nth
            )
            disc = np.maximum(
                4.0 * (sm[0, 1] * dt12) ** 2
                - 4.0 * sm[1, 1] * (sm[0, 0] * dt12 * dt12 - 1.0),
                0.0,
            )
            mid13 = -(sm[0, 1] * dt12) / sm[1, 1]
            half13 = 0.5 * np.sqrt(disc) / sm[1, 1]
            dt13_g = mid13[:, None] + half13[:, None] * np.sin(gth)[None, :]
            i2 = self.ifos.index(gm["order"][2])
            r2_2 = np.interp(
                tau0[:, None] - dt13_g, t_grid, r2[i2], left=0.0, right=0.0
            )
            top_k = np.argpartition(r2_2, -k_top, axis=1)[:, -k_top:]
            rows_k = np.arange(m_pts)[:, None]
            n_pg = (
                -(
                    C_SI
                    * np.column_stack(
                        [np.repeat(dt12, k_top), dt13_g[rows_k, top_k].ravel()]
                    )
                )
                @ gm["P"].T
            )
            s_mg = np.sqrt(np.maximum(1.0 - np.sum(n_pg * n_pg, axis=1), 0.0))
            e3 = gm["e3"][:, None]
            nh_2 = np.hstack([n_pg.T + s_mg[None, :] * e3, n_pg.T - s_mg[None, :] * e3])
            wt_2, dte_2 = _trigfree_wt(self.dets, self.ifos, nh_2)
            tau_all, dte0_2 = np.tile(np.repeat(tau0, k_top), 2), dte_2[d0]
            zb_2 = np.empty(
                (self.n_ifo, 2 * m_pts * k_top, 1, self.rb.n_streams), complex
            )
            for di, ifo in enumerate(self.ifos):
                tq = np.clip(
                    (tau_all + (dte_2[ifo] - dte0_2) - t_grid[0]) / dt_g,
                    0.0,
                    len(t_grid) - 1.0001,
                )
                kf = np.floor(tq).astype(int)
                fr = (tq - kf)[:, None]
                zb_2[di, :, 0, :] = (1.0 - fr) * z_win[di, kf] + fr * z_win[di, kf + 1]
            n2c = 2 * m_pts * k_top
            th_s = np.repeat(np.arccos([0.65, -0.65]), n2c)
            wt_c, zb_c = np.tile(wt_2, (1, 2)), np.tile(zb_2, (1, 2, 1, 1))
            ls_c = self._fast_coh_score(st, th_s, wt_c, zb_c).reshape(
                2, 2, m_pts, k_top
            )
            ls_top = np.transpose(np.maximum(ls_c[0], ls_c[1]), (1, 0, 2))
            r2_top = r2_2[rows_k, top_k][:, None, :]
            c_off = np.max(ls_top - 0.5 * r2_top, axis=2, keepdims=True)
            ls_full = c_off + 0.5 * r2_2[:, None, :]
            ls_full[rows_k[:, None], np.arange(2)[None, :, None], top_k[:, None, :]] = (
                ls_top
            )
            ls = ls_full.reshape(m_pts, 2 * nth)
            p_jb = np.exp(
                0.85 * np.clip(ls - np.max(ls, axis=1, keepdims=True), -30.0, 0.0)
            )
            w_jb = (1.0 - wd) * (p_jb / np.sum(p_jb, axis=1, keepdims=True)) + wd / (
                2 * nth
            )
            cdf, uc1 = np.cumsum(w_jb, axis=1), np.clip(u[:, 1], 0.0, 1.0 - 1e-12)
            jb = np.clip(
                [np.searchsorted(cdf[mi], uc1[mi]) for mi in range(m_pts)],
                0,
                2 * nth - 1,
            )
            clo = np.where(jb > 0, cdf[np.arange(m_pts), np.maximum(jb - 1, 0)], 0.0)
            wi = w_jb[np.arange(m_pts), jb]
            fr_th = np.clip((uc1 - clo) / np.maximum(wi, 1e-300), 0.0, 1.0)
            br, kth = jb // nth, jb % nth
            th_v = gth[kth] + (fr_th - 0.5) * hth
            lq_tb, u2c = np.log(np.maximum(wi / hth, 1e-300)), u[:, 2]
            n_p = (
                -(C_SI * np.column_stack([dt12, mid13 + half13 * np.sin(th_v)]))
                @ gm["P"].T
            )
            s_mag = np.sqrt(np.maximum(1.0 - np.sum(n_p * n_p, axis=1), 0.0))
            nh = np.where(
                (br == 0)[None, :],
                n_p.T + s_mag[None, :] * e3,
                n_p.T - s_mag[None, :] * e3,
            )
        wt, dte = _trigfree_wt(self.dets, self.ifos, nh)
        dte0, cmin, cmax = dte[d0], self.cos_incl_min, self.cos_incl_max
        if fixed_cjn is not None:
            cth, lqc = np.full(m_pts, float(fixed_cjn)), np.zeros(m_pts)
        else:
            zb_s = np.empty((self.n_ifo, m_pts, 1, self.rb.n_streams), complex)
            for di, ifo in enumerate(self.ifos):
                tq = np.clip(
                    (tau0 + (dte[ifo] - dte0) - t_grid[0]) / dt_g,
                    0.0,
                    len(t_grid) - 1.0001,
                )
                kf = np.floor(tq).astype(int)
                fr = (tq - kf)[:, None]
                zb_s[di, :, 0, :] = (1.0 - fr) * z_win[di, kf] + fr * z_win[di, kf + 1]
            scr = self._fast_coh_score(
                st,
                np.tile(_TH_15, m_pts),
                np.repeat(wt, 15, axis=1),
                np.repeat(zb_s, 15, axis=1),
            ).reshape(m_pts, 15)
            w15 = np.exp(scr - np.max(scr, axis=1, keepdims=True))
            w15 /= np.maximum(np.sum(w15, axis=1, keepdims=True), 1e-300)
            wp = np.maximum(np.sum(w15[:, _POS_15], axis=1), 1e-6)
            wn = np.maximum(np.sum(w15[:, _NEG_15], axis=1), 1e-6)
            mpc = (w15[:, _POS_15] @ _CTH_15[_POS_15]) / wp
            mnc = (w15[:, _NEG_15] @ _CTH_15[_NEG_15]) / wn
            vp = (
                np.sum(
                    w15[:, _POS_15] * (_CTH_15[_POS_15][None, :] - mpc[:, None]) ** 2,
                    axis=1,
                )
                / wp
            )
            vn = (
                np.sum(
                    w15[:, _NEG_15] * (_CTH_15[_NEG_15][None, :] - mnc[:, None]) ** 2,
                    axis=1,
                )
                / wn
            )
            spc, snc = (
                np.clip(1.4 * np.sqrt(np.maximum(vp, 0.0)), 0.08, 0.55),
                np.clip(1.4 * np.sqrt(np.maximum(vn, 0.0)), 0.08, 0.55),
            )
            ws = wp + wn
            cth, lqc = _mix_sample_logp(
                u2c,
                ((1.0 - wd) * wp / ws, (1.0 - wd) * wn / ws),
                (mpc, mnc),
                (spc, snc),
                wd,
                cmin,
                cmax,
            )
        tc_j, dec = tau0 - dte0, np.arcsin(np.clip(nh[2], -1.0, 1.0))
        ra = (np.arctan2(nh[1], nh[0]) + self.gmst) % (2.0 * math.pi)
        ok_b = (
            (tc_j >= self.tc_min)
            & (tc_j <= self.tc_max)
            & (ra >= self.ra_min)
            & (ra <= self.ra_max)
            & (dec >= self.dec_min)
            & (dec <= self.dec_max)
        )
        cvol = 1.0 if fixed_cjn is not None else (cmax - cmin)
        vol3 = (
            (self.ra_max - self.ra_min) * (self.sin_dec_max - self.sin_dec_min) * cvol
        )
        lq3 = lq12 + lq_tb + math.log(gm["c_j"]) + lqc
        lpi3 = np.where(ok_b, -math.log(vol3), -np.inf)
        lw_b = np.where(
            ok_b, lpi3 - math.log(self.tc_span * math.pi) - (lq0 + lq3), -np.inf
        )
        td_j = {ifo: tc_j + dte[ifo] - ep[ifo] for ifo in self.ifos}
        z_all = self.rb.eval_z_at_times(st, td_j)[:, :, None, :]
        cp_p, cn_p, q0m, qpnm, qnpm = self.rb.harmonics_from_z(
            st, np.arccos(np.clip(cth, -1.0, 1.0)), wt, z_all, True
        )
        lsky, psi_j, lq_psi = self._marg_c(
            cp_p[:, 0], cn_p[:, 0], q0m, qpnm, qnpm, u[:, 4], lw_b
        )
        lw5 = np.where(np.isfinite(lw_b), lw_b - lq_psi, -np.inf)
        lt = lsky + lw5
        if not np.any(ok := np.isfinite(lt)):
            lmarg, vess = -np.inf, 0.0
        else:
            lmarg = float(logsumexp(lt[ok]) - math.log(m_pts))
            ww = np.exp(lt[ok] - float(np.max(lt[ok])))
            vess = (float(np.sum(ww)) ** 2) / max(float(np.sum(ww * ww)), 1e-300)
        if not return_cache:
            return lmarg, {"vess": vess, "ess_frac": vess / m_pts}
        vs = (st, ra, dec, cth, tc_j, psi_j, lpi3, lq3, lw5)
        vs += (cp_p[:, 0], cn_p[:, 0], q0m, qpnm, qnpm, lsky, lmarg, vess)
        return lmarg, ExtrinsicEvaluationCache(*vs)

    def marginalize(
        self,
        params,
        z_int=None,
        return_cache=False,
        fixed_u=None,
        fixed_cos_theta_jn=None,
        state=None,
        n_rqmc=None,
    ):
        """Evaluate joint 7D (or 6D at fixed cos_theta_jn) marginalized logL."""
        st = self.rb.prepare_intrinsic(params) if state is None else state
        ep = self.rb.data_epochs
        u = (
            self._next_sobol(n_rqmc)
            if fixed_u is None
            else np.ascontiguousarray(fixed_u, float)
        )
        t0, tp_e = (
            self.tc_min - 0.045 - max(ep.values()),
            self.tc_max + 0.045 - min(ep.values()),
        )
        if self._cond_tc_peak is not None:
            tl = max(self.tc_min - 0.045, self._cond_tc_peak - 0.025) - max(ep.values())
            tw = min(self.tc_max + 0.045, self._cond_tc_peak + 0.025) - min(ep.values())
            tpk, sigt, r2pk = self.rb.dominant_snr_peaks(st, tl, tw)
            if sum(r2pk.values()) < 0.35 * self._cond_r2_ref:
                tpk, sigt, r2pk = self.rb.dominant_snr_peaks(st, t0, tp_e)
        else:
            tpk, sigt, r2pk = self.rb.dominant_snr_peaks(st, t0, tp_e)
        if self._use_b1_sky(r2pk, tpk):
            return self._marginalize_b1_sky(
                st, tpk, r2pk, u, fixed_cos_theta_jn, return_cache
            )
        ra, dec, nh, cth, lpi3, lq3 = self._draw_3d_extrinsics(
            u, tpk, sigt, r2pk, z_int, st, fixed_cos_theta_jn
        )
        m_pts, (wt, dte) = len(ra), self._wt(nh)
        tc_s, sn = self._tc_center_width(dte, tpk, sigt, r2pk)
        if (rho_net := math.sqrt(sum(r2pk.values()))) < 2.0:
            tc_j, lq_tc = (
                self.tc_min + u[:, 3] * self.tc_span,
                np.full(m_pts, -math.log(self.tc_span)),
            )
        else:
            wt_d = 0.05 if rho_net < 14.0 else 0.015
            st_d = np.maximum(1.25 * sn, 3e-5)
            if rho_net < 16.0:
                w0, sw = 0.72 * (1.0 - wt_d), np.clip(4.5 * sn, 0.0012, 0.015)
                ka = (u[:, 3], (w0, 1.0 - wt_d - w0), (tc_s, tc_s), (st_d, sw), wt_d)
            else:
                ka = (u[:, 3], (1.0 - wt_d,), (tc_s,), (st_d,), wt_d)
            tc_j, lq_tc = _mix_sample_logp(*ka, self.tc_min, self.tc_max)
        th, td = (
            np.arccos(np.clip(cth, -1.0, 1.0)),
            {i: tc_j + dte[i] - ep[i] for i in self.ifos},
        )
        z_all = self.rb.eval_z_at_times(st, td)[:, :, None, :]
        cp_p, cn_p, q0m, qpnm, qnpm = self.rb.harmonics_from_z(st, th, wt, z_all, True)
        lpi5 = np.where(
            np.isfinite(lpi3), lpi3 - math.log(self.tc_span * math.pi), -np.inf
        )
        lw_b = np.where(np.isfinite(lpi5), lpi5 - lq3 - lq_tc, -np.inf)
        lsky, psi_j, lq_psi = self._marg_c(
            cp_p[:, 0], cn_p[:, 0], q0m, qpnm, qnpm, u[:, 4], lw_b
        )
        lw5 = np.where(np.isfinite(lw_b), lw_b - lq_psi, -np.inf)
        lt = lsky + lw5
        if not np.any(ok := np.isfinite(lt)):
            lmarg, vess = -np.inf, 0.0
        else:
            lmarg = float(logsumexp(lt[ok]) - math.log(m_pts))
            wn = np.exp(lt[ok] - float(np.max(lt[ok])))
            vess = (float(np.sum(wn)) ** 2) / max(float(np.sum(wn * wn)), 1e-300)
            self._warm_count += 1
            warm = (self._cond_active or self._warm_count >= 16) and vess >= 1.5
            if not self.freeze_sky_cache:
                if vess < 1.01 or (
                    not self._cond_active and self._warm_count % 128 == 0
                ):
                    self._sky_cache = None
                elif warm and (r2_s := float(sum(r2pk.values()))) >= 16.0:
                    t_e, cp = float(np.mean(tc_s)), self._cond_tc_peak
                    self._cond_tc_peak = t_e if cp is None else 0.7 * cp + 0.3 * t_e
                    self._cond_r2_ref = max(0.8 * self._cond_r2_ref, r2_s)
        if not return_cache:
            return lmarg, {"vess": vess, "ess_frac": vess / m_pts}
        vs = (st, ra, dec, cth, tc_j, psi_j, lpi3, lq3, lw5)
        vs += (cp_p[:, 0], cn_p[:, 0], q0m, qpnm, qnpm, lsky, lmarg, vess)
        return lmarg, ExtrinsicEvaluationCache(*vs)

    def _reconstruct_at_psi(
        self,
        params,
        cp1,
        cn1,
        q01,
        qpn1,
        qnp1,
        psi_j,
        tc_v,
        ra_v,
        dec_v,
        cth_v,
        a0,
        rng,
    ):
        rb, sv = self.rb, np.exp(-2j * psi_j)
        s2, cp_s = sv * sv, sv * cp1 + np.conj(sv) * cn1
        cp_s[:, 0] = np.real(cp_s[:, 0])
        qp_s = q01 + s2 * qpn1 + np.conj(s2) * qnp1
        dref, sc = rb.reference_distance, rb.reference_distance / rb.dist_ref
        if mp_al := self.marginalize_phase and rb.is_aligned_single_stream:
            sh_draw, hh_sel = cp_s[0, 2], float(max(np.real(qp_s[0, self._max_q_m]), 0))
        else:
            shg, hhg, n_phi = mf.phase_grid_from_harmonics(cp_s, qp_s, rho_max=80.0)
            est = np.where(shg > 0, 0.5 * shg * shg / np.maximum(hhg, 1e-300), 0.0)
            si, pi = np.nonzero(est >= (float(np.max(est)) - 28.0))
            sp, hp = np.maximum(shg[si, pi], 0.0), np.maximum(hhg[si, pi], 1e-300)
            ud = np.clip(sp / hp, dref / self.dmax, dref / self.dmin)
            psel = int(pi[_norm_choice(sp * ud - 0.5 * hp * ud * ud, len(si), rng)])
            phi0_d = float(psel) * (2.0 * math.pi / n_phi)
            sh_draw, sh_sel = float(shg[0, psel]), float(shg[0, psel])
            hh_sel = float(max(hhg[0, psel], 0.0))
        dd = rb.draw_distance(sh_draw * sc, -0.5 * hh_sel * sc * sc, rng=rng)
        dist_d = float(dd[0]["distance"])
        if mp_al:
            phis = np.linspace(0.0, 2.0 * math.pi, 128, endpoint=False)
            lph = (dref / dist_d) * np.real(sh_draw * np.exp(-2j * phis))
            phi0_d = float(phis[_norm_choice(lph, 128, rng)])
            sh_sel = float(np.real(sh_draw * np.exp(-2j * phi0_d)))
        th_jn = math.acos(min(1.0, max(-1.0, float(cth_v))))
        inc_d, coa_d, pol_d = j_to_source_frame(
            params, th_jn, phi0_d, psi_j, a0, rb.approximant, pol_period=self.pol_period
        )
        ud = dref / dist_d
        r = float(ud * sh_sel - 0.5 * ud * ud * hh_sel)
        ks = "tc ra dec polarization inclination coa_phase distance".split()
        ks += "theta_jn psi_j phi0_j loglr".split()
        vs = (float(tc_v), float(ra_v), float(dec_v), pol_d, inc_d)
        return dict(zip(ks, (*vs, coa_d, dist_d, th_jn, psi_j, phi0_d, r), strict=True))

    def reconstruct_extrinsic(self, params, cache, rng=None):
        """Draw exact conditional 7D sample (tc, ra, dec, pol, incl, phi0, dL)."""
        rng, c = np.random.default_rng() if rng is None else rng, cache
        js = _norm_choice(c.logl_sky + c.log_w5, len(c.ra), rng)
        s = slice(js, js + 1)
        ag = (c.cp[s], c.cn[s], c.q0[s], c.qpn[s], c.qnp[s], float(c.psi_j[js]))
        v = (c.tc_vals[js], c.ra[js], c.dec[js], c.cos_theta_jn[js])
        return self._reconstruct_at_psi(
            params, *ag, *v, c.intrinsic_state.jmodes.alpha0, rng
        )

    def eval_3d_marg(
        self,
        state,
        ra,
        dec,
        cos_theta_jn,
        psi_j,
        tc_bounds=None,
        n_tc=7,
        tpk=None,
        sigt=None,
        r2pk=None,
        return_cache=False,
    ):
        """Deterministic 3D quadrature over (tc, phi_0, d_L) at given psi_J."""
        if isinstance(state, dict):
            state = self.rb.prepare_intrinsic(state)
        ra_a, dec_a, cth_a, psi_a = np.broadcast_arrays(
            *(
                np.atleast_1d(np.asarray(x, float)).ravel()
                for x in (ra, dec, cos_theta_jn, psi_j)
            )
        )
        k_ext, ep = len(ra_a), self.rb.data_epochs
        tc_lo, tc_hi = (
            (self.tc_min, self.tc_max)
            if tc_bounds is None
            else map(float, tc_bounds[:2])
        )
        tc_span = tc_hi - tc_lo
        if tpk is None or sigt is None or r2pk is None:
            t0 = tc_lo - 0.045 - max(ep.values())
            t1 = tc_hi + 0.045 - min(ep.values())
            tpk, sigt, r2pk = self.rb.dominant_snr_peaks(state, t0, t1)
        cd, lon = np.cos(dec_a), ra_a - self.gmst
        nh = np.array([cd * np.cos(lon), cd * np.sin(lon), np.sin(dec_a)])
        wt, dte = self._wt(nh)
        tc_s, sn = self._tc_center_width(dte, tpk, sigt, r2pk)
        tc_s = np.clip(tc_s, tc_lo, tc_hi)
        rho_net = math.sqrt(sum(r2pk.values()))
        if rho_net < 4.0:
            segs = [(np.full(k_ext, tc_lo), np.full(k_ext, tc_hi), max(n_tc, 12))]
        else:
            hw = (
                np.maximum(6.5 * sn, 1e-4)
                if rho_net >= 8.0
                else np.maximum(7.5 * sn, 0.005)
            )
            a, b = np.maximum(tc_lo, tc_s - hw), np.minimum(tc_hi, tc_s + hw)
            segs = [(a, tc_s, n_tc), (tc_s, b, n_tc)]
            if rho_net < 8.0 and np.any(a > tc_lo + 1e-12):
                segs.insert(0, (np.full(k_ext, tc_lo), a, 2))
            if rho_net < 8.0 and np.any(b < tc_hi - 1e-12):
                segs.append((b, np.full(k_ext, tc_hi), 2))
        xs_l, ws_l = [], []
        for s0, s1, ng in segs:
            gx, glw = _gl_rule(ng)
            mid, half = 0.5 * (s0 + s1)[:, None], 0.5 * (s1 - s0)[:, None]
            xs_l.append(mid + half * gx[None])
            ok_h = half > 1e-12
            lh = np.where(ok_h, np.log(np.maximum(half, 1e-300) / tc_span), -np.inf)
            ws_l.append(np.where(ok_h, lh + glw[None], -np.inf))
        tc_grid = np.ascontiguousarray(np.hstack(xs_l), float)
        log_w_tc = np.ascontiguousarray(np.hstack(ws_l), float)
        m_tc = tc_grid.shape[1]
        td = {i: tc_grid + dte[i][:, None] - ep[i] for i in self.ifos}
        z_all = self.rb.eval_z_at_times(state, td)
        th = np.arccos(np.clip(cth_a, -1.0, 1.0))
        cp, cn, q0, qpn, qnp = self.rb.harmonics_from_z(state, th, wt, z_all, True)
        ctg = np.ascontiguousarray
        logl_3d, logl_tc = marg_tc_phi_dist_det_c(
            ctg(cp.reshape(k_ext * m_tc, 5), complex),
            ctg(cn.reshape(k_ext * m_tc, 5), complex),
            ctg(q0, complex),
            ctg(qpn, complex),
            ctg(qnp, complex),
            ctg(psi_a, float),
            log_w_tc,
            *self._mc0,
            *self._mc1,
            *self._mc2,
        )
        if not return_cache:
            return logl_3d
        return logl_3d, Extrinsic3DCache(
            state,
            ra_a,
            dec_a,
            cth_a,
            psi_a,
            tc_grid,
            log_w_tc,
            cp,
            cn,
            q0,
            qpn,
            qnp,
            logl_tc,
            logl_3d,
        )

    def reconstruct_3d(self, params, cache, idx, rng=None):
        """Draw exact conditional extrinsic sample from an Extrinsic3DCache."""
        rng, c = np.random.default_rng() if rng is None else rng, cache
        mt = _norm_choice(c.logl_tc[idx] + c.log_w_tc[idx], c.tc_grid.shape[1], rng)
        s = slice(idx, idx + 1)
        ag = (
            c.cp[idx, mt : mt + 1],
            c.cn[idx, mt : mt + 1],
            c.q0[s],
            c.qpn[s],
            c.qnp[s],
        )
        v = (c.tc_grid[idx, mt], c.ra[idx], c.dec[idx], c.cos_theta_jn[idx])
        return self._reconstruct_at_psi(
            params,
            *ag,
            float(c.psi_j[idx]),
            *v,
            c.intrinsic_state.jmodes.alpha0,
            rng,
        )
