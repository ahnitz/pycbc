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
from pycbc.inference.models.relbin_cpu import sample_psi_marg_phi_dist_c
from pycbc.inference.models.tools import _patterns
from pycbc.waveform.waveform_modes import j_to_source_frame

_BR8 = np.array([int(f"{i:08b}"[::-1], 2) for i in range(256)], np.uint8)
_TH_15 = np.arccos(_CTH_15 := np.linspace(-0.99, 0.99, 15))
ExtrinsicEvaluationCache = namedtuple(
    "ExtrinsicEvaluationCache",
    "intrinsic_state ra dec cos_theta_jn tc_vals psi_j log_pi3 log_q3 log_w5 "
    "cp cn q0 qpn qnp logl_sky logl_marg vess",
)


def _bitrev32(a):
    b = a.view(np.uint8).reshape(*a.shape, 4)[..., ::-1]
    return np.ascontiguousarray(_BR8[b]).view(np.uint32).reshape(a.shape)


def _tn(val, mu, sig, lo=-1.0, hi=1.0, kind=0):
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
    x, sp, c0 = np.empty_like(u, float), hi - lo, float(wu)
    if wu > 0.0 and np.any(mu := u < c0):
        x[mu] = lo + (u[mu] / c0) * sp
    left = u >= c0
    for w, m, s in zip(ws, ms, ss, strict=True):
        if w > 0.0 and np.any(mk := left & (u < c0 + w)):
            mv, sv = (v[mk] if np.ndim(v) > 0 else v for v in (m, s))
            x[mk], left[mk] = _tn((u[mk] - c0) / w, mv, sv, lo, hi, 2), False
        c0 += w
    if np.any(left):
        x[left] = lo + np.clip(u[left], 0.0, 1.0) * sp
    pdf = np.full_like(x, wu / sp, float)
    for w, m, s in zip(ws, ms, ss, strict=True):
        if w > 0.0:
            pdf = pdf + w * _tn(x, m, s, lo, hi, 1)
    return x, np.log(np.maximum(np.where((x >= lo) & (x <= hi), pdf, 0.0), 1e-300))


class JointExtrinsicMarginalizer:
    """3D Coherent Sky-Inclination RQMC + exact (tc, psi_J, phi_0, d_L)."""

    def __init__(self, rel_model, tc_bounds, d_bounds=None, **kw):
        rb = self.rb = rel_model
        self.ifos, self.n_ifo = rb.ifos, len(rb.ifos)
        self.tc_min, self.tc_max = float(tc_bounds[0]), float(tc_bounds[1])
        self.tc_center = 0.5 * (self.tc_min + self.tc_max)
        self.tc_span = self.tc_max - self.tc_min
        prs = getattr(rb, "marginalized_extrinsic_priors", {})
        sp = getattr(rb, "static_params", {})

        def _b(key, k, df):
            if k in kw:
                return tuple(map(float, kw[k]))
            if hasattr(pr := prs.get(key), "bounds"):
                return tuple(map(float, pr.bounds[key]))
            if key == "polarization" and (v := sp.get(key)) is not None:
                return (float(v) - 1e-6, float(v) + 1e-6)
            return df

        pi = math.pi
        self.ra_min, self.ra_max = _b("ra", "ra_bounds", (0.0, 2.0 * pi))
        db = self.dec_min, self.dec_max = _b("dec", "dec_bounds", (-0.5 * pi, 0.5 * pi))
        self.sin_dec_min, self.sin_dec_max = math.sin(db[0]), math.sin(db[1])
        i0, i1 = _b("inclination", "incl_bounds", (0.0, pi))
        self.cos_incl_min, self.cos_incl_max = math.cos(i1), math.cos(i0)
        p0, p1 = _b("polarization", "pol_bounds", (0.0, pi))
        self.pol_period, self.n_rqmc = p1 - p0, int(kw.get("n_rqmc", 64))
        self.defensive_frac = float(kw.get("defensive_frac", 0.06))
        self.tail_snr_threshold = th_s = float(kw.get("tail_snr_threshold", 10.0))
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
            lp_tab = np.ascontiguousarray(
                self._dist_logpdf(np.exp(np.linspace(ln_d0, l1, 1024))), float
            )
            inv_dln = 1023.0 / max(l1 - ln_d0, 1e-12)
        if getattr(rb, "dist_locs", None) is None:
            dlg = np.linspace(self.dmin, self.dmax, 512)
            lpg = self._dist_logpdf(dlg)
            ddg = np.exp(np.where(np.isfinite(lpg), lpg - float(np.max(lpg)), -1e9))
            rb.dist_ref, rb.dist_locs = rb.reference_distance, dlg
            rb.dist_density = ddg / max(float(np.sum(ddg)) * (dlg[1] - dlg[0]), 1e-300)
            rb.dist_coarse = np.linspace(self.dmin, self.dmax, 100)
        self._mc0 = (rb.reference_distance, self.dmin, self.dmax, th_s)
        self._mc1 = (mp and rb.is_aligned_single_stream, is_pl, ln0, alpha, lp_tab)
        self._mc2 = (ln_d0, inv_dln)
        self.dets = {i: Detector(i, reference_time=self.tc_center) for i in self.ifos}
        self.gmst = float(next(iter(self.dets.values())).gmst_estimate(self.tc_center))
        self.loc = {i: np.asarray(self.dets[i].location, float) for i in self.ifos}
        self._geom_cache, self._max_q_m = {}, rb._max_q_m
        me = max(1, math.ceil(math.log2(max(self.n_rqmc, 2))))
        ub = qmc.Sobol(d=5, scramble=False).random_base2(me)[: self.n_rqmc]
        self._sobol_rev = _bitrev32((ub * 4294967296.0).astype(np.uint32))
        self._cond_active, self._cond_sig_c = False, 0.45
        self._cond_mu_int = self._cond_mu_ext = self._cond_b = self._d1_sky = None

    def _wt(self, nh):
        fp, fx, dt = _patterns(self.dets, nh)
        return np.array([0.5 * (fp[d] + 1j * fx[d]) for d in self.ifos]), dt

    def _next_sobol(self):
        rng, two, one = self._rng, np.uint32(2), np.uint32(1)
        s = rng.integers(0, 2**32, size=(1, 5), dtype=np.uint32)
        m1, m2 = rng.integers(0, 2**31, size=(2, 1, 5), dtype=np.uint32) * two + one
        with np.errstate(over="ignore"):
            x = self._sobol_rev + s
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
        e5 = self._screen_marg(
            st, th5, wt5, self.rb.eval_z_at_times(st, td5)[:, :, None, :]
        )
        for ax, (ip, im) in enumerate(((1, 2), (3, 4))):
            if (d2a := float(e5[ip] - 2 * e5[0] + e5[im])) < -1e-6:
                dl = max(-2.5, min(2.5, -0.5 * float(e5[ip] - e5[im]) / d2a))
                sh += (dl * hs[ax]) * vec[:, ax]
                ev[ax] = np.clip(1.05 * hs[ax] ** 2 / -d2a, 0.0007**2, 0.75**2)
        nr = (x := nr + sh[0] * e1 + sh[1] * e2) / la.norm(x)
        return nr, *_tangent(nr), ev

    def _draw_sky_d3(self, u0, u1, order, t_pk, sig_t, r2pk, f_obs, r2_tot, muc, st=0):
        la, ep, m_pts = np.linalg, self.rb.data_epochs, len(u0)
        wd, fh, eps = min(self.defensive_frac, 0.04), max(self.rb._f_het, 40.0), 1e-3
        if (k := tuple(order[:3])) not in self._geom_cache:
            b1, b2 = self.loc[k[0]] - self.loc[k[1]], self.loc[k[0]] - self.loc[k[2]]
            e3 = np.cross(b1, b2)
            self._geom_cache[k] = (la.pinv(np.vstack((b1, b2))), e3 / la.norm(e3))
        mpinv, e3 = self._geom_cache[k]
        d0, d1, d2 = k
        dt = np.array([(t_pk[d0] + ep[d0]) - (t_pk[d] + ep[d]) for d in (d1, d2)])
        np_v = mpinv @ (-C_SI * dt)
        if (npn := float(la.norm(np_v))) > 0.9998:
            np_v = np_v * (0.9998 / npn)
        np_p = math.sqrt(max(1.0 - float(np.dot(np_v, np_v)), 1e-6))
        nrs = [nr / la.norm(nr) for nr in (np_v + np_p * e3, np_v - np_p * e3)]
        tgs = [_tangent(nr) for nr in nrs]
        ne = [nr + eps * v for nr, t in zip(nrs, tgs, strict=True) for v in t]
        wa, da = self._wt(np.column_stack(nrs + [v / la.norm(v) for v in ne]))
        wtr, dtr = wa[:, :2], {d: v[:2] for d, v in da.items()}
        cb = 1.05 / (2.0 * math.pi * fh)
        si = [max(1.5e-5, min(sig_t[d], cb / math.sqrt(r2pk[d]))) for d in self.ifos]
        ws = (1.0 / np.array(si)) ** 2
        loc_m, wsum = np.array([self.loc[d] for d in self.ifos]), float(np.sum(ws))
        fo_a = np.maximum([f_obs[d] for d in self.ifos], 0.05)[:, None]
        pwr0 = np.maximum(4.0 * np.real(wtr * np.conj(wtr)), 1e-8)
        pt0 = np.sum(pwr0, axis=0)
        ant = 1.5 * np.log(np.maximum(pt0, 1e-8))
        ant -= 0.15 * r2_tot * np.sum(((pwr0 / pt0[None] - fo_a) ** 2) / fo_a, 0)
        for d in order[3:]:
            dto = (t_pk[d0] + ep[d0]) - (t_pk[d] + ep[d])
            ant -= 0.5 * ((dtr[d0] - dtr[d] - dto) / sig_t[d]) ** 2
        ibest, regs, mix_cold = int(np.argmax(ant)), [], None
        if muc is None and st and not st.is_aligned_single_stream and r2_tot > 800:
            mix_cold = self._scan_costh_mix(
                st, nrs[ibest], t_pk, max(self.defensive_frac, 0.08)
            )
        mv_s = mix_cold[1][0] if mix_cold else (0.7 if muc is None else muc)
        ja_c = 0.08 + 0.25 * (mv_s * mv_s)
        for ir, (nr, (e1, e2)) in enumerate(zip(nrs, tgs, strict=True)):
            gs = (np.vstack((e1, e2)) @ loc_m.T) / C_SI
            dg = gs - ((gs @ ws) / wsum)[:, None]
            wt3 = wa[:, (ir, 2 + 2 * ir, 3 + 2 * ir)]
            pwr = np.real(wt3 * np.conj(wt3))
            fr = pwr / np.maximum(np.sum(pwr, axis=0, keepdims=True), 1e-12)
            ga = (fr[:, 1:] - fr[:, :1]) / eps
            ja = (ja_c * r2_tot) * ga.T @ (ga / fo_a)
            ev, vec = la.eigh(1.05 * la.inv((dg * ws) @ dg.T + ja + 1.5 * np.eye(2)))
            ev = np.clip(ev, 0.0007**2, 0.75**2)
            if ir == ibest and st and not st.is_aligned_single_stream and r2_tot > 800:
                nr, e1, e2, ev = self._refine_sky_nr(
                    nr, ev, vec, st, t_pk, sig_t, r2pk, mv_s
                )
            sr, ld = (vec * ev) @ vec.T, float(np.log(ev).sum())
            regs.append((nr, e1, e2, la.cholesky(sr), la.inv(sr), ld))
        pr = np.clip(np.exp(np.clip(ant - float(np.max(ant)), -12.0, 0.0)), 0.0, 1.0)
        pr = np.clip(pr / np.sum(pr), 0.015, 0.985)
        wc = np.array([pr[0] * (1.0 - wd), pr[1] * (1.0 - wd), wd])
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
            qd = np.sum((yr @ regs[ir][4]) * yr, axis=1)
            c0 = math.log(wc[ir] / (2.0 * math.pi)) - 0.5 * regs[ir][5]
            lp[ir] = c0 - 5.0 * np.log1p(0.125 * qd) + lj
        lp[2] = math.log(wc[2] / (4.0 * math.pi))
        return nh, logsumexp(lp, axis=0), regs[ibest][0], mix_cold

    def _draw_sky_d2(self, u0, u1, order, t_pk, sig_t, r2pk, st, _muc):
        wd, ep, m_pts = max(self.defensive_frac, 0.06), self.rb.data_epochs, len(u0)
        fh, k = max(self.rb._f_het, 40.0), tuple(order[:2])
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
        sw, naz, daz = min(0.45, max(0.06, 3.5 * sc)), 64, 2.0 * math.pi / 64.0
        azc, sr = (np.arange(naz, dtype=float) + 0.5) * daz, math.sqrt(1.0 - mus * mus)
        nrng = mus * dh[:, None] + sr * (
            np.cos(azc) * uv[:, None] + np.sin(azc) * vv[:, None]
        )
        zr = self.rb.eval_z_at_times(st, {d: np.array([[t_pk[d]]]) for d in self.ifos})
        zr3 = np.broadcast_to(zr, (self.n_ifo, 2 * naz, 1, self.rb.n_streams))
        wtr = np.tile(self._wt(nrng)[0], (1, 2))
        th3 = np.repeat(np.arccos([-0.65, 0.65]), naz)
        scr_d2 = self._screen_marg(st, th3, wtr, zr3).reshape(2, naz)
        ant = 0.65 * logsumexp(scr_d2, axis=0)
        ea, wdf = np.exp(np.clip(ant - float(np.max(ant)), -12.0, 0.0)), wd
        ea = 0.2 * np.roll(ea, -1) + 0.6 * ea + 0.2 * np.roll(ea, 1)
        waz = (1.0 - wdf) * (ea / np.sum(ea)) + wdf / naz
        caz, wc = np.cumsum(waz), 0.88 * (1.0 - wd)
        nh, mc = np.empty((3, m_pts), float), u0 < (1.0 - wd)
        if np.any(mc):
            um, swc = u0[mc], 1.0 - wd - wc
            m1 = _tn(um / wc, mus, sc, -1, 1, 2)
            mv = np.where(um < wc, m1, _tn((um - wc) / swc, mus, sw, -1, 1, 2))
            bi, df = _sample_cdf(caz, waz, np.clip(u1[mc], 0.0, 1.0 - 1e-12))
            azv, stv = (bi + df) * daz, np.sqrt(np.maximum(1.0 - mv * mv, 0.0))
            nh[:, mc] = mv * dh[:, None] + stv * (
                np.cos(azv) * uv[:, None] + np.sin(azv) * vv[:, None]
            )
        if np.any(~mc):
            nh[:, ~mc] = _iso_nhat((u0[~mc] - (1.0 - wd)) / wd, u1[~mc])
        mua, phi_az = np.clip(dh @ nh, -1.0, 1.0), np.arctan2(vv @ nh, uv @ nh)
        ba = np.clip(np.floor((phi_az % (2.0 * math.pi)) / daz).astype(int), 0, naz - 1)
        qmu = 0.88 * _tn(mua, mus, sc, -1, 1, 1) + 0.12 * _tn(mua, mus, sw, -1, 1, 1)
        qp = (1.0 - wd) * qmu * (waz[ba] / daz) + wd / (4.0 * math.pi)
        sel = []
        for idx in np.argsort(ant)[::-1]:
            if all(min((idx - j) % naz, (j - idx) % naz) >= 6 for j in sel):
                sel.append(int(idx))
                if len(sel) == 4:
                    break
        return nh, np.log(np.maximum(qp, 1e-300)), nrng[:, sel]

    def _scan_costh_mix(self, st, nh_pk, t_pk, wd):
        np_s = 1 if nh_pk.ndim == 1 else nh_pk.shape[1]
        nh_a = nh_pk[:, None] if nh_pk.ndim == 1 else nh_pk
        z1 = self.rb.eval_z_at_times(st, {d: np.array([[t_pk[d]]]) for d in self.ifos})
        z15 = np.broadcast_to(z1, (self.n_ifo, 15 * np_s, 1, self.rb.n_streams))
        wt_a = self._wt(nh_a)[0]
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
                wt_k = wt_a[:, k : k + 1]
                for nz in (9, 5):
                    c0 = float(ct_g[int(np.argmax(el_g))])
                    hw = d_g if nz == 9 else 2.0 * d_g
                    cz = np.linspace(max(-0.999, c0 - hw), min(0.999, c0 + hw), nz)
                    zz = np.broadcast_to(z1, (self.n_ifo, nz, 1, self.rb.n_streams))
                    el_g = self._screen_marg(
                        st, np.arccos(cz), np.repeat(wt_k, nz, 1), zz
                    )
                    ct_g, d_g = cz, float(cz[1] - cz[0])
                    if float(np.max(el_g) - np.partition(el_g, -3)[-3]) <= 5.0:
                        break
                s_flr = 0.004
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

    def _draw_3d_extrinsics(self, u, tpk, st, r2p, z_int=None, state=None):
        u0, u1, u2 = u[:, 0], u[:, 1], u[:, 2]
        cmin, cmax = self.cos_incl_min, self.cos_incl_max
        vol = (self.ra_max - self.ra_min) * (self.sin_dec_max - self.sin_dec_min)
        if sum(r2p.values()) < 4.0:
            nh, cth = _iso_nhat(u0, u1), cmin + u2 * (cmax - cmin)
            lq3 = np.full(len(u0), -math.log(4.0 * math.pi * (cmax - cmin)), float)
        else:
            order = sorted(self.ifos, key=lambda d: -r2p[d])
            r2_tot = max(sum(r2p.values()), 1.0)
            f_obs = {d: r2p[d] / r2_tot for d in self.ifos}
            muc, sigc = self._predict_cos_th(z_int)
            ag, mix_cold = (u0, u1, order, tpk, st, r2p), None
            if self.n_ifo >= 3:
                nh, lq_sky, nh_pk, mix_cold = self._draw_sky_d3(
                    *ag, f_obs, r2_tot, muc, state
                )
            elif self.n_ifo == 2:
                nh, lq_sky, nh_pk = self._draw_sky_d2(*ag, state, muc)
            else:
                if self._d1_sky is None:
                    re = np.linspace(self.ra_min, self.ra_max, 17)
                    se = np.linspace(self.sin_dec_min, self.sin_dec_max, 17)
                    rm, sm = 0.5 * (re[:-1] + re[1:]), 0.5 * (se[:-1] + se[1:])
                    rr, ss = np.meshgrid(rm, sm, indexing="ij")
                    df = np.arcsin(np.clip(ss.ravel(), -1.0, 1.0))
                    ln, cd = rr.ravel() - self.gmst, np.cos(df)
                    nd = np.array([cd * np.cos(ln), cd * np.sin(ln), np.sin(df)])
                    r3, wd1 = np.abs(self._wt(nd)[0][0]) ** 3, self.defensive_frac
                    w = (1.0 - wd1) * (r3 / np.sum(r3)) + wd1 / 256.0
                    ar = (re[1] - re[0]) * (se[1] - se[0])
                    self._d1_sky = (re, se, w, np.cumsum(w), ar)
                re, se, w1, c1, ar = self._d1_sky
                pi, fx = _sample_cdf(c1, w1, u0)
                ir, isd = pi // 16, pi % 16
                sds = se[isd] + np.clip(u1, 0.0, 1.0) * (se[isd + 1] - se[isd])
                lons = re[ir] + fx * (re[ir + 1] - re[ir]) - self.gmst
                cds = np.sqrt(np.maximum(1.0 - sds * sds, 0.0))
                nh = np.array([cds * np.cos(lons), cds * np.sin(lons), sds])
                lq_sky, nh_pk = np.log(w1[pi] / ar), nh[:, int(np.argmax(w1[pi]))]
            wd = self.defensive_frac
            if nh_pk.ndim == 2:
                mixs = self._scan_costh_mix(state, nh_pk, tpk, max(wd, 0.12))
                sec = np.argmax(nh_pk.T @ nh, axis=0)
                cth, lp_c = np.empty_like(u2, float), np.empty_like(u2, float)
                for k, mx in enumerate(mixs):
                    if np.any(mk := sec == k):
                        cth[mk], lp_c[mk] = _mix_sample_logp(u2[mk], *mx, cmin, cmax)
            else:
                sw_c = min(0.55, max(0.10, 4.0 * sigc))
                if muc is not None:
                    mix = ((1.0 - wd - 0.05, 0.05), (muc, muc), (sigc, sw_c), wd)
                elif mix_cold is not None:
                    mix = mix_cold
                else:
                    mix = self._scan_costh_mix(state, nh_pk, tpk, max(wd, 0.08))
                cth, lp_c = _mix_sample_logp(u2, *mix, cmin, cmax)
            lq3 = lq_sky + lp_c
        dec = np.arcsin(np.clip(nh[2], -1.0, 1.0))
        ra = (np.arctan2(nh[1], nh[0]) + self.gmst) % (2.0 * math.pi)
        ok_b = (ra >= self.ra_min) & (ra <= self.ra_max)
        ok_b &= (dec >= self.dec_min) & (dec <= self.dec_max)
        lpi3 = np.where(ok_b, -math.log(vol * (cmax - cmin)), -np.inf)
        return ra, dec, nh, cth, lpi3, lq3

    def _tc_center_width(self, dte, t_pk, sig_t, r2pk):
        ep, num, den = self.rb.data_epochs, np.zeros(len(next(iter(dte.values())))), 0.0
        for d in self.ifos:
            wd = r2pk[d] / max(sig_t[d] ** 2, 1e-12)
            num, den = num + wd * (t_pk[d] + ep[d] - dte[d]), den + wd
        tc_s = np.clip(num / max(den, 1e-30), self.tc_min, self.tc_max)
        si = max(sum(1.0 / (sig_t[d] ** 2) for d in self.ifos), 1.0)
        return tc_s, 1.0 / math.sqrt(si)

    def marginalize(self, params, z_int=None, return_cache=False):
        """Evaluate joint 7D marginalized log-likelihood ratio via 5D RQMC."""
        st, ep = self.rb.prepare_intrinsic(params), self.rb.data_epochs
        u = self._next_sobol()
        t0, t1 = self.tc_min - 0.045 - max(ep.values()), self.tc_max + 0.045
        tpk, sigt, r2pk = self.rb.dominant_snr_peaks(st, t0, t1 - min(ep.values()))
        a3 = (u, tpk, sigt, r2pk, z_int, st)
        ra, dec, nh, cth, lpi3, lq3 = self._draw_3d_extrinsics(*a3)
        m_pts, (wt, dte) = len(ra), self._wt(nh)
        tc_s, sn = self._tc_center_width(dte, tpk, sigt, r2pk)
        if (rho_net := math.sqrt(sum(r2pk.values()))) < 2.0:
            tc_j = self.tc_min + u[:, 3] * self.tc_span
            lq_tc = np.full(m_pts, -math.log(self.tc_span))
        else:
            wt_d, st_d = (0.05 if rho_net < 14.0 else 0.015), max(1.25 * sn, 3e-5)
            ka = (u[:, 3], (1.0 - wt_d,), (tc_s,), (st_d,), wt_d)
            tc_j, lq_tc = _mix_sample_logp(*ka, self.tc_min, self.tc_max)
        th = np.arccos(np.clip(cth, -1.0, 1.0))
        td = {i: tc_j + dte[i] - ep[i] for i in self.ifos}
        z_all = self.rb.eval_z_at_times(st, td)[:, :, None, :]
        cp_p, cn_p, q0m, qpnm, qnpm = self.rb.harmonics_from_z(st, th, wt, z_all, True)
        lps = math.log(self.tc_span * math.pi)
        lpi5 = np.where(np.isfinite(lpi3), lpi3 - lps, -np.inf)
        lw_b = np.where(np.isfinite(lpi5), lpi5 - lq3 - lq_tc, -np.inf)
        cm = (cp_p[:, 0], cn_p[:, 0], q0m, qpnm, qnpm, u[:, 4], lw_b)
        lsky, psi_j, lq_psi = self._marg_c(*cm)
        lw5 = np.where(np.isfinite(lw_b), lw_b - lq_psi, -np.inf)
        lt = lsky + lw5
        if not np.any(ok := np.isfinite(lt)):
            lmarg, vess = -np.inf, 0.0
        else:
            lmarg = float(logsumexp(lt[ok]) - math.log(m_pts))
            wn = np.exp(lt[ok] - float(np.max(lt[ok])))
            vess = (float(np.sum(wn)) ** 2) / max(float(np.sum(wn * wn)), 1e-300)
        if not return_cache:
            return lmarg, {"vess": vess, "ess_frac": vess / m_pts}
        vs = (st, ra, dec, cth, tc_j, psi_j, lpi3, lq3, lw5)
        vs += (cp_p[:, 0], cn_p[:, 0], q0m, qpnm, qnpm, lsky, lmarg, vess)
        return lmarg, ExtrinsicEvaluationCache(*vs)

    def reconstruct_extrinsic(self, params, cache, rng=None):
        """Draw exact conditional 7D sample (tc, ra, dec, pol, incl, phi0, dL)."""
        rng, c, rb = np.random.default_rng() if rng is None else rng, cache, self.rb
        js = _norm_choice(c.logl_sky + c.log_w5, len(c.ra), rng)
        psi_j, sj = float(c.psi_j[js]), slice(js, js + 1)
        sv = np.exp(-2j * psi_j)
        s2, cp_s = sv * sv, sv * c.cp[sj] + np.conj(sv) * c.cn[sj]
        cp_s[:, 0] = np.real(cp_s[:, 0])
        qp_s = c.q0[sj] + s2 * c.qpn[sj] + np.conj(s2) * c.qnp[sj]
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
            sh_draw = sh_sel = float(shg[0, psel])
            hh_sel = float(max(hhg[0, psel], 0.0))
        dd = rb.draw_distance(sh_draw * sc, -0.5 * hh_sel * sc * sc, rng=rng)
        dist_d = float(dd[0]["distance"])
        if mp_al:
            phis = np.linspace(0.0, 2.0 * math.pi, 512, endpoint=False)
            lph = (dref / dist_d) * np.real(sh_draw * np.exp(-2j * phis))
            phi0_d = float(phis[_norm_choice(lph, 512, rng)])
            sh_sel = float(np.real(sh_draw * np.exp(-2j * phi0_d)))
        th_jn = math.acos(min(1.0, max(-1.0, float(c.cos_theta_jn[js]))))
        ja = (params, th_jn, phi0_d, psi_j, c.intrinsic_state.jmodes.alpha0)
        inc_d, coa_d, pol_d = j_to_source_frame(
            *ja, rb.approximant, pol_period=self.pol_period
        )
        ud = dref / dist_d
        r = float(ud * sh_sel - 0.5 * ud * ud * hh_sel)
        ks = "tc ra dec polarization inclination coa_phase distance theta_jn"
        ks = f"{ks} psi_j phi0_j loglr".split()
        v1 = (float(c.tc_vals[js]), float(c.ra[js]), float(c.dec[js]), pol_d, inc_d)
        return dict(zip(ks, (*v1, coa_d, dist_d, th_jn, psi_j, phi0_d, r), strict=True))
