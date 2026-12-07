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
from types import SimpleNamespace

import numpy as np
from scipy.special import logsumexp, ndtr, ndtri, roots_legendre
from scipy.stats import qmc

import pycbc.inference.models.marg_fast as mf
from pycbc.constants import C_SI
from pycbc.detector import Detector
from pycbc.inference.models.relbin_cpu import marg_psi_phi_dist_c
from pycbc.inference.models.tools import _patterns
from pycbc.waveform.waveform_modes import j_to_source_frame

(_GL12_X, _GL12_W), (_GL8_X, _GL8_W), (_GL4_X, _GL4_W) = map(roots_legendre, (12, 8, 4))
_BR8 = np.array([int(f"{i:08b}"[::-1], 2) for i in range(256)], np.uint8)
_TH_11 = np.arccos(_CTH_11 := np.linspace(-0.98, 0.98, 11))
ExtrinsicEvaluationCache = SimpleNamespace


def _bitrev32(a):
    b = a.view(np.uint8).reshape(*a.shape, 4)[..., ::-1]
    return np.ascontiguousarray(_BR8[b]).view(np.uint32).reshape(a.shape)


def _tn(val, mu, sig, lo=-1.0, hi=1.0, kind=0):
    fa, fb = ndtr((lo - mu) / sig), ndtr((hi - mu) / sig)
    zn = max(float(fb - fa), 1e-300)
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
    n = len(w)
    i = np.clip(np.searchsorted(cdf, u), 0, n - 1)
    clo = np.where(i > 0, cdf[np.maximum(i - 1, 0)], 0.0)
    return i, np.clip((u - clo) / w[i], 0.0, 1.0)


def _norm_choice(lw, n, rng):
    if not np.any(ok := np.isfinite(lw)):
        return int(rng.integers(0, n))
    w = np.exp(np.where(ok, lw - float(np.max(lw[ok])), -np.inf))
    return int(rng.choice(n, p=w / np.sum(w)))


def _mix_sample_logp(u, ws, ms, ss, wu, lo=-1.0, hi=1.0):
    lb, hb = np.full_like(u, lo, float), np.full_like(u, hi, float)
    ut, sp = np.clip(u, 1e-12, 1.0 - 1e-12), hi - lo
    for _ in range(36):
        mid = 0.5 * (lb + hb)
        cdf = wu * (mid - lo) / sp
        for w, m, s in zip(ws, ms, ss, strict=True):
            cdf = cdf + w * _tn(mid, m, s, lo, hi, 0)
        go = cdf >= ut
        hb, lb = np.where(go, mid, hb), np.where(go, lb, mid)
    x = 0.5 * (lb + hb)
    pdf = np.full_like(x, wu / sp, float)
    for w, m, s in zip(ws, ms, ss, strict=True):
        pdf = pdf + w * _tn(x, m, s, lo, hi, 1)
    p = np.where((x >= lo) & (x <= hi), pdf, 0.0)
    return x, np.log(np.maximum(p, 1e-300))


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
            if (pr := prs.get(key)) is not None and hasattr(pr, "bounds"):
                return tuple(map(float, pr.bounds[key]))
            if key == "polarization" and key in sp:
                return (float(sp[key]) - 1e-6, float(sp[key]) + 1e-6)
            return df

        pi = math.pi
        self.ra_min, self.ra_max = _b("ra", "ra_bounds", (0.0, 2.0 * pi))
        db = self.dec_min, self.dec_max = _b("dec", "dec_bounds", (-0.5 * pi, 0.5 * pi))
        self.sin_dec_min, self.sin_dec_max = math.sin(db[0]), math.sin(db[1])
        i0, i1 = _b("inclination", "incl_bounds", (0.0, pi))
        self.cos_incl_min, self.cos_incl_max = math.cos(i1), math.cos(i0)
        p0, p1 = _b("polarization", "pol_bounds", (0.0, pi))
        self.pol_period = p1 - p0
        self.n_rqmc, self.n_tc = int(kw.get("n_rqmc", 64)), int(kw.get("n_tc", 10))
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
        lp_tab, ln_d0, inv_dln = np.empty(0, float), 0.0, 0.0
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
        ub = qmc.Sobol(d=3, scramble=False).random_base2(me)[: self.n_rqmc]
        self._sobol_rev = _bitrev32((ub * 4294967296.0).astype(np.uint32))
        self._cond_active, self._cond_sig_c = False, 0.45
        self._cond_mu_int = self._cond_mu_ext = self._cond_b = self._d1_sky = None

    def _wt(self, nh):
        fp, fx, dt = _patterns(self.dets, nh)
        return np.array([0.5 * (fp[d] + 1j * fx[d]) for d in self.ifos]), dt

    def _next_sobol(self):
        rng, two, one = self._rng, np.uint32(2), np.uint32(1)
        s = rng.integers(0, 2**32, size=(1, 3), dtype=np.uint32)
        m1, m2 = rng.integers(0, 2**31, size=(2, 1, 3), dtype=np.uint32) * two + one
        with np.errstate(over="ignore"):
            x = self._sobol_rev + s
            x = (x ^ (x << np.uint32(5))) * m1
            x = (x ^ (x << np.uint32(11))) * m2
            x ^= x << np.uint32(7)
        return (_bitrev32(x).astype(float) + 0.5) * (1.0 / 4294967296.0)

    def update_conditional_proposal(self, z_int, z_ext, logw):
        """Update block-Cholesky conditional shift mu_ext(z_int)."""
        zi = np.asarray(z_int, float)
        ze = np.asarray(z_ext, float)
        zi = zi[:, None] if zi.ndim == 1 else zi
        ze = ze[:, None] if ze.ndim == 1 else ze
        lw = np.asarray(logw, float)
        ok = np.isfinite(lw) & np.all(np.isfinite(zi), 1) & np.all(np.isfinite(ze), 1)
        if int(np.sum(ok)) < max(8, zi.shape[1] + 2):
            return
        w = np.exp(lw[ok] - float(np.max(lw[ok])))
        w /= float(np.sum(w))
        if (1.0 / float(np.sum(w * w))) < max(6.0, zi.shape[1] + 1.0):
            return
        zio, zeo = zi[ok], ze[ok]
        mui, mue = w @ zio, w @ zeo
        di, de = zio - mui[None], zeo - mue[None]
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

    def _marg_c(self, cp, cn, q0, qpn, qnp, lwt, scr=0):
        ca = [np.ascontiguousarray(a, complex) for a in (cp, cn, q0, qpn, qnp)]
        m = self._mc0 + self._mc1 + self._mc2 + (int(scr),)
        return marg_psi_phi_dist_c(*ca, np.ascontiguousarray(lwt, float), *m)

    def _quad_peak(self, vec, t_arr, dt_step, floor_r2=0.5):
        ip = int(np.argmax(vec))
        tp, r2, stc = float(t_arr[ip]), max(float(vec[ip]), floor_r2), 0.005
        if 0 < ip < len(vec) - 1:
            ym, y0, yp = float(vec[ip - 1]), float(vec[ip]), float(vec[ip + 1])
            if (d2 := ym - 2.0 * y0 + yp) < -1e-12:
                tp += max(-0.5, min(0.5, 0.5 * (ym - yp) / d2)) * dt_step
                r2 = max(r2, y0 - 0.125 * ((ym - yp) ** 2) / d2)
            if (curv := max(-d2 / (dt_step * dt_step), 0.0)) > 1e-6:
                stc = 1.0 / math.sqrt(max(0.5 * curv, 1e-6))
        sb = 1.0 / (2.0 * math.pi * max(self.rb._f_het, 40.0) * math.sqrt(r2))
        return ip, tp, r2, min(0.015, max(2e-5, min(stc, 2.5 * sb)))

    def _draw_sky_d3(self, u0, u1, order, t_pk, sig_t, r2pk, f_obs, r2_tot, muc):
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
        cb = 1.5 / (2.0 * math.pi * fh)
        s0 = [max(2e-5, min(sig_t[d], cb / math.sqrt(r2pk[d]))) for d in self.ifos]
        ws = np.array([1.0 / (v * v) for v in s0])
        loc_m = np.array([self.loc[d] for d in self.ifos])
        wsum = float(np.sum(ws))
        inv_fo = 1.0 / np.maximum([f_obs[d] for d in self.ifos], 0.05)
        ja_c, regs = 0.08 + 0.25 * (muc * muc if muc is not None else 0.85), []
        for nr in nrs:
            e1 = np.cross([0, 0, 1] if abs(nr[2]) < 0.9 else [1, 0, 0], nr)
            e1 /= la.norm(e1)
            e2 = np.cross(nr, e1)
            gs = (np.vstack((e1, e2)) @ loc_m.T) / C_SI
            dg = gs - ((gs @ ws) / wsum)[:, None]
            n3 = np.column_stack((nr, nr + eps * e1, nr + eps * e2))
            wt3, _ = self._wt(n3 / la.norm(n3, axis=0, keepdims=True))
            pwr = np.real(wt3 * np.conj(wt3))
            fr = pwr / np.maximum(np.sum(pwr, axis=0, keepdims=True), 1e-12)
            ga = (fr[:, 1:] - fr[:, :1]) / eps
            ja = (ja_c * r2_tot) * ga.T @ (ga * inv_fo[:, None])
            ev, vec = la.eigh(1.30 * la.inv((dg * ws) @ dg.T + ja + 1.5 * np.eye(2)))
            ev = np.clip(ev, 0.0035**2, 0.75**2)
            sr = (vec * ev) @ vec.T
            ld = float(np.sum(np.log(ev)))
            regs.append((nr, e1, e2, la.cholesky(sr), la.inv(sr), ld))
        wtr, dtr = self._wt(np.column_stack(nrs))
        pwr = np.maximum(4.0 * np.real(wtr * np.conj(wtr)), 1e-8)
        pt = np.sum(pwr, axis=0)
        fo_a = np.array([max(f_obs[d], 0.05) for d in self.ifos])[:, None]
        ant = 1.5 * np.log(np.maximum(pt, 1e-8))
        ant -= 0.15 * r2_tot * np.sum(((pwr / pt[None] - fo_a) ** 2) / fo_a, axis=0)
        for d in order[3:]:
            dto = (t_pk[d0] + ep[d0]) - (t_pk[d] + ep[d])
            ant -= 0.5 * ((dtr[d0] - dtr[d] - dto) / sig_t[d]) ** 2
        pr = np.clip(np.exp(np.clip(ant - float(np.max(ant)), -12.0, 0.0)), 0.0, 1.0)
        pr = np.clip(pr / np.sum(pr), 0.015, 0.985)
        wc = np.array([pr[0] * (1.0 - wd), pr[1] * (1.0 - wd), wd])
        nh = np.empty((3, m_pts), float)
        m0, m1 = u0 < wc[0], (u0 >= wc[0]) & (u0 < wc[0] + wc[1])
        for mk, ir, uo in ((m0, 0, 0.0), (m1, 1, wc[0])):
            if np.any(mk):
                uu = np.clip((u0[mk] - uo) / wc[ir], 1e-12, 1.0 - 1e-12)
                rad, ang = np.sqrt(5.0 * (uu**-0.4 - 1.0)), (2.0 * math.pi) * u1[mk]
                cs = np.column_stack((np.cos(ang), np.sin(ang)))
                nh[:, mk] = _stereo(
                    (rad[:, None] * cs) @ regs[ir][3].T, *regs[ir][:3], False
                )
        if np.any(m2 := ~(m0 | m1)):
            nh[:, m2] = _iso_nhat((u0[m2] - wc[0] - wc[1]) / wc[2], u1[m2])
        lp = np.empty((3, m_pts), float)
        for ir in range(2):
            yr, lj = _stereo(nh, *regs[ir][:3], True)
            qd = np.sum((yr @ regs[ir][4]) * yr, axis=1)
            c0 = math.log(wc[ir] / (2.0 * math.pi)) - 0.5 * regs[ir][5]
            lp[ir] = c0 - 3.5 * np.log1p(0.2 * qd) + lj
        lp[2] = math.log(wc[2] / (4.0 * math.pi))
        return nh, logsumexp(lp, axis=0), regs[int(np.argmax(ant))][0]

    def _draw_sky_d2(self, u0, u1, order, t_pk, sig_t, r2pk, st, muc):
        wd, ep, m_pts = self.defensive_frac, self.rb.data_epochs, len(u0)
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
        sc = min(0.25, max(0.008, 2.0 * math.hypot(s0, s1) / tmax))
        sw, naz, daz = min(0.45, max(0.14, 5.0 * sc)), 64, 2.0 * math.pi / 64.0
        azc = (np.arange(naz, dtype=float) + 0.5) * daz
        sr = math.sqrt(max(1.0 - mus * mus, 0.0))
        tr = np.cos(azc) * uv[:, None] + np.sin(azc) * vv[:, None]
        nrng = mus * dh[:, None] + sr * tr
        zr = self.rb.eval_z_at_times(st, {d: np.array([[t_pk[d]]]) for d in self.ifos})
        zr64 = np.broadcast_to(zr, (self.n_ifo, naz, 1, self.rb.n_streams))
        wtr, _ = self._wt(nrng)
        th0 = np.full(naz, math.acos(muc) if muc is not None else 0.7)
        cr, cnr, q0r, qpnr, qnpr = self.rb.harmonics_from_z(st, th0, wtr, zr64)
        coh = self._marg_c(cr[:, 0], cnr[:, 0], q0r, qpnr, qnpr, np.zeros(naz), 1)
        ant = 0.75 * (coh - float(np.max(coh)))
        ea = np.exp(np.clip(ant, -12.0, 0.0))
        waz = (1.0 - wd) * (ea / np.sum(ea)) + wd / naz
        caz = np.cumsum(waz)
        caz[-1] = 1.0
        wc, nh, mc = 0.85 * (1.0 - wd), np.empty((3, m_pts), float), u0 < (1.0 - wd)
        if np.any(mc):
            um, swc = u0[mc], 1.0 - wd - wc
            mv = np.where(
                um < wc,
                _tn(um / wc, mus, sc, kind=2),
                _tn((um - wc) / swc, mus, sw, kind=2),
            )
            ua = np.clip(u1[mc], 0.0, 1.0 - 1e-12)
            bi, df = _sample_cdf(caz, waz, ua)
            azv = (bi + df) * daz
            stv = np.sqrt(np.maximum(1.0 - mv * mv, 0.0))
            trm = np.cos(azv) * uv[:, None] + np.sin(azv) * vv[:, None]
            nh[:, mc] = mv * dh[:, None] + stv * trm
        if np.any(~mc):
            nh[:, ~mc] = _iso_nhat((u0[~mc] - (1.0 - wd)) / wd, u1[~mc])
        mua = np.clip(dh @ nh, -1.0, 1.0)
        aza = np.arctan2(vv @ nh, uv @ nh) % (2.0 * math.pi)
        ba = np.clip(np.floor(aza / daz).astype(np.int64), 0, naz - 1)
        qmu = 0.85 * _tn(mua, mus, sc, kind=1) + 0.15 * _tn(mua, mus, sw, kind=1)
        qp = (1.0 - wd) * qmu * (waz[ba] / daz) + wd / (4.0 * math.pi)
        return nh, np.log(np.maximum(qp, 1e-300)), nrng[:, int(np.argmax(ant))]

    def _scan_costh_mix(self, st, nh_pk, t_pk, wd):
        z1 = self.rb.eval_z_at_times(st, {d: np.array([[t_pk[d]]]) for d in self.ifos})
        z11 = np.broadcast_to(z1, (self.n_ifo, 11, 1, self.rb.n_streams))
        w11_a = np.broadcast_to(self._wt(nh_pk[:, None])[0], (self.n_ifo, 11))
        c11, cn11, q0, qpn, qnp = self.rb.harmonics_from_z(st, _TH_11, w11_a, z11)
        ell = self._marg_c(c11[:, 0], cn11[:, 0], q0, qpn, qnp, np.zeros(11))
        w11 = np.exp(ell - float(np.max(ell)))
        w11 /= max(float(np.sum(w11)), 1e-300)
        pos = _CTH_11 >= 0.0
        pw, nw = float(np.sum(w11[pos])), float(np.sum(w11[~pos]))
        if pw > 0.15 and nw > 0.15:
            ms, ss = [], []
            for mk, wt in ((pos, pw), (~pos, nw)):
                m = float(np.sum(w11[mk] * _CTH_11[mk]) / wt)
                v = float(np.sum(w11[mk] * (_CTH_11[mk] - m) ** 2) / wt)
                ms.append(m)
                ss.append(min(0.65, max(0.12, 1.4 * math.sqrt(v))))
            return ((1 - wd) * pw, (1 - wd) * nw), tuple(ms), tuple(ss), wd
        mu = float(np.sum(w11 * _CTH_11))
        sig = max(0.06, 1.5 * math.sqrt(float(np.sum(w11 * (_CTH_11 - mu) ** 2))))
        ss = (min(0.65, sig), min(0.65, max(0.22, 3.0 * sig)))
        return (1.0 - wd - 0.05, 0.05), (mu, mu), ss, wd

    def _draw_3d_extrinsics(self, t_grid, snr_sq, z_int=None, state=None):
        u = self._next_sobol()
        u0, u1, u2 = u[:, 0], u[:, 1], u[:, 2]
        ipk, tpk, st, r2p = {}, {}, {}, {}
        for d in self.ifos:
            res_q = self._quad_peak(snr_sq[d], t_grid, self.rb.dt_g)
            ipk[d], tpk[d], r2p[d], st[d] = res_q
        cmin, cmax = self.cos_incl_min, self.cos_incl_max
        vol = (self.ra_max - self.ra_min) * (self.sin_dec_max - self.sin_dec_min)
        if sum(r2p.values()) < 4.0:
            nh, cth = _iso_nhat(u0, u1), cmin + u2 * (cmax - cmin)
            lq3 = np.full(len(u0), -math.log(4.0 * math.pi * (cmax - cmin)), float)
        else:
            hm = not state.is_aligned_single_stream or self.rb.n_active_modes > 1
            if state is not None and hm:
                offs = np.arange(-18, 19, dtype=float) * 0.0002
                tl = {d: (t_grid[ipk[d]] + offs)[None] for d in self.ifos}
                z_loc = self.rb.eval_z_at_times(state, tl)
                for k, d in enumerate(self.ifos):
                    ev2, v2 = np.linalg.eigh(state.m_stack[k])
                    thr = 1e-4 * max(float(np.max(ev2)), 1e-30)
                    inv2 = np.where(ev2 > thr, 1.0 / np.maximum(ev2, 1e-12), 0.0)
                    p2 = z_loc[k, 0] @ np.conj(v2)
                    q2 = np.sum(np.real(p2 * np.conj(p2)) * inv2[None], axis=1)
                    res_q = self._quad_peak(q2, tl[d][0], 2e-4, r2p[d])
                    _, tpk[d], r2p[d], st[d] = res_q
            order = sorted(self.ifos, key=lambda d: -r2p[d])
            r2_tot = max(sum(r2p.values()), 1.0)
            f_obs = {d: r2p[d] / r2_tot for d in self.ifos}
            muc, sigc = self._predict_cos_th(z_int)
            if self.n_ifo >= 3:
                args = (u0, u1, order, tpk, st, r2p, f_obs, r2_tot, muc)
                nh, lq_sky, nh_pk = self._draw_sky_d3(*args)
            elif self.n_ifo == 2:
                args = (u0, u1, order, tpk, st, r2p, state, muc)
                nh, lq_sky, nh_pk = self._draw_sky_d2(*args)
            else:
                if self._d1_sky is None:
                    re = np.linspace(self.ra_min, self.ra_max, 17)
                    se = np.linspace(self.sin_dec_min, self.sin_dec_max, 17)
                    xm, ym = 0.5 * (re[:-1] + re[1:]), 0.5 * (se[:-1] + se[1:])
                    rr, ss = np.meshgrid(xm, ym, indexing="ij")
                    df = np.arcsin(np.clip(ss.ravel(), -1.0, 1.0))
                    ln, cd = rr.ravel() - self.gmst, np.cos(df)
                    nd = np.array([cd * np.cos(ln), cd * np.sin(ln), np.sin(df)])
                    r3, wd1 = np.abs(self._wt(nd)[0][0]) ** 3, self.defensive_frac
                    w = (1.0 - wd1) * (r3 / np.sum(r3)) + wd1 / 256.0
                    c = np.cumsum(w)
                    c[-1] = 1.0
                    self._d1_sky = (re, se, w, c, (re[1] - re[0]) * (se[1] - se[0]))
                re, se, w1, c1, ar = self._d1_sky
                pi, fx = _sample_cdf(c1, w1, u0)
                fy, ir, isd = np.clip(u1, 0.0, 1.0), pi // 16, pi % 16
                ras = re[ir] + fx * (re[ir + 1] - re[ir])
                sds = se[isd] + fy * (se[isd + 1] - se[isd])
                cds, lons = np.sqrt(np.maximum(1.0 - sds * sds, 0.0)), ras - self.gmst
                nh = np.array([cds * np.cos(lons), cds * np.sin(lons), sds])
                lq_sky, nh_pk = np.log(w1[pi] / ar), nh[:, int(np.argmax(w1[pi]))]
            wd = self.defensive_frac
            if muc is not None:
                sw_c = min(0.55, max(0.10, 4.0 * sigc))
                mix = ((1.0 - wd - 0.05, 0.05), (muc, muc), (sigc, sw_c), wd)
            else:
                mix = self._scan_costh_mix(state, nh_pk, tpk, max(wd, 0.08))
            cth, lp_c = _mix_sample_logp(u2, *mix, lo=cmin, hi=cmax)
            lq3 = lq_sky + lp_c
        dec = np.arcsin(np.clip(nh[2], -1.0, 1.0))
        ra = (np.arctan2(nh[1], nh[0]) + self.gmst) % (2.0 * math.pi)
        ok_b = (ra >= self.ra_min) & (ra <= self.ra_max)
        ok_b &= (dec >= self.dec_min) & (dec <= self.dec_max)
        lpi3 = np.where(ok_b, -math.log(vol * (cmax - cmin)), -np.inf)
        return ra, dec, nh, cth, lpi3, lq3, tpk, st, r2p

    def _tc_center_width(self, dte, t_pk, sig_t, r2pk):
        ep = self.rb.data_epochs
        num, den = np.zeros(len(next(iter(dte.values()))), float), 0.0
        for d in self.ifos:
            wd = r2pk[d] / max(sig_t[d] ** 2, 1e-12)
            num, den = num + wd * (t_pk[d] + ep[d] - dte[d]), den + wd
        tc_s = np.clip(num / max(den, 1e-30), self.tc_min, self.tc_max)
        s_inv = max(sum(1.0 / (sig_t[d] ** 2) for d in self.ifos), 1.0)
        return tc_s, 1.0 / math.sqrt(s_inv)

    def _build_tc_quad(self, tc_s, sn, rho_net):
        use_t = rho_net < 14.0
        wh = min(0.5 * self.tc_span, max((12.0 if use_t else 7.5) * sn, 0.0002))
        ta, tb = np.maximum(self.tc_min, tc_s - wh), np.minimum(self.tc_max, tc_s + wh)
        ta = np.where(tb - ta < 1e-4, np.maximum(self.tc_min, tb - 1e-4), ta)
        xp, wp = (_GL12_X, _GL12_W) if self.n_tc >= 10 else (_GL8_X, _GL8_W)
        npk = len(xp)
        tcn = np.empty((len(tc_s), npk + (8 if use_t else 0)), float)
        wtc = np.zeros_like(tcn)
        segs = [(ta, tb, 0, npk, xp, wp)]
        if use_t:
            segs += [
                (self.tc_min, ta, npk, npk + 4, _GL4_X, _GL4_W),
                (tb, self.tc_max, npk + 4, npk + 8, _GL4_X, _GL4_W),
            ]
        for a, b, s0, s1, gx, gw in segs:
            h = 0.5 * (b - a)
            tcn[:, s0:s1] = 0.5 * (a + b)[:, None] + h[:, None] * gx
            wtc[:, s0:s1] = (h[:, None] * gw) / self.tc_span
        return tcn, np.where(wtc > 0.0, np.log(np.maximum(wtc, 1e-300)), -np.inf)

    def marginalize(self, params, z_int=None, return_cache=False):
        """Evaluate joint 7D marginalized log-likelihood ratio."""
        st, ep = self.rb.prepare_intrinsic(params), self.rb.data_epochs
        t0, t1 = self.tc_min - 0.045 - max(ep.values()), self.tc_max + 0.045
        tg, s2, _ = self.rb.dominant_snr_series(st, t0, t1 - min(ep.values()))
        res = self._draw_3d_extrinsics(tg, s2, z_int, st)
        ra, dec, nh, cth, lpi3, lq3, tpk, sigt, r2pk = res
        m_pts, (wt, dte) = len(ra), self._wt(nh)
        tc_s, sn = self._tc_center_width(dte, tpk, sigt, r2pk)
        th = np.arccos(np.clip(cth, -1.0, 1.0))
        tpk_d = {i: tc_s[:, None] + dte[i][:, None] - ep[i] for i in self.ifos}
        z_pk = self.rb.eval_z_at_times(st, tpk_d)
        cp_p, cn_p, q0m, qpnm, qnpm = self.rb.harmonics_from_z(st, th, wt, z_pk, True)
        z0 = np.zeros(m_pts)
        lb_sky = self._marg_c(cp_p[:, 0], cn_p[:, 0], q0m, qpnm, qnpm, z0, 1)
        lws = np.where(np.isfinite(lpi3), lpi3 - lq3, -np.inf)
        ub = lb_sky + lws
        surv = np.flatnonzero(np.isfinite(ub) & (ub >= float(np.max(ub)) - 22.0))
        lsky, cp_s, cn_s, tcn, lwtc = np.full(m_pts, -np.inf), None, None, None, None
        if len(surv) > 0:
            rn_s = math.sqrt(sum(r2pk.values()))
            tcn, lwtc = self._build_tc_quad(tc_s[surv], sn, rn_s)
            m_s, ntc = tcn.shape
            dt_off = tcn - tc_s[surv, None]
            if np.max(np.abs(dt_off - dt_off[:1])) < 1e-12:
                td = {i: tc_s[surv] + dte[i][surv] - ep[i] for i in self.ifos}
                z_s = self.rb.eval_z_tc_grid(st, td, dt_off[0])
            else:
                td = {i: tcn + dte[i][surv, None] - ep[i] for i in self.ifos}
                z_s = self.rb.eval_z_at_times(st, td)
            args_h = (st, th[surv], wt[:, surv], z_s, False)
            cp_s, cn_s, _, _, _ = self.rb.harmonics_from_z(*args_h)
            nq, qs = q0m.shape[1], (q0m, qpnm, qnpm)
            sh = (m_s, ntc, nq)
            qb = [np.broadcast_to(a[surv, None], sh).reshape(-1, nq) for a in qs]
            lw_f = (lws[surv, None] + lwtc).ravel()
            ll_f = self._marg_c(cp_s.reshape(-1, 5), cn_s.reshape(-1, 5), *qb, lw_f)
            lsky[surv] = logsumexp(ll_f.reshape(m_s, ntc) + lwtc, axis=1)
        lt = lsky + lws
        if not np.any(ok := np.isfinite(lt)):
            lmarg, vess = -np.inf, 0.0
        else:
            lmarg = float(logsumexp(lt[ok]) - math.log(m_pts))
            wn = np.exp(lt[ok] - float(np.max(lt[ok])))
            vess = (float(np.sum(wn)) ** 2) / max(float(np.sum(wn * wn)), 1e-300)
        if not return_cache:
            return lmarg, {"vess": vess, "ess_frac": vess / m_pts}
        co = ExtrinsicEvaluationCache(intrinsic_state=st, ra=ra, dec=dec)
        co.cos_theta_jn, co.log_pi3, co.log_q3, co.log_w_sky = cth, lpi3, lq3, lws
        co.surv, co.tc_nodes, co.log_w_tc, co.cp, co.cn = surv, tcn, lwtc, cp_s, cn_s
        co.q0, co.qpn, co.qnp, co.logl_sky = q0m, qpnm, qnpm, lsky
        co.logl_marg, co.vess = lmarg, vess
        return lmarg, co

    def reconstruct_extrinsic(self, params, cache, rng=None):
        """Draw exact conditional 7D sample (tc, ra, dec, pol, incl, phi0, dL)."""
        rng, c, rb = np.random.default_rng() if rng is None else rng, cache, self.rb
        jl = _norm_choice(c.logl_sky[c.surv] + c.log_w_sky[c.surv], len(c.surv), rng)
        js, cpj, cnj, ntc = int(c.surv[jl]), c.cp[jl], c.cn[jl], c.cp.shape[1]
        qb = [np.broadcast_to(a[js], (ntc, a.shape[1])) for a in (c.q0, c.qpn, c.qnp)]
        ltc = self._marg_c(cpj, cnj, *qb, np.zeros(ntc)) + c.log_w_tc[jl]
        rs = _norm_choice(ltc, ntc, rng)
        n_psi, psis = 256, np.linspace(0.0, math.pi, 256, endpoint=False)
        sv = np.exp(-2j * psis)
        s2, sr, sj = sv * sv, slice(rs, rs + 1), slice(js, js + 1)
        cp_s = sv[:, None] * cpj[sr] + np.conj(sv)[:, None] * cnj[sr]
        cp_s[:, 0] = np.real(cp_s[:, 0])
        qp_s = c.q0[sj] + s2[:, None] * c.qpn[sj] + np.conj(s2)[:, None] * c.qnp[sj]
        mp_al = self.marginalize_phase and rb.is_aligned_single_stream
        if mp_al:
            hhp = np.maximum(np.real(qp_s[:, self._max_q_m]), 0.0)
            q0_p = np.zeros((n_psi, c.q0.shape[1]), complex)
            qz, z_p = q0_p.copy(), np.zeros(n_psi)
            q0_p[:, self._max_q_m] = hhp
            lpsi = self._marg_c(cp_s, 0 * cp_s, q0_p, qz, qz, z_p)
            ss = _norm_choice(lpsi, n_psi, rng)
            psi_j = float(psis[ss]) + float(rng.uniform(-0.5, 0.5) * (math.pi / n_psi))
            sh_draw, hh_sel = cp_s[ss, 2], float(hhp[ss])
        else:
            shg, hhg, n_phi = mf.phase_grid_from_harmonics(cp_s, qp_s, rho_max=80.0)
            est = np.where(shg > 0, 0.5 * shg * shg / np.maximum(hhg, 1e-300), 0.0)
            si, pi = np.nonzero(est >= (float(np.max(est)) - 28.0))
            sp, hp = np.maximum(shg[si, pi], 0.0), np.maximum(hhg[si, pi], 1e-300)
            r_hp = rb.reference_distance * hp / np.maximum(sp, 1e-300)
            ud = rb.reference_distance / np.clip(r_hp, self.dmin, self.dmax)
            pk = _norm_choice(sp * ud - 0.5 * hp * ud * ud, len(si), rng)
            ss, psel = int(si[pk]), int(pi[pk])
            psi_j, phi0_d = float(psis[ss]), float(psel) * (2.0 * math.pi / n_phi)
            sh_draw = sh_sel = float(shg[ss, psel])
            hh_sel = float(max(hhg[ss, psel], 0.0))
        dref, sc = rb.reference_distance, rb.reference_distance / rb.dist_ref
        dd = rb.draw_distance(sh_draw * sc, -0.5 * hh_sel * sc * sc, rng=rng)
        dist_d = float(dd[0]["distance"])
        if mp_al:
            phis = np.linspace(0.0, 2.0 * math.pi, 512, endpoint=False)
            lph = (dref / dist_d) * np.real(sh_draw * np.exp(-2j * phis))
            phi0_d = float(phis[_norm_choice(lph, 512, rng)])
            sh_sel = float(np.real(sh_draw * np.exp(-2j * phi0_d)))
        th_jn = math.acos(min(1.0, max(-1.0, float(c.cos_theta_jn[js]))))
        a0r = c.intrinsic_state.jmodes.alpha0
        args_j = (params, th_jn, phi0_d, psi_j, a0r, rb.approximant)
        incl_d, coa_d, pol_d = j_to_source_frame(*args_j, pol_period=self.pol_period)
        ud = dref / dist_d
        out = {"tc": float(c.tc_nodes[jl, rs]), "ra": float(c.ra[js])}
        out |= {"dec": float(c.dec[js]), "polarization": pol_d, "inclination": incl_d}
        out |= {"coa_phase": coa_d, "distance": dist_d, "theta_jn": th_jn}
        out |= {"psi_j": psi_j, "phi0_j": phi0_d}
        out["loglr"] = float(ud * sh_sel - 0.5 * ud * ud * hh_sel)
        return out
