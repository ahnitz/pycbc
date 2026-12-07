# Copyright (C) 2026  Alex Nitz
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation; either version 3 of the License, or (at your
# option) any later version.
"""Next-Gen GAMES sampler (matchedfilter + AMIS/RR + EIM-ROQ + Sobol RQMC)."""

import json, logging, math, time  # noqa: E401
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
from scipy.special import gammaln, gammaincinv, logsumexp, ndtri
from scipy.stats import qmc

from pycbc.inference.io.dynesty import DynestyFile
from pycbc.inference.models.tools import str_to_bool
from pycbc.transforms import apply_transforms
from pycbc.waveform import FailedWaveformError
from .base import BaseSampler, setup_output


_ess = lambda w: float(np.sum(w) ** 2 / max(float(np.sum(w * w)), 1e-30))  # noqa: E731


def _pareto_k(weights):
    w = np.sort((w := np.asarray(weights, float))[np.isfinite(w) & (w > 0.0)])
    m = min(w.size - 1, max(20, w.size // 5, math.ceil(3 * math.sqrt(w.size))))
    if w.size < 10 or m < 5 or (a0 := float(np.mean(x := w[-m:] - w[-m - 1]))) <= 0:
        return 0.0
    d = a0 - 2.0 * float(np.mean(x * (1.0 - (np.arange(m) + 0.5) / m)))
    return 1.5 if d <= 1e-30 else float(min(1.5, max(-1.0, 2.0 - a0 / d)))


def _t_logpdf_parts(x, mus, chols, weights, nu):
    n, d, k = x.shape[0], x.shape[1], len(weights)
    lp, m2 = np.empty((n, k), float), np.empty((n, k), float)
    c0 = gammaln(0.5 * (nu + d)) - gammaln(0.5 * nu) - 0.5 * d * math.log(nu * math.pi)
    lw = np.log(np.maximum(weights, 1e-300))
    for j in range(k):
        y = solve_triangular(chols[j], (x - mus[j]).T, lower=True, check_finite=False)
        q2 = m2[:, j] = np.sum(y * y, axis=0)
        ld = float(np.sum(np.log(np.maximum(np.diag(chols[j]), 1e-300))))
        lp[:, j] = lw[j] + c0 - ld - 0.5 * (nu + d) * np.log1p(q2 / nu)
    return lp, m2, logsumexp(lp, axis=1)


def _safe_chol(cov, reg=1e-4):
    d, c = cov.shape[0], 0.5 * (cov + cov.T)
    s = np.sqrt(np.maximum(np.diag(c), 1e-16))
    r, eye, jit = c / np.outer(s, s), np.eye(d), reg
    for _ in range(8):
        try:
            return s[:, None] * np.linalg.cholesky(r + jit * eye)
        except np.linalg.LinAlgError:
            jit *= 10.0
    return s * eye


def _fit_student_em(x, logw, k_mix=6, nu=6.0, n_iter=12, reg=1e-4, infl=1.03):
    d, ok = x.shape[1], np.isfinite(logw) & np.all(np.isfinite(x), axis=1)
    if int(np.sum(ok)) < max(4, d + 1):
        return np.zeros((1, d)), np.eye(d)[None], np.array([1.0])
    xk, lw0 = x[ok], logw[ok] - float(np.max(logw[ok]))
    te, alpha = min(float(len(lw0)) * 0.45, max(24.0, 4.5 * d)), 1.0
    while alpha > 1e-4 and _ess(np.exp(alpha * lw0)) < te:
        alpha = max(1e-4, alpha * 0.65)
    w = (w := np.exp(alpha * lw0)) / float(np.sum(w))
    k = min(int(k_mix), max(1, int(_ess(w) // max(12.0, 3.0 * d))))
    ch, xsn = [int(np.argmax(w))], xk / np.maximum(np.std(xk, 0), 1e-5)[None]
    while len(ch) < k:
        d2 = ((xsn[:, None] - xsn[ch][None]) ** 2).sum(2).min(1)
        ch.append(int(np.argmax(d2 * w)))
    mus, dx0 = xk[ch].copy(), xk - (w @ xk)[None]
    c0 = _safe_chol(0.4 * ((dx0 * w[:, None]).T @ dx0), reg)
    chols, weights = np.broadcast_to(c0, (k, d, d)).copy(), np.full(k, 1.0 / k)
    for _ in range(n_iter):
        lp, m2, lq = _t_logpdf_parts(xk, mus, chols, weights, nu)
        gw = w[:, None] * np.exp(lp - lq[:, None])
        pi_n, g2 = np.sum(gw, 0), np.maximum((gw * gw).sum(0), 1e-30)
        keep = (pi_n > 1e-3) & ((pi_n**2) / g2 >= max(12.0, 3.0 * d))
        keep = keep if np.any(keep) else (pi_n == np.max(pi_n))
        weights = pi_n[keep] / float(np.sum(pi_n[keep]))
        gwu = (gw := gw[:, keep]) * ((nu + d) / (nu + m2))[:, keep]
        mus = (gwu.T @ xk) / np.maximum(np.sum(gwu, 0), 1e-300)[:, None]
        chols = np.empty((len(weights), d, d), float)
        for j in range(len(weights)):
            dz, sw = xk - mus[j][None], max(float(gw[:, j].sum()), 1e-300)
            chols[j] = _safe_chol(((dz * gwu[:, j : j + 1]).T @ dz) / sw, reg)
    return mus, chols * infl, weights


def _sample_t_mix(mus, chols, weights, nu, u_mat):
    n, d, cdf = u_mat.shape[0], mus.shape[1], np.cumsum(weights)
    cdf[-1] = 1.0
    comp = np.clip(np.searchsorted(cdf, u_mat[:, 0]), 0, len(weights) - 1)
    gu = np.clip(u_mat[:, 1], 1e-12, 1.0 - 1e-12)
    rad = np.sqrt(nu / np.maximum(2.0 * gammaincinv(0.5 * nu, gu), 1e-30))
    z, out = ndtri(np.clip(u_mat[:, 2:], 1e-12, 1.0 - 1e-12)), np.empty((n, d), float)
    for j in range(len(weights)):
        if np.any(m := comp == j):
            out[m] = mus[j][None] + rad[m, None] * (z[m] @ chols[j].T)
    return out


def _scramble_logz(lws, r_scr, n_per):
    lrs = np.full(r_scr, -np.inf)
    for j, r in enumerate(lws.reshape(r_scr, n_per)):
        if np.any(m := np.isfinite(r)):
            lrs[j] = float(logsumexp(r[m]) - math.log(n_per))
    if not np.any(ok := np.isfinite(lrs)):
        return -np.inf, 0.0
    lz = float(logsumexp(lrs[ok]) - math.log(r_scr))
    s = np.std(np.exp(lrs - lz), ddof=1) if int(np.sum(ok)) > 1 else 0.0
    return lz, float(s / math.sqrt(r_scr))


def _box_map(arr, box, sh, fwd=True):
    lo, hi, phis = box
    out, ld = arr.copy(), (np.zeros(len(arr), float) if fwd else None)
    for j in np.nonzero(np.isfinite(lo) & np.isfinite(hi))[0]:
        sp, xj = hi[j] - lo[j], arr[:, j]
        if fwd:
            v = (xj - sh[j] + np.pi) % (2 * np.pi) if j in phis else xj
            u = np.clip((v - lo[j]) / sp, 1e-8, 1.0 - 1e-8)
            out[:, j], ld = np.log(u / (1.0 - u)), ld - np.log(sp * u * (1.0 - u))
        else:
            v = lo[j] + sp / (1.0 + np.exp(-np.clip(xj, -25.0, 25.0)))
            out[:, j] = (v + sh[j] - np.pi) % (2 * np.pi) if j in phis else v
    return out, ld


def _make_prop(mus, chols, wts, df_s, box, sh, m_col):
    def sfn(u):
        y = _sample_t_mix(mus, chols, wts, df_s, u[:, : mus.shape[1] + 2])
        xs = _box_map(y, box, sh, 0)[0]
        if m_col is not None:
            xs[:, m_col] *= np.where(u[:, -1] < 0.5, -1.0, 1.0)
        return xs

    def lpdf(x):
        if m_col is not None:
            (xf := x.copy())[:, m_col] = -x[:, m_col]
            x = np.r_[x, xf]
        y, ld = _box_map(x, box, sh, 1)
        lp = _t_logpdf_parts(y, mus, chols, wts, df_s)[2] + ld
        if m_col is None:
            return lp
        return np.logaddexp(lp[: (n := len(lp) // 2)], lp[n:]) - math.log(2.0)

    return sfn, lpdf


class GamesNextSampler(BaseSampler):
    """Next-Gen GAMES importance sampler (AMIS + RR + EIM-ROQ + Sobol RQMC)."""

    name, io = "games_next", DynestyFile
    _SPECS = json.loads(
        '{"nlive":256,"n_amis_rounds":4,"n_amis_samples":256,"n_prod_samples":2048,'
        '"n_scrambles":8,"df_student":6.0,"n_mix":6,"russian_roulette":true,"rr_margin":'
        '5.0,"rr_eps0":0.1,"use_matchedfilter_scan":true,"use_eim_roq":true,"max_rank":'
        '48,"exact_verify_mode":"mode_b","exact_verify_audit_samples":200,"seed":0}'
    )

    def __init__(self, model, **kwargs):
        super().__init__(model)
        if bad := set(kwargs) - set(self._SPECS):
            raise TypeError(f"Unexpected arguments: {sorted(bad)!r}")
        for k, dv in self._SPECS.items():
            fn = str_to_bool if isinstance(dv, bool) else type(dv)
            setattr(self, k, fn(kwargs.get(k, dv)))
        if self.exact_verify_mode not in ("none", "mode_a", "mode_b"):
            raise ValueError(f"Invalid exact_verify_mode: {self.exact_verify_mode!r}")
        self._rng = np.random.default_rng(self.seed)
        self._samples, self._telemetry, self.log_evidence_err = {}, {}, np.nan
        self.log_evidence, self._n_likelihood_evals, self._n_tier0_evals = -np.inf, 0, 0

    samples, model_stats = property(lambda s: s._samples), property(lambda self: {})
    niterations = property(lambda self: len(self._samples.get("logwt", [])))

    @classmethod
    def from_config(cls, cp, model, output_file=None, nprocesses=1, use_mpi=False):
        s = "sampler"
        obj = cls(model, **{k: cp.get(s, k) for k in cls._SPECS if cp.has_option(s, k)})
        if output_file is not None:
            setup_output(obj, output_file, check_nsamples=False)
        return obj

    def _to_dict(self, vec):
        return dict(zip(self.sampling_params, map(float, vec), strict=True))

    def _eval_tier1(self, vec, keep_cache=False, reconstruct=False):
        m, cth = self.model, None
        m.update(**self._to_dict(vec))
        if not np.isfinite(logp := float(m.logprior)):
            return -np.inf, logp, 0.0, None, None
        logj = float(m.logjacobian)
        m._current_z_int, prev = vec, getattr(m, "_keep_rqmc_cache", False)
        m._keep_rqmc_cache = bool(keep_cache or reconstruct)
        try:
            self._n_likelihood_evals += 1
            if not np.isfinite(logl := float(m.loglikelihood)):
                return -np.inf, logp, logj, None, None
            c = getattr(m, "_last_rqmc_cache", None) if keep_cache else None
            if c is not None and np.any(ok := np.isfinite(lw := c.logl_sky + c.log_w5)):
                w = np.exp(np.where(ok, lw - float(np.max(lw[ok])), -np.inf))
                cth = float(np.sum(w * c.cos_theta_jn) / max(float(np.sum(w)), 1e-30))
            return logl, logp, logj, cth, m.reconstruct() if reconstruct else None
        except FailedWaveformError:
            return -np.inf, logp, logj, None, None
        finally:
            m._keep_rqmc_cache, m._current_z_int = prev, None

    def _wf_params(self):
        m, wt = self.model, self.model.waveform_transforms
        return apply_transforms(m.current_params, wt, False) if wt else m.current_params

    def _eval_tier0(self, vec):
        m = self.model
        m.update(**self._to_dict(vec))
        if not np.isfinite(lp := float(m.logprior)):
            return -np.inf, -np.inf
        try:
            self._n_tier0_evals += 1
            return lp, float(m.eval_tier0_loglr(self._wf_params()))
        except FailedWaveformError:
            return lp, -np.inf

    def _to_sp(self, p):
        tr, sp, d = self.model.sampling_transforms, self.sampling_params, dict(p)
        ts = getattr(tr, "sampling_transforms", ())
        rms = {t._ki[0][:-1]: float(t.rmax) for t in ts if hasattr(t, "rmax")}
        if "mass1" in d and "mass2" in d:
            d["mass1"] = max(float(d["mass1"]), float(d["mass2"]) * 1.0001 + 1e-4)
        for px in ("spin1", "spin2"):
            if px in rms or all(f"{px}{a}" in d for a in "xyz"):
                s = [float(d.get(f"{px}{a}", 0.0)) for a in "xyz"]
                if math.hypot(s[0], s[1]) < 1e-4:
                    s[0], s[1] = s[0] + 1e-4, s[1] + 1.5e-4
                chi, rc = math.sqrt(sum(v * v for v in s)), 0.99 * rms.get(px, 1.0)
                s = [v * (rc / chi) for v in s] if chi > rc > 0.0 else s
                d[f"{px}x"], d[f"{px}y"], d[f"{px}z"] = s
        d = tr.apply(d, False) if tr else d
        if not all(np.isfinite(d.get(k, np.nan)) for k in sp):
            return np.empty((0, len(sp)))
        return np.array([[float(d[k]) for k in sp]], float)

    def _box_spec(self):
        sp, tr = self.sampling_params, self.model.sampling_transforms
        lo, hi = np.full(len(sp), -np.inf), np.full(len(sp), np.inf)
        phis, m_col, bnds = [], None, ((0.0, 1.0), (-1.0, 1.0), (0.0, 2 * np.pi))
        for t in getattr(tr, "sampling_transforms", ()):
            if getattr(t, "mirror", False) and t._outputs[1] in sp:
                m_col = sp.index(t._outputs[1])
            for i_o, nm in enumerate(t._ko if hasattr(t, "rmax") else ()):
                if nm in sp and (i_o != 0 or getattr(t, "radial_mode", "") != "tanh"):
                    lo[j := sp.index(nm)], hi[j] = bnds[i_o]
                    if i_o == 2:
                        phis.append(j)
        return (lo, hi, tuple(phis)), m_col

    def _build_eim(self, hx, hlw, sfn):
        m = self.model
        if not (self.use_eim_roq and getattr(m, "mode_decomposition", False)):
            return
        oi, td, wf = np.argsort(hlw)[::-1], self._to_dict, self._wf_params
        lin = np.linspace(0, len(oi) - 1, min(14, len(oi)), dtype=int)
        u_i = np.unique(np.r_[oi[:28], oi[lin]])
        cal = [(m.update(**td(hx[i])), dict(wf()))[1] for i in u_i]
        xs = sfn(self._rng.random((12, len(self.sampling_params) + 3))) if sfn else ()
        for v in xs:
            m.update(**td(v))
            if np.isfinite(m.logprior):
                cal.append(dict(wf()))
        m.build_eim_roq(cal, max_rank=self.max_rank, tol=1e-5)

    def _stage0_prop(self, iv, sc, box, m_col):
        sp, m, d = self.sampling_params, self.model, len(self.sampling_params)
        fp = getattr(m, "fid_params", None)
        fv = self._to_sp(fp) if fp else np.empty((0, d), float)
        iv_f = np.vstack([fv, iv])[: self.n_amis_samples]
        if not hasattr(m, "eval_tier0_loglr"):
            return None, iv_f
        is_mc = np.array(["mchirp" in p or "mass1" in p or "mass2" in p for p in sp])
        cands, t0f = ([fv] if len(fv) else []), self._eval_tier0
        for j in np.nonzero(is_mc if len(fv) else ())[0]:
            ds = np.linspace(-0.04, 0.04, 17) * sc[j]
            cands.append(fv[0] + np.outer(ds, np.eye(d)[j]))
        n_sc = 192 if self.use_matchedfilter_scan else 64
        pool = np.vstack([*cands, iv[: min(len(iv), n_sc)]])[:n_sc]
        sc0 = [(s, v) for v in pool if np.isfinite(s := sum(t0f(v)))]
        sc0.sort(key=lambda t: -t[0])
        if not sc0:
            return None, iv_f
        seeds = [v for _, v in sc0[: 16 * bool(self.use_matchedfilter_scan)]]
        iv0 = np.vstack([seeds, iv_f])[: self.n_amis_samples] if seeds else iv_f
        x0, step = sc0[0][1], np.where(is_mc, 0.002, 0.04) * sc
        sim = np.vstack([x0[None], x0[None] + np.diag(step)])
        for j in range(d):
            if not np.isfinite(t0f(sim[j + 1])[0]):
                sim[j + 1, j] = x0[j] - step[j]
        neg = lambda v: -s if np.isfinite(s := sum(t0f(v))) else 1e300  # noqa: E731
        opt = {"initial_simplex": sim, "maxfev": 80}
        r = minimize(neg, x0, method="Nelder-Mead", options=opt)
        xm = r.x.copy() if (np.all(np.isfinite(r.x)) and r.fun < 1e299) else x0.copy()
        if not np.isfinite(sm := float(sum(t0f(xm)))):
            xm, sm = x0.copy(), sc0[0][0]
        sig, uf = 0.55 * sc, is_mc | (not len(fv))
        for j in np.nonzero(uf)[0]:
            e = np.eye(d)[j] * (hj := step[j])
            vs = [v for v in (sum(t0f(xm + e)), sum(t0f(xm - e))) if np.isfinite(v)]
            dfj = max(sm - sum(vs) / len(vs), 1e-4) if vs else 1.0
            sig[j] = min(0.35 * sc[j], max(1e-5 * sc[j], hj * math.sqrt(0.5 / dfj)))
        sh, fb = {j: float(xm[j]) for j in box[2]}, np.isfinite(box[0])
        s0 = np.where(fb, 0.7, np.minimum(0.8, 0.45 * sc))
        s1 = np.where(fb, 1.3, np.minimum(1.2, 0.75 * sc))
        sy_c = np.where(uf, np.maximum(1e-5, sig), s0)
        sy_w = np.where(uf, np.minimum(0.4 * sc, 15.0 * sy_c), s1)
        ctrs = []
        for s, sw in [(sm, xm)] + (sc0 if self.use_matchedfilter_scan else []):
            if s < sm - 6.0 or len(ctrs) >= 3:
                break
            syw = _box_map(sw[None], box, sh, True)[0][0]
            if m_col is not None:
                syw[m_col] = abs(syw[m_col])
            if not ctrs or min(np.linalg.norm((syw - c) / sy_c) for c in ctrs) > 2.5:
                ctrs.append(syw)
        k_c, tm = len(ctrs), np.repeat(ctrs, 2, 0)
        tc = np.tile([np.diag(sy_c), np.diag(sy_w)], (k_c, 1, 1))
        tw = np.tile([0.65 / k_c, 0.35 / k_c], k_c)
        return _make_prop(tm, tc, tw, self.df_student, box, sh, m_col), iv0

    def _run_amis_and_eim(self):
        sp, m, n_a = self.sampling_params, self.model, self.n_amis_samples
        df_s, rng, d = self.df_student, self._rng, len(sp)
        box, m_col = self._box_spec()
        em = getattr(m, "extrinsic_marg", None)
        uc = getattr(em, "update_conditional_proposal", None)
        p_fa = m.prior_rvs(size=max(n_a, 256))
        iv = np.column_stack([np.asarray(p_fa[p], float) for p in sp])
        if m_col is not None:
            iv[:, m_col] *= rng.choice((-1.0, 1.0), len(iv))
        sc = np.maximum(np.subtract(*np.percentile(iv, [75, 25], 0)), 1e-4)
        prop, iv0 = self._stage0_prop(iv, sc, box, m_col)
        use_t0 = hasattr(m, "eval_tier0_loglr") and self.russian_roulette
        hx = hlp2 = hlw = off0 = None
        r_props, hist_c, lz_est, last = [], [], 0.0, self.n_amis_rounds - 1
        for r_idx in range(0 if prop is not None else -1, self.n_amis_rounds):
            if r_idx < 0:
                xr, lq_fn, n_b = iv0, None, len(iv0)
            else:
                sfn, lq_fn = prop
                n_b = min(128, n_a) if r_idx == 0 and n_a >= 96 else n_a
                xr = sfn(rng.random((n_b, d + 3)))
            r_props.append((n_b, lq_fn))
            pts, r_offs = [], []
            for vec in xr:
                ll1, lp, _, cth, _ = self._eval_tier1(vec, keep_cache=em is not None)
                if np.isfinite(ll1) and np.isfinite(lp):
                    pts.append((vec, lp + ll1, lp))
                    if cth is not None:
                        hist_c.append(cth)
                    if r_idx == last and use_t0:
                        if np.isfinite(ll0 := self._eval_tier0(vec)[1]):
                            r_offs.append((ll1, ll1 - ll0))
            if r_idx < 0 and not pts:
                pts = [(v, 0.0, 0.0) for v in iv0[: min(n_b, max(8, d + 2))]]
            if pts:
                bx = np.array([p[0] for p in pts], float)
                blp = np.array([(p[1], p[2]) for p in pts], float)
                hx = bx if hx is None else np.vstack([hx, bx])
                hlp2 = blp if hlp2 is None else np.vstack([hlp2, blp])
                l0, tot_n = hlp2[:, 1], sum(nr for nr, _ in r_props)
                ps = [math.log(nr) + (l0 if f is None else f(hx)) for nr, f in r_props]
                hlw = hlp2[:, 0] - (logsumexp(np.stack(ps, 0), 0) - math.log(tot_n))
                lz_est = float(logsumexp(hlw) - math.log(max(tot_n, 1)))
                xw = hx.copy() if m_col is not None else hx
                if m_col is not None:
                    xw[:, m_col] = np.abs(xw[:, m_col])
                ws = (ws := np.exp(hlw - float(np.max(hlw)))) / float(np.sum(ws))
                sh = {j: float(np.angle(ws @ np.exp(1j * xw[:, j]))) for j in box[2]}
                yw = _box_map(xw, box, sh, True)[0]
                mus, chols, wts = _fit_student_em(yw, hlw, self.n_mix, df_s, infl=1.03)
                if r_idx == last:
                    mus, chols = np.r_[mus, mus], np.r_[chols, chols * 1.5]
                    wts = np.r_[0.94 * wts, 0.06 * wts]
                prop = _make_prop(mus, chols, wts, df_s, box, sh, m_col)
                if uc is not None and len(hist_c) == len(hx) >= 8:
                    uc(hx, np.array(hist_c, float), hlw)
                if r_idx in (0, last):
                    self._build_eim(hx, hlw, prop[0])
            if r_idx == last and len(r_offs) >= 16:
                oa = np.array(r_offs, float)
                bulk = oa[oa[:, 0] >= float(np.max(oa[:, 0])) - 8.0, 1]
                if len(bulk) >= 16 and float(np.std(bulk)) < 4.0:
                    off0 = float(np.quantile(bulk, 0.9))
        return prop, lz_est, off0, m_col

    def run(self):
        t0 = time.perf_counter()
        self._n_likelihood_evals = self._n_tier0_evals = 0
        m, d, r_scr = self.model, len(self.sampling_params), self.n_scrambles
        prop, lz_est, off0, m_col = self._run_amis_and_eim()
        (sfn, lpdf), em = prop, getattr(m, "extrinsic_marg", None)
        m_exp = max(4, math.ceil(math.log2(max(1.0, self.n_prod_samples / r_scr))))
        n_per, d_sb = 1 << m_exp, d + 2 + int(m_col is not None)
        n_tot = r_scr * n_per
        vecs, recs = np.empty((n_tot, d), float), [None] * n_tot
        lqs, lls, lps, ljs, lws = (np.full(n_tot, -np.inf) for _ in range(5))
        p_accs, t1 = np.ones(n_tot, float), self._eval_tier1
        recon = bool(em and getattr(m, "mode_decomposition", 0))

        def _eval_p(k):
            lls[k], lps[k], ljs[k], _, recs[k] = t1(vecs[k], False, recon)
            if np.isfinite(lls[k] + lps[k]):
                lws[k] = lps[k] + lls[k] - lqs[k] - math.log(p_accs[k])

        for r_idx in range(r_scr):
            sl = slice(r_idx * n_per, (r_idx + 1) * n_per)
            sb = qmc.Sobol(d_sb, scramble=True, seed=self.seed + 1000 + r_idx)
            vecs[sl] = sfn(sb.random_base2(m_exp))
            lqs[sl] = lpdf(vecs[sl])
            for k in range(sl.start, sl.stop):
                if off0 is not None:
                    lp0, ll0 = self._eval_tier0(vecs[k])
                    if not np.isfinite(lp0):
                        continue
                    if np.isfinite(ll0):
                        dl = lp0 + ll0 + off0 - lqs[k] - lz_est + self.rr_margin
                        p_accs[k] = 1.0 if dl >= 0 else max(self.rr_eps0, math.exp(dl))
                        if self._rng.random() >= p_accs[k]:
                            continue
                _eval_p(k)
        lz, lze = _scramble_logz(lws, r_scr, n_per)
        fb, mode = False, self.exact_verify_mode
        if getattr(m, "_eim_active", False) and mode != "none":
            do_a, ok_w = mode == "mode_a", np.nonzero(np.isfinite(lws))[0]
            if not do_a and len(ok_w):
                w_ok = np.exp(lws[ok_w] - float(np.max(lws[ok_w])))
                n_aud = min(len(ok_w), max(50, self.exact_verify_audit_samples))
                cdf = np.cumsum(w_ok / float(np.sum(w_ok)))
                u = (self._rng.random() + np.arange(n_aud)) / n_aud
                dls = []
                try:
                    for i in ok_w[np.clip(np.searchsorted(cdf, u), 0, len(ok_w) - 1)]:
                        rs = em._rng.bit_generator.state if em else None
                        m._eim_active = False
                        ll_ex = t1(vecs[i])[0]
                        if em:
                            em._rng.bit_generator.state = rs
                        m._eim_active = True
                        ll_im = t1(vecs[i])[0] if em else lls[i]
                        if np.isfinite(ll_ex + ll_im):
                            dls.append(ll_ex - ll_im)
                finally:
                    m._eim_active = True
                if dls:
                    wa = np.exp((dl_a := np.asarray(dls, float)) - max(dls))
                    bad_k = _pareto_k(wa) > 0.7 and float(np.ptp(dl_a)) > 0.5
                    q98 = float(np.quantile(np.abs(dl_a), 0.98))
                    if bad_k or _ess(wa) < 0.25 * len(wa) or q98 > 1.0:
                        fb = do_a = True
                    else:
                        lz += float(logsumexp(dl_a) - math.log(len(dl_a)))
            if do_a:
                m.clear_eim_roq()
                for i in ok_w:
                    _eval_p(i)
                lz, lze = _scramble_logz(lws, r_scr, n_per)
        wn = []
        self.log_evidence, self.log_evidence_err = float(lz), float(lze)
        self._samples = {"logwt": np.empty(0), "loglikelihood": np.empty(0)}
        if len(idx := np.nonzero(np.isfinite(lws))[0]):
            wn = np.exp(lws[idx] - float(np.max(lws[idx])))
            samp = {p: vecs[idx, j] for j, p in enumerate(self.sampling_params)}
            samp["logwt"] = lws[idx] - float(logsumexp(lws[idx])) + lz
            samp.update(loglikelihood=lls[idx], logprior=lps[idx], logjacobian=ljs[idx])
            if m.sampling_transforms is not None:
                samp.update(m.sampling_transforms.apply(dict(samp), inverse=True))
            for k in recs[idx[0]] if recon and recs[idx[0]] else ():
                samp.setdefault(k, np.array([recs[i][k] for i in idx], float))
            self._samples = samp
        t_r, t_m = time.perf_counter() - t0, float(getattr(m, "_setup_time_s", 0.0))
        ew, pw = (_ess(wn) if len(wn) else 0.0), (_pareto_k(wn) if len(wn) else 0.0)
        self._telemetry = t = dict(ess=ew, pareto_k=pw, exact_verify_mode=mode)
        t.update(n_likelihood_evals=int(self._n_likelihood_evals), wall_time_s=t_r)
        t.update(n_tier0_evals=int(self._n_tier0_evals), wall_model_setup_s=t_m)
        t.update(wall_sampling_s=t_m + t_r, fallback_to_mode_a=bool(fb))

    def write_results(self, filename, write_rs=False):
        with self.io(filename, "a") as fp:
            if write_rs:
                fp.write_random_state()
            fp.write_raw_samples(self._samples)
            fp.write_logevidence(float(self.log_evidence), float(self.log_evidence_err))
            fp.attrs.update(self._telemetry)

    def finalize(self):
        for fn in filter(None, (self.checkpoint_file, self.backup_file)):
            self.write_results(fn, write_rs=True)

    checkpoint = finalize

    def resume_from_checkpoint(self):
        logging.getLogger(__name__).info("GamesNextSampler starting fresh.")
