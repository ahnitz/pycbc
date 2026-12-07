# Copyright (C) 2026  Alex Nitz
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation; either version 3 of the License, or (at your
# option) any later version.
"""Next-Gen GAMES sampler (matchedfilter + AMIS/RR + EIM-ROQ + Sobol RQMC)."""

import json
import logging
import math
import time

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
from scipy.special import gammaln, gammaincinv, logsumexp, ndtri
from scipy.stats import qmc

from pycbc.filter.matchedfilter import hierarchical_bank_scan
from pycbc.inference.io.dynesty import DynestyFile
from pycbc.inference.models.tools import str_to_bool
from pycbc.transforms import apply_transforms
from pycbc.waveform import FailedWaveformError, get_fd_waveform_sequence

from .base import BaseSampler, setup_output


def _ess(w):
    return float((np.sum(w) ** 2) / max(float(np.sum(w * w)), 1e-30))


def _pareto_k(weights):
    """Empirical right-tail GPD Pareto-k diagnostic (PWM estimator)."""
    w = np.sort((w := np.asarray(weights, float))[np.isfinite(w) & (w > 0.0)])
    m = min(w.size - 1, max(20, w.size // 5, math.ceil(3 * math.sqrt(w.size))))
    if w.size < 10 or m < 5 or (a0 := float(np.mean(x := w[-m:] - w[-m - 1]))) <= 0:
        return 0.0
    d = a0 - 2.0 * float(np.mean(x * (1.0 - (np.arange(m, dtype=float) + 0.5) / m)))
    return 1.5 if d <= 1e-30 else float(min(1.5, max(-1.0, 2.0 - a0 / d)))


def _t_logpdf_parts(x, mus, chols, weights, nu):
    """Per-component log-densities (N, K), Mahalanobis^2 (N, K), and logq (N,)."""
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


def _safe_chol(cov, reg=1e-6):
    """Compute SPD Cholesky factor with minimal adaptive diagonal jitter."""
    d, c = cov.shape[0], 0.5 * (cov + cov.T)
    eye, jit = np.eye(d), reg * max(1.0, float(np.max(np.diag(c))))
    for _ in range(8):
        try:
            return np.linalg.cholesky(c + jit * eye)
        except np.linalg.LinAlgError:
            jit *= 10.0
    return np.sqrt(np.maximum(np.diag(c), reg)) * eye


def _fit_student_em(x, logw, k_mix=6, nu=3.0, n_iter=10, reg=1e-6):
    """Fit a weighted K-component multivariate Student-t mixture via EM."""
    d, ok = x.shape[1], np.isfinite(logw) & np.all(np.isfinite(x), axis=1)
    if int(np.sum(ok)) < max(4, d + 1):
        return np.zeros((1, d)), np.eye(d)[None], np.array([1.0])
    xk, lw0 = x[ok], logw[ok] - float(np.max(logw[ok]))
    if _ess(np.exp(lw0)) < min(float(len(lw0)) * 0.5, max(16.0, 4.0 * d)):
        top = np.argsort(lw0)[-min(len(lw0), max(48, 8 * d)) :]
        xk, lw0 = xk[top], lw0[top] - float(np.max(lw0[top]))
    te, alpha = min(float(len(lw0)) * 0.5, max(16.0, 4.0 * d)), 1.0
    while alpha > 0.10 and _ess(np.exp(alpha * lw0)) < te:
        alpha = max(0.10, alpha * 0.6)
    w = (w := np.exp(alpha * lw0)) / float(np.sum(w))
    k = min(int(k_mix), max(1, xk.shape[0] // max(4, d + 2)))
    ch, xsn = [int(np.argmax(w))], xk / np.maximum(np.std(xk, 0), 1e-4)[None]
    while len(ch) < k:
        d2 = ((xsn[:, None] - xsn[ch][None]) ** 2).sum(2)
        ch.append(int(np.argmax(np.min(d2, 1) * w)))
    mus, dx0 = xk[ch].copy(), xk - (w @ xk)[None]
    cov_g = ((dx0 * w[:, None]).T @ dx0) + reg * np.eye(d)
    chols = np.broadcast_to(_safe_chol(0.25 * cov_g, reg), (k, d, d)).copy()
    weights = np.full(k, 1.0 / k)
    for _ in range(n_iter):
        lp, m2, lq = _t_logpdf_parts(xk, mus, chols, weights, nu)
        gw = w[:, None] * np.exp(lp - lq[:, None])
        pi_n = np.sum(gw, 0)
        keep = (pi_n > 1e-3) & ((pi_n**2) / np.maximum((gw * gw).sum(0), 1e-30) >= 1.1)
        keep = keep if np.any(keep) else (pi_n == np.max(pi_n))
        weights = pi_n[keep] / float(np.sum(pi_n[keep]))
        gwu = (gw := gw[:, keep]) * ((nu + d) / (nu + m2))[:, keep]
        mus = (gwu.T @ xk) / np.maximum(np.sum(gwu, 0), 1e-300)[:, None]
        chols = np.empty((len(weights), d, d), float)
        for j in range(len(weights)):
            dz = xk - mus[j][None]
            cj = ((dz * gwu[:, j : j + 1]).T @ dz) / max(float(gw[:, j].sum()), 1e-300)
            chols[j] = _safe_chol(cj + 0.01 * cov_g, reg)
    return mus, chols * 1.20, weights


def _sample_t_mix(mus, chols, weights, nu, u_mat):
    """Exact inverse-CDF sampling from Student-t mixture given U(0,1)^(N, d+2)."""
    n, d, cdf = u_mat.shape[0], mus.shape[1], np.cumsum(weights)
    cdf[-1] = 1.0
    comp = np.clip(np.searchsorted(cdf, u_mat[:, 0]), 0, len(weights) - 1)
    uc = np.clip(u_mat[:, 1], 1e-12, 1.0 - 1e-12)
    rad = np.sqrt(nu / np.maximum(2.0 * gammaincinv(0.5 * nu, uc), 1e-30))
    z, out = ndtri(np.clip(u_mat[:, 2:], 1e-12, 1.0 - 1e-12)), np.empty((n, d), float)
    for j in range(len(weights)):
        if np.any(m := comp == j):
            out[m] = mus[j][None] + rad[m, None] * (z[m] @ chols[j].T)
    return out


def _scramble_logz(lws, r_scr, n_per):
    """Compute combined logZ and empirical Sobol scramble SE."""
    lrs = np.full(r_scr, -np.inf)
    for j, r in enumerate(lws.reshape(r_scr, n_per)):
        if np.any(m := np.isfinite(r)):
            lrs[j] = float(logsumexp(r[m]) - math.log(n_per))
    if not np.any(ok := np.isfinite(lrs)):
        return -np.inf, 0.0
    lz = float(logsumexp(lrs[ok]) - math.log(r_scr))
    s = np.std(np.exp(lrs - lz), ddof=1) if int(np.sum(ok)) > 1 else 0.0
    return lz, float(s / math.sqrt(r_scr))


class GamesNextSampler(BaseSampler):
    """Next-Gen GAMES importance sampler (AMIS + RR + EIM-ROQ + Sobol RQMC)."""

    name, _io = "games_next", DynestyFile
    _SPECS = json.loads(
        '{"nlive":256,"n_amis_rounds":4,"n_amis_samples":256,"n_prod_samples":2048,'
        '"n_scrambles":8,"df_student":3.0,"n_mix":6,"russian_roulette":true,"rr_margin":'
        '4.0,"rr_eps0":0.05,"use_matchedfilter_scan":true,"use_eim_roq":true,'
        '"max_rank":36,"exact_verify_mode":"mode_b","exact_verify_audit_samples":200,"seed":0}'
    )

    def __init__(self, model, **kwargs):
        super().__init__(model)
        if bad := set(kwargs) - set(self._SPECS):
            raise TypeError(f"Unexpected arguments: {sorted(bad)!r}")
        for k, dflt in self._SPECS.items():
            fn = str_to_bool if isinstance(dflt, bool) else type(dflt)
            setattr(self, k, fn(kwargs.get(k, dflt)))
        if self.exact_verify_mode not in ("none", "mode_a", "mode_b"):
            raise ValueError(f"Invalid exact_verify_mode: {self.exact_verify_mode!r}")
        self._rng = np.random.default_rng(self.seed)
        self._samples, self._telemetry = {}, {}
        self.log_evidence, self.log_evidence_err = -np.inf, np.nan
        self._n_likelihood_evals = self._n_tier0_evals = 0

    io, samples = property(lambda s: s._io), property(lambda s: s._samples)
    model_stats = property(lambda self: {})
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
        m = self.model
        m.update(**self._to_dict(vec))
        logp, logj = float(m.logprior), float(m.logjacobian)
        if not np.isfinite(logp):
            return -np.inf, logp, logj, None, None
        m._current_z_int, prev = vec, getattr(m, "_keep_rqmc_cache", False)
        m._keep_rqmc_cache = bool(keep_cache or reconstruct)
        cth = None
        try:
            logl = float(m.loglikelihood)
            self._n_likelihood_evals += 1
            if not np.isfinite(logl):
                return -np.inf, logp, logj, None, None
            c = getattr(m, "_last_rqmc_cache", None)
            if c is not None and np.any(ok := np.isfinite(lw := c.logl_sky + c.log_w5)):
                w = np.where(ok, np.exp(np.where(ok, lw - float(np.max(lw[ok])), 0)), 0)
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
        if not np.isfinite(logp := float(m.logprior)):
            return -np.inf, -np.inf
        try:
            self._n_tier0_evals += 1
            return logp, float(m.eval_tier0_loglr(self._wf_params()))
        except FailedWaveformError:
            return logp, -np.inf

    def _rr_accept(self, vec, lq, lz_est, off0):
        logp, ll0 = self._eval_tier0(vec)
        if not np.isfinite(logp):
            return False, 1.0
        if not np.isfinite(ll0):
            return True, 1.0
        dl = (logp + ll0 + off0 - lq) - (lz_est - self.rr_margin)
        pa = 1.0 if dl >= 0 else max(self.rr_eps0, math.exp(dl))
        return self._rng.random() < pa, pa

    def _matchedfilter_seeds(self, init_vecs):
        m = self.model
        md = self.use_matchedfilter_scan and getattr(m, "mode_decomposition", False)
        if not (md and all(hasattr(m, a) for a in ("data", "psds", "fid_params"))):
            return self._to_sp([])
        d0 = next(iter(m.data.values()))
        if (n_f := len(d0)) > 16384:
            return self._to_sp([])
        k_lo, k_hi = max(1, min(m.kmin.values())), min(n_f - 1, max(m.kmax.values()))
        df, em = float(d0.delta_f), getattr(m, "extrinsic_marg", None)
        f_sp = np.arange(k_lo, k_hi + 1, dtype=float) * df
        tc_b = (em.tc_min, em.tc_max) if em is not None else (-0.15, 0.15)
        cand_ps, spectra = [], []
        for vec in init_vecs[: min(16, len(init_vecs))]:
            m.update(**self._to_dict(vec))
            p = dict(m.static_params, **self._wf_params())
            p.update(approximant=m.approximant, inclination=0.0, coa_phase=0.0)
            p.setdefault("distance", getattr(m, "reference_distance", 1.0))
            try:
                hp = get_fd_waveform_sequence(sample_points=f_sp, **p)[0]
                arr, h = np.zeros(n_f, complex), np.asarray(hp, complex)
                arr[k_lo : k_hi + 1] = np.where(np.isfinite(h), h, 0.0)
                if np.any(arr != 0.0):
                    cand_ps.append(dict(m.current_params))
                    spectra.append(arr)
            except Exception:  # noqa: BLE001
                continue
        if not spectra:
            return self._to_sp([])
        tmpls, fl, fh = (cand_ps, np.stack(spectra, 0)), k_lo * df, k_hi * df
        scan = hierarchical_bank_scan(m.data, m.psds, tmpls, fl, fh, tc_b, k_seeds=8)
        return self._to_sp(scan["seeds"])

    def _to_sp(self, ps):
        tr, sp = self.model.sampling_transforms, self.sampling_params
        ds = [tr.apply(dict(p), False) if tr else p for p in ps]
        ok = [d for d in ds if all(np.isfinite(d.get(k, np.nan)) for k in sp)]
        out = [[float(d[k]) for k in sp] for d in ok]
        return np.array(out, float) if out else np.empty((0, len(sp)), float)

    def _run_amis_and_eim(self):
        """Run Round-0 + Student-t AMIS rounds, conditional cos(theta_jn), and EIM."""
        sp, m, n_a = self.sampling_params, self.model, self.n_amis_samples
        d, df_s, cat, to_d = len(sp), self.df_student, np.concatenate, self._to_dict
        em = getattr(m, "extrinsic_marg", None)
        uc, t0f = getattr(em, "update_conditional_proposal", None), self._eval_tier0
        p_fa = m.prior_rvs(size=max(n_a, 64))
        iv = np.column_stack([np.asarray(p_fa[p], float) for p in sp])
        rng, m_col = self._rng, None
        for tr in getattr(m.sampling_transforms, "sampling_transforms", ()):
            if getattr(tr, "mirror", False) and tr._outputs[1] in sp:
                m_col = sp.index(tr._outputs[1])
                iv[:, m_col] *= rng.choice((-1.0, 1.0), len(iv))
        sc = np.maximum(np.subtract(*np.percentile(iv, [75, 25], 0)), 1e-4)

        def _cld(c, frs, n):
            a = np.vstack([c[None] + rng.normal(0.0, f, (n, d)) * sc for f in frs])
            if m_col is not None:
                a[:, m_col] *= rng.choice((-1.0, 1.0), len(a))
            return np.vstack([c[None], a])

        seeds, nc = self._matchedfilter_seeds(iv), max(1, min(6, n_a // 12))
        if getattr(m, "fid_params", None) and len(fv := self._to_sp([m.fid_params])):
            seeds = np.vstack([_cld(fv[0], (0.005, 0.02, 0.05), nc), seeds])
        init_v = np.vstack([seeds[: max(4, n_a // 2)], iv])[:n_a]
        if hasattr(m, "eval_tier0_loglr"):
            s0s = [sum(t0f(v)) for v in init_v[: min(len(init_v), 64)]]
            if np.any(ok0 := np.isfinite(s0s)):
                x0 = init_v[int(np.argmax(np.where(ok0, s0s, -np.inf)))]

                def _neg(v):
                    return -s if np.isfinite(s := sum(t0f(v))) else 1e300

                r = minimize(_neg, x0, method="Nelder-Mead", options={"maxfev": 60})
                if np.all(np.isfinite(r.x)) and r.fun < 1e299:
                    mc = _cld(r.x, (0.005,), max(2, min(6, n_a // 8)))
                    init_v = np.vstack([mc, init_v])[:n_a]
        use_t0 = hasattr(m, "eval_tier0_loglr") and self.russian_roulette
        hx = hlp2 = mus = chols = weights = off0 = None
        r_props, hist_c, offs, lz_est = [], [], [], 0.0
        for r_idx in range(-1, self.n_amis_rounds):
            if r_idx < 0:
                xr, lqr, n_b = init_v, None, len(init_v)
                r_props.append((n_b, None))
            else:
                mr, cr, wr = mus, chols, weights
                if r_idx < self.n_amis_rounds - 1 and len(hx) > d + 2:
                    cg = _safe_chol(np.atleast_2d(np.cov(hx, rowvar=False)), 1e-4)
                    mr = np.vstack([mus, np.mean(hx, 0)[None]])
                    cr, wr = cat([chols, cg[None]]), cat([0.94 * weights, [0.06]])
                r_props.append((n_a, (mr, cr, wr)))
                xr = _sample_t_mix(mr, cr, wr, df_s, rng.random((n_a, d + 2)))
                _, _, lqr = _t_logpdf_parts(xr, mr, cr, wr, df_s)
                n_b = n_a
            b_rows, blw = [], []
            for i, vec in enumerate(xr):
                p_acc, lq = 1.0, (None if lqr is None else float(lqr[i]))
                if r_idx >= 0 and use_t0 and off0 is not None:
                    ok_rr, p_acc = self._rr_accept(vec, lq, lz_est, off0)
                    if not ok_rr:
                        continue
                ll1, lp, _, cth, _ = self._eval_tier1(vec, keep_cache=em is not None)
                if np.isfinite(ll1) and np.isfinite(lp):
                    lpi_l = lp + ll1 - math.log(p_acc)
                    b_rows.append((vec, lpi_l, lp))
                    lw_i = ll1 if lq is None else (lpi_l - lq)
                    blw.append(lw_i)
                    if cth is not None:
                        hist_c.append((vec, cth, lw_i))
                    if r_idx < 0 and use_t0 and np.isfinite(ll0 := t0f(vec)[1]):
                        offs.append((ll1, ll1 - ll0))
            if r_idx < 0 and not b_rows:
                b_rows = [(v, 0.0, 0.0) for v in init_v[: min(n_b, max(8, d + 2))]]
            if r_idx < 0 and offs:
                oa = np.array(offs, float)
                ok_o = oa[:, 0] >= float(np.max(oa[:, 0])) - 12.0
                off0 = float(np.quantile(oa[ok_o, 1], 0.9))
            if b_rows:
                bx = np.array([r[0] for r in b_rows], float)
                blp = np.array([r[1:] for r in b_rows], float)
                hx = bx if hx is None else np.vstack([hx, bx])
                hlp2 = blp if hlp2 is None else np.vstack([hlp2, blp])
                pts = [math.log(r_props[0][0]) + hlp2[:, 1]]
                for nr, pr in r_props[1:]:
                    pts.append(math.log(nr) + _t_logpdf_parts(hx, *pr, df_s)[2])
                ns = math.log(sum(nr for nr, _ in r_props))
                hlw = hlp2[:, 0] - (logsumexp(np.stack(pts, 0), 0) - ns)
                lsrc = hlw if r_idx < 0 else blw
                lz_est = float(logsumexp(lsrc) - math.log(max(n_b, 1)))
                mus, chols, weights = _fit_student_em(hx, hlw, self.n_mix, df_s)
                if uc is not None and len(hist_c) >= 8:
                    uc(*map(np.array, zip(*hist_c, strict=True)))
        if self.use_eim_roq and getattr(m, "mode_decomposition", False):
            hi = np.argsort(hlw)[::-1]
            band = hi[hlw[hi] >= float(hlw[hi[0]]) - 10.0]
            band = hi[: min(40, len(hi))] if len(band) < min(12, len(hi)) else band
            if len(band) > 40:
                idx = np.linspace(0, len(band) - 11, 30, dtype=int)
                band = cat([band[:10], band[10:][idx]])
            cal = [(m.update(**to_d(hx[i])), dict(self._wf_params()))[1] for i in band]
            m.build_eim_roq(cal, max_rank=self.max_rank)
        return mus, chols, weights, lz_est, off0

    def run(self):
        t0 = time.perf_counter()
        self._n_likelihood_evals = self._n_tier0_evals = 0
        m, d, r_scr = self.model, len(self.sampling_params), self.n_scrambles
        mus, chols, weights, lz_est, off0 = self._run_amis_and_eim()
        m_exp = max(4, math.ceil(math.log2(max(1.0, self.n_prod_samples / r_scr))))
        n_per, n_tot, df_s = 1 << m_exp, r_scr * (1 << m_exp), self.df_student
        vecs, recs = np.empty((n_tot, d), float), [None] * n_tot
        lqs, lls, lps, ljs, lws = (np.full(n_tot, -np.inf) for _ in range(5))
        p_accs = np.ones(n_tot, float)
        use_t0 = hasattr(m, "eval_tier0_loglr") and self.russian_roulette
        has_md = getattr(m, "mode_decomposition", False)
        recon = bool(has_md and getattr(m, "marginalize_extrinsic_rqmc", False))

        def _eval_p(k, rc=recon):
            ll, lp, lj, _, recs[k] = self._eval_tier1(vecs[k], reconstruct=rc)
            lls[k], lps[k], ljs[k] = ll, lp, lj
            ok_v = np.isfinite(ll + lp)
            lws[k] = lp + ll - lqs[k] - math.log(p_accs[k]) if ok_v else -np.inf

        for r_idx in range(r_scr):
            sl = slice(r_idx * n_per, (r_idx + 1) * n_per)
            sb = qmc.Sobol(d + 2, scramble=True, seed=self.seed + 1000 + r_idx)
            vecs[sl] = _sample_t_mix(mus, chols, weights, df_s, sb.random_base2(m_exp))
            _, _, lqs[sl] = _t_logpdf_parts(vecs[sl], mus, chols, weights, df_s)
            for k in range(r_idx * n_per, (r_idx + 1) * n_per):
                if use_t0 and off0 is not None:
                    ok_rr, p_accs[k] = self._rr_accept(vecs[k], lqs[k], lz_est, off0)
                    if not ok_rr:
                        continue
                _eval_p(k)
        lz, lze = _scramble_logz(lws, r_scr, n_per)
        fb, mode = False, self.exact_verify_mode
        if getattr(m, "_eim_active", False) and mode != "none":
            do_a, ok_w = mode == "mode_a", np.nonzero(np.isfinite(lws))[0]
            if not do_a and len(ok_w):
                if cb := getattr(m, "_eim_cal_bounds", None):
                    ok_e = []
                    for i in ok_w:
                        m.update(**self._to_dict(vecs[i]))
                        wf = self._wf_params()
                        if all(cb[k][0] <= wf[k] <= cb[k][1] for k in cb if k in wf):
                            ok_e.append(i)
                    ok_w = np.asarray(ok_e, int) if ok_e else ok_w
                w_ok = np.exp(lws[ok_w] - float(np.max(lws[ok_w])))
                n_aud = min(len(ok_w), max(50, self.exact_verify_audit_samples))
                cdf = np.cumsum(w_ok / float(np.sum(w_ok)))
                u = (self._rng.random() + np.arange(n_aud)) / n_aud
                em, dls = getattr(m, "extrinsic_marg", None), []
                try:
                    for i in ok_w[np.clip(np.searchsorted(cdf, u), 0, len(ok_w) - 1)]:
                        rs = None if em is None else em._rng.bit_generator.state
                        m._eim_active = False
                        ll_ex = self._eval_tier1(vecs[i])[0]
                        if em is not None:
                            em._rng.bit_generator.state = rs
                        m._eim_active = True
                        ll_im = lls[i] if rs is None else self._eval_tier1(vecs[i])[0]
                        if np.isfinite(ll_ex) and np.isfinite(ll_im):
                            dls.append(ll_ex - ll_im)
                finally:
                    m._eim_active = True
                if dls:
                    wa = np.exp((dl_a := np.asarray(dls, float)) - max(dls))
                    bad = _pareto_k(wa) > 0.7 or _ess(wa) < 0.25 * len(wa)
                    if bad or float(np.max(np.abs(dl_a))) > 1.0:
                        fb = do_a = True
                    else:
                        lz += float(logsumexp(dl_a) - math.log(len(dl_a)))
            if do_a:
                m.clear_eim_roq()
                for i in ok_w:
                    _eval_p(i)
                lz, lze = _scramble_logz(lws, r_scr, n_per)
        ok_w = np.isfinite(lws)
        wn = np.exp(lws[ok_w] - float(np.max(lws[ok_w]))) if np.any(ok_w) else []
        self.log_evidence, self.log_evidence_err = float(lz), float(lze)
        self._samples = {"logwt": np.empty(0), "loglikelihood": np.empty(0)}
        if np.any(ok := ok_w & np.isfinite(lls) & np.isfinite(lps)):
            idx = np.nonzero(ok)[0]
            samp = {p: vecs[idx, j] for j, p in enumerate(self.sampling_params)}
            samp["logwt"] = lws[idx] - float(logsumexp(lws[idx])) + lz
            samp.update(loglikelihood=lls[idx], logprior=lps[idx], logjacobian=ljs[idx])
            if m.sampling_transforms is not None:
                samp.update(m.sampling_transforms.apply(dict(samp), inverse=True))
            if all(recs[i] is not None for i in idx):
                for k in recs[idx[0]]:
                    samp.setdefault(k, np.array([recs[i][k] for i in idx], float))
            self._samples = samp
        t_run = float(time.perf_counter() - t0)
        t_mod = float(getattr(m, "_setup_time_s", 0.0))
        ks = "ess pareto_k n_likelihood_evals n_tier0_evals exact_verify_mode "
        ks += "wall_model_setup_s wall_time_s wall_sampling_s fallback_to_mode_a"
        v0 = (_ess(wn) if len(wn) else 0.0, _pareto_k(wn) if len(wn) else 0.0)
        v1 = (int(self._n_likelihood_evals), int(self._n_tier0_evals), mode)
        v2 = (t_mod, t_run, t_mod + t_run, bool(fb))
        self._telemetry = dict(zip(ks.split(), (*v0, *v1, *v2), strict=True))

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
