# Copyright (C) 2026  Alex Nitz
"""Next-Gen GAMES sampler (OverlapDAG + Unbend + 3D/7D Extrinsic RQMC)."""

import json
import logging
import math
import time

import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import gammaincinv, gammaln, logsumexp, ndtri
from scipy.stats import qmc

from pycbc.inference.io import overlap_dag as odag
from pycbc.inference.io.dynesty import DynestyFile
from pycbc.inference.models.tools import str_to_bool
from pycbc.transforms import apply_transforms
from pycbc.waveform import FailedWaveformError

from .base import BaseSampler, setup_output


def _ess(w):
    return float(np.sum(w) ** 2 / max(float(np.sum(w * w)), 1e-30))


def _sob(d, n, sd):
    u = qmc.Sobol(d, scramble=True, seed=int(sd)).random(n)
    return np.clip(u, 1e-8, 1.0 - 1e-8)


def _pareto_k(weights):
    w = np.sort((wa := np.asarray(weights, float))[np.isfinite(wa) & (wa > 0)])
    m = min(w.size - 1, max(20, w.size // 5, math.ceil(3 * math.sqrt(w.size))))
    if w.size < 10 or m < 5 or (a0 := float(np.mean(x := w[-m:] - w[-m - 1]))) <= 0:
        return 0.0
    d = a0 - 2.0 * float(np.mean(x * (1.0 - (np.arange(m) + 0.5) / m)))
    return 1.5 if d <= 1e-30 else float(min(1.5, max(-1.0, 2.0 - a0 / d)))


def _t_logpdf(x, mus, chols, weights, nu):
    d, lp = x.shape[1], np.empty((len(x), len(weights)))
    m2, lw = np.empty_like(lp), np.log(np.maximum(weights, 1e-300))
    c0 = gammaln(0.5 * (nu + d)) - gammaln(0.5 * nu) - 0.5 * d * math.log(nu * math.pi)
    for j in range(len(weights)):
        y = solve_triangular(chols[j], (x - mus[j]).T, lower=True, check_finite=False)
        q2 = m2[:, j] = np.sum(y * y, 0)
        ld = float(np.log(np.maximum(np.diag(chols[j]), 1e-300)).sum())
        lp[:, j] = lw[j] + c0 - ld - 0.5 * (nu + d) * np.log1p(q2 / nu)
    return lp, m2, logsumexp(lp, axis=1)


def _safe_chol(cov, reg=1e-4):
    c = 0.5 * (cov + cov.T)
    s, eye = np.sqrt(np.maximum(np.diag(c), 1e-16)), np.eye(c.shape[0])
    r = c / np.outer(s, s)
    for p in range(8):
        try:
            return s[:, None] * np.linalg.cholesky(r + (reg * 10**p) * eye)
        except np.linalg.LinAlgError:
            pass
    return s * eye


def _fit_student_em(x, logw, k_mix=6, nu=6.0, n_iter=12, reg=1e-4, infl=1.03):
    d, ok = x.shape[1], np.isfinite(logw) & np.all(np.isfinite(x), 1)
    if int(np.sum(ok)) < max(4, d + 1):
        return np.zeros((1, d)), np.eye(d)[None], np.array([1.0])
    xk, lw0 = x[ok], logw[ok] - float(np.max(logw[ok]))
    te, alpha = min(0.45 * len(lw0), max(24.0, 4.5 * d)), 1.0
    while _ess(w := np.exp(alpha * lw0)) < te and alpha > 1e-4:
        alpha = max(1e-4, alpha * 0.65)
    w /= float(np.sum(w))
    k = min(int(k_mix), max(1, int(_ess(w) // max(12.0, 3.0 * d))))
    ch, xsn = [int(np.argmax(w))], xk / np.maximum(np.std(xk, 0), 1e-5)
    while len(ch) < k:
        ch.append(int(np.argmax(((xsn[:, None] - xsn[ch]) ** 2).sum(2).min(1) * w)))
    mus, dx0 = xk[ch].copy(), xk - w @ xk
    c0 = _safe_chol(0.4 * ((dx0 * w[:, None]).T @ dx0), reg)
    chols, weights = np.broadcast_to(c0, (k, d, d)).copy(), np.full(k, 1.0 / k)
    for _ in range(n_iter):
        lp, m2, lq = _t_logpdf(xk, mus, chols, weights, nu)
        gw = w[:, None] * np.exp(lp - lq[:, None])
        pi_n, g2 = gw.sum(0), np.maximum((gw * gw).sum(0), 1e-30)
        kp = (pi_n > 1e-3) & ((pi_n**2) / g2 >= max(12.0, 3.0 * d))
        kp = kp if np.any(kp) else (pi_n == np.max(pi_n))
        weights, gw = pi_n[kp] / float(np.sum(pi_n[kp])), gw[:, kp]
        gwu = gw * ((nu + d) / (nu + m2[:, kp]))
        mus = (gwu.T @ xk) / np.maximum(gwu.sum(0), 1e-300)[:, None]
        for j in range(len(weights)):
            dz, sw = xk - mus[j], max(float(gw[:, j].sum()), 1e-300)
            chols[j] = _safe_chol(((dz * gwu[:, j : j + 1]).T @ dz) / sw, reg)
        chols = chols[: len(weights)]
    return mus, chols * infl, weights


def _sample_t_mix(mus, chols, weights, nu, u_mat):
    cdf = np.cumsum(weights)
    cdf[-1] = 1.0
    comp = np.clip(np.searchsorted(cdf, u_mat[:, 0]), 0, len(weights) - 1)
    gu = np.clip(u_mat[:, 1], 1e-12, 1.0 - 1e-12)
    rad = np.sqrt(nu / np.maximum(2.0 * gammaincinv(0.5 * nu, gu), 1e-30))
    z = ndtri(np.clip(u_mat[:, 2:], 1e-12, 1.0 - 1e-12))
    out = np.empty((len(u_mat), mus.shape[1]))
    for j in range(len(weights)):
        if np.any(m := comp == j):
            out[m] = mus[j] + rad[m, None] * (z[m] @ chols[j].T)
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
    out, ld = arr.copy(), (np.zeros(len(arr)) if fwd else None)
    for j in np.nonzero(np.isfinite(lo) & np.isfinite(hi))[0]:
        sp, xj = hi[j] - lo[j], arr[:, j]
        if fwd:
            v = (xj - sh[j] + np.pi) % (2 * np.pi) if j in phis else xj
            u = np.clip((v - lo[j]) / sp, 1e-8, 1.0 - 1e-8)
            out[:, j], ld = np.log(u / (1 - u)), ld - np.log(sp * u * (1 - u))
        else:
            v = lo[j] + sp / (1.0 + np.exp(-np.clip(xj, -25.0, 25.0)))
            out[:, j] = (v + sh[j] - np.pi) % (2 * np.pi) if j in phis else v
    return out, ld


def _make_prop(mus, chols, wts, df_s, box, sh, m_col, unb=None):
    def _ap(x, fwd):
        if unb is None:
            return x, (np.zeros(len(x)) if fwd else None)
        mu, s, coefs = unb
        y = (x - mu) / s if fwd else x.copy()
        for j, b in coefs if fwd else reversed(coefs):
            p = np.column_stack([np.ones(len(y)), y[:, :j], y[:, :j] ** 2])
            y[:, j] += (-1.0 if fwd else 1.0) * (p @ b)
        ld = np.full(len(x), -float(np.sum(np.log(s))))
        return (y, ld) if fwd else (y * s + mu, None)

    def sfn(u):
        y = _sample_t_mix(mus, chols, wts, df_s, u[:, : mus.shape[1] + 2])
        xs = _box_map(_ap(y, False)[0], box, sh, False)[0]
        if m_col is not None:
            xs[:, m_col] *= np.where(u[:, -1] < 0.5, -1.0, 1.0)
        return xs

    def lpdf(x):
        if m_col is not None:
            (xf := x.copy())[:, m_col] = -x[:, m_col]
            x = np.r_[x, xf]
        y, ld = _box_map(x, box, sh, True)
        y, ldu = _ap(y, True)
        lp = _t_logpdf(y, mus, chols, wts, df_s)[2] + ld + ldu
        n = len(lp) // 2
        return lp if m_col is None else np.logaddexp(lp[:n], lp[n:]) - math.log(2)

    return sfn, lpdf


class Extrinsic4DProposal:
    """Factorized vMF(S^2) x Hist(cos theta_JN) x Hist(psi_J) with floor."""

    _DEF = (0.0, 2 * math.pi, -0.5 * math.pi, 0.5 * math.pi, -1.0, 1.0, math.pi)

    def __init__(self, nb=16, eps=0.08, bounds=None):
        self.nb, self.eps, self.bounds = nb, eps, bounds or self._DEF
        self.mus, self.kaps = np.array([[0.0, 0.0, 1.0]]), np.zeros(1)
        self.sw, self.pc, self.pp = np.ones(1), np.full(nb, 1 / nb), np.full(nb, 1 / nb)

    def fit(self, ra, dec, w, cth=None, psi=None):
        w = np.maximum(np.asarray(w, float), 0.0)
        w /= max(float(w.sum()), 1e-30)
        cd, top = np.cos(dec), np.argsort(w)[-min(8, len(w)) :]
        pts = np.column_stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)])[top]
        ws = w[top] / max(float(w[top].sum()), 1e-30)
        r = float(np.linalg.norm((ws[:, None] * pts).sum(0)))
        kap = max(4.0, min(300.0, r * (3 - r * r) / max(1 - r * r, 1e-4)))
        self.mus, self.kaps, self.sw = pts, np.full(len(pts), kap), ws
        if cth is not None and psi is not None:
            nb, ep, (_, _, _, _, clo, chi, polp) = self.nb, self.eps, self.bounds
            for a, b, nm in ((cth, (clo, chi), "pc"), (psi % polp, (0, polp), "pp")):
                h = np.histogram(a, nb, b, weights=w)[0]
                setattr(self, nm, (1 - ep) * h / max(h.sum(), 1e-30) + ep / nb)

    def sample_logratio(self, u5):
        ep, (rlo, rhi, dlo, dhi, clo, chi, polp) = self.eps, self.bounds
        uv = np.clip((u5[:, 0] - ep) / max(1 - ep, 1e-12), 0, 1 - 1e-12)
        c = np.clip(np.searchsorted(np.cumsum(self.sw), uv), 0, len(self.sw) - 1)
        mu, kv = self.mus[c], np.maximum(self.kaps[c], 1e-6)
        phi, u1 = 2 * np.pi * u5[:, 2], np.clip(u5[:, 1], 1e-12, 1 - 1e-12)
        iso = (u5[:, 0] < ep) | (kv < 1e-3)
        cv = 1 + np.log(u1 + (1 - u1) * np.exp(-2 * kv)) / kv
        c0 = np.where(iso, 2 * u5[:, 1] - 1, cv)
        s0 = np.sqrt(np.maximum(0.0, 1.0 - c0 * c0))
        e1 = np.cross(mu, np.eye(3)[(np.abs(mu[:, 0]) > 0.8).astype(int)])
        e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
        rot = np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * np.cross(mu, e1)
        xu = np.c_[s0 * np.cos(phi), s0 * np.sin(phi), c0]
        xyz = np.where(iso[:, None], xu, c0[:, None] * mu + s0[:, None] * rot)
        ra = np.mod(np.arctan2(xyz[:, 1], xyz[:, 0]), 2.0 * np.pi)
        dec = np.arcsin(np.clip(xyz[:, 2], -1.0, 1.0))
        ka = np.maximum(self.kaps, 1e-4)
        l0 = np.log(ka / (2 * np.pi)) - np.log1p(-np.exp(-2 * ka))
        k0 = l0 + self.kaps[None] * ((xyz @ self.mus.T) - 1)
        lk = np.where(self.kaps > 1e-3, k0, -math.log(4 * np.pi))
        lvmf = logsumexp(lk + np.log(np.maximum(self.sw, 1e-30))[None], 1)
        lqs = np.logaddexp(math.log(ep / (4 * np.pi)), math.log(1 - ep) + lvmf)
        nb, res, lhp = self.nb, [], 0.0
        for p, u, lo, sp in (
            (self.pc, u5[:, 3], clo, chi - clo),
            (self.pp, u5[:, 4], 0, polp),
        ):
            cdf = np.cumsum(p)
            b = np.clip(np.searchsorted(cdf, u), 0, nb - 1)
            v = lo + sp * (b + (u - (cdf[b] - p[b])) / np.maximum(p[b], 1e-30)) / nb
            res.append(np.clip(v, lo, lo + sp))
            lhp = lhp + np.log(nb * p[b])
        vol = max(rhi - rlo, 1e-30) * max(math.sin(dhi) - math.sin(dlo), 1e-30)
        ok = (ra >= rlo) & (ra <= rhi) & (dec >= dlo) & (dec <= dhi)
        lr = np.where(ok, -math.log(vol) - lqs - lhp, -np.inf)
        return ra, dec, res[0], res[1], lr


class GamesNextSampler(BaseSampler):
    """Next-Gen GAMES sampler (DAG + Unbend + 3D/7D Extrinsic RQMC)."""

    name, io = "games_next", DynestyFile
    _SPECS = json.loads(
        '{"nlive":256,"n_amis_rounds":4,"n_amis_samples":256,"n_prod_samples":2048,'
        '"n_scrambles":8,"df_student":6.0,"n_mix":6,"use_eim_roq":true,'
        '"max_rank":48,"exact_verify_mode":"mode_b","exact_verify_audit_samples":80,'
        '"seed":0,"dag_file":"","dag_cull":true,"loglr_region":20.0,'
        '"dag_neighbor_hops":1,"extrinsic_mode":"auto","k_ext":8,"target_ess":0.25}'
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
        self.log_evidence, self._n_likelihood_evals = -np.inf, 0

    samples, model_stats = property(lambda s: s._samples), property(lambda self: {})
    niterations = property(lambda self: len(self._samples.get("logwt", [])))

    @classmethod
    def from_config(cls, cp, model, output_file=None, nprocesses=1, use_mpi=False):
        s, kw = "sampler", {}
        for k in cls._SPECS:
            for o in (k, k.replace("_", "-")):
                if cp.has_option(s, o):
                    kw[k] = cp.get(s, o)
        for a in ("n-prod", "n_prod"):
            if "n_prod_samples" not in kw and cp.has_option(s, a):
                kw["n_prod_samples"] = cp.get(s, a)
        obj = cls(model, **kw)
        if output_file is not None:
            setup_output(obj, output_file, check_nsamples=False)
        return obj

    def _to_dict(self, vec):
        return dict(zip(self.sampling_params, map(float, vec), strict=True))

    def _eval_point(
        self, vec, ext_p=None, k_ext=8, kc=0, recon=0, u5=None, use_eim=None
    ):
        m, em = self.model, getattr(self.model, "extrinsic_marg", None)
        m.update(**self._to_dict(vec))
        if not np.isfinite(lp := float(m.logprior)):
            return -np.inf, lp, 0.0, None, None
        lj, prev = float(m.logjacobian), getattr(m, "_keep_rqmc_cache", False)
        if ext_p is None:
            m._current_z_int, m._keep_rqmc_cache = vec, bool(kc or recon)
        try:
            self._n_likelihood_evals += 1
            if ext_p is not None:
                eim = getattr(m, "_eim_active", False) if use_eim is None else use_eim
                st = m.prepare_intrinsic(m.current_params, use_eim=eim)
                u5 = _sob(5, k_ext, self._rng.integers(1 << 30)) if u5 is None else u5
                ra, dec, cth, psi, lr = ext_p.sample_logratio(u5)
                res = em.eval_3d_marg(st, ra, dec, cth, psi, return_cache=recon)
                ll3, cache = res if recon else (res, None)
                if not np.any(ok := np.isfinite(lw := lr + ll3)):
                    return -np.inf, lp, lj, None, None
                w = np.exp(np.where(ok, lw - float(np.max(lw[ok])), -np.inf))
                rc = None
                if recon:
                    ir = int(self._rng.choice(len(u5), p=w / w.sum()))
                    rc = em.reconstruct_3d(m.current_params, cache, ir, self._rng)
                return float(logsumexp(lw[ok]) - math.log(len(u5))), lp, lj, _ess(w), rc
            if not np.isfinite(ll := float(m.loglikelihood)):
                return -np.inf, lp, lj, None, None
            c = getattr(m, "_last_rqmc_cache", None) if kc else None
            cth = None
            if c is not None and np.any(ok := np.isfinite(lw := c.logl_sky + c.log_w5)):
                w = np.exp(np.where(ok, lw - float(np.max(lw[ok])), -np.inf))
                cth = float(np.sum(w * c.cos_theta_jn) / max(float(w.sum()), 1e-30))
            return ll, lp, lj, cth, m.reconstruct() if recon else None
        except FailedWaveformError:
            return -np.inf, lp, lj, None, None
        finally:
            if ext_p is None:
                m._keep_rqmc_cache = prev

    def _box_spec(self):
        sp, m = self.sampling_params, self.model
        lo, hi = np.full(len(sp), -np.inf), np.full(len(sp), np.inf)
        phis, m_col = [], None
        s0, s1 = m.sampling_transforms, m.prior_distribution
        for t in getattr(s0, "sampling_transforms", ()):
            ko = getattr(t, "_ko", ())
            if getattr(t, "mirror", False) and len(ko) > 1 and ko[1] in sp:
                m_col = sp.index(ko[1])
        for src, attr in ((s0, "sampling_transforms"), (s1, "distributions")):
            for t in getattr(src, attr, ()):
                dom = getattr(t, "domain", None)
                cyc = any(getattr(t, a, False) for a in ("cyclic", "cyclic_domain"))
                if getattr(dom, "cyclic", False) or type(t).__name__ == "UniformAngle":
                    cyc = True
                for p, b in getattr(t, "bounds", {}).items():
                    if p in sp:
                        lo[j := sp.index(p)], hi[j] = float(b[0]), float(b[1])
                        if cyc:
                            phis.append(j)
        return (lo, hi, tuple(sorted(set(phis)))), m_col

    def _build_eim(self, hx, hlw, sfn):
        m = self.model
        if not (self.use_eim_roq and getattr(m, "mode_decomposition", False)):
            return
        oi, td, wtr = np.argsort(hlw)[::-1], self._to_dict, m.waveform_transforms
        band = oi[hlw[oi] >= float(hlw[oi[0]]) - 10.0] if len(oi) else oi
        nb = min(32, len(band))
        sel = band[np.linspace(0, len(band) - 1, nb, dtype=int)] if nb >= 8 else oi[:16]
        xs = sfn(self._rng.random((12, len(self.sampling_params) + 3))) if sfn else ()
        cal = []
        for v in [*hx[sel], *xs]:
            m.update(**td(v))
            if np.isfinite(m.logprior):
                p = m.current_params
                cal.append(dict(p if wtr is None else apply_transforms(p, wtr)))
        m.build_eim_roq(cal, max_rank=self.max_rank, tol=1e-5)

    def _seed_from_dag(self):
        m, sp, rng = self.model, self.sampling_params, self._rng
        dag, n_a = odag.OverlapDAG.load(self.dag_file), int(self.n_amis_samples)
        pr = m.prior_rvs(size=n_a)
        trs, trw = m.sampling_transforms, m.waveform_transforms
        stp = m.static_params
        prd = odag.resolve_params(
            {k: pr[k] for k in pr.dtype.names}, trs, trw, None, stp
        )
        ns = set(dag.param_names)
        exr = {k: float(np.median(v)) for k, v in prd.items() if k not in ns}
        exr = {k: v for k, v in exr.items() if np.isfinite(v)}
        need = ("data", "psds", "_k_dom", "_extract_jmodes")
        ok_b = all(hasattr(m, a) for a in need) and "mass1" in prd and "mass2" in prd
        if ok_b:
            ifos = list(m.ifos)
            df = {i: float(m.data[i].delta_f) for i in ifos}
            flo = max(float(dag.f_lower), *(m.kmin[i] * df[i] for i in ifos))
            fhi = min(float(dag.f_high), 480.0, *(m.kmax[i] * df[i] for i in ifos))
            fk = np.geomspace(flo, max(flo * 1.15, fhi), 96)
            tcd = getattr(m, "marginalized_extrinsic_priors", {}).get("tc")
            tb = tcd.bounds["tc"] if hasattr(tcd, "bounds") else (-0.15, 0.15)
            t0_b, t1_b = float(tb[0]), float(tb[1])
            tcc, tg = 0.5 * (t0_b + t1_b), np.linspace(t0_b - 0.03, t1_b + 0.03, 65)
            wb = np.array([odag._psd_sqw(m.psds[i], fk) ** 2 for i in ifos])
            dw = np.empty((len(ifos), 96), complex)
            for j, ifo in enumerate(ifos):
                ds = m.data[ifo]
                fa = np.arange(len(ds)) * df[ifo]
                ep = float(getattr(ds, "epoch", 0.0))
                dv = ds.numpy() * np.exp((2j * math.pi) * fa * (tcc - ep))
                dw[j] = np.interp(fk, fa, dv) * wb[j]
            E = np.exp((-2j * math.pi) * np.outer(fk, tg - tcc))
            wfk, kd = [k for k in odag._WFK if k in prd], m._pos_idx[m._k_dom]

        def _sc(pd, _f):
            st = odag.resolve_params(pd, trs, trw, static_p=stp)
            n = len(next(iter(pd.values())))
            if ok_b and "mass1" in st and "mass2" in st:
                V = np.empty((n, 96), complex)
                for i in range(n):
                    pi = {k: float(st[k][i]) for k in wfk if k in st}
                    pi.setdefault("inclination", float(dag.bank_inclination))
                    V[i] = m._extract_jmodes(fk, pi).h_pos[kd]
                r2 = sum(
                    np.max(np.abs((V.conj() * dw[j]) @ E) ** 2, 1)
                    / np.maximum((np.abs(V) ** 2 * wb[j]).sum(1), 1e-30)
                    for j in range(len(ifos))
                )
                return 0.5 * r2, r2, None
            out, fn = np.full(n, -np.inf), getattr(m, "eval_tier0_loglr", None)
            for i in range(n):
                if len(p := {k: float(st[k][i]) for k in sp if k in st}) == len(sp):
                    m.update(**p)
                    if np.isfinite(m.logprior):
                        out[i] = float(fn(m.current_params) if fn else m.loglikelihood)
            return out

        cut = odag.cut_dag(
            dag, _sc, self.loglr_region, self.dag_cull, self.dag_neighbor_hops, exr
        )
        ml = float(np.max(cut.leaf_ll))
        wl = cut.leaf_mass * (np.exp(cut.leaf_ll - ml) if np.isfinite(ml) else 1.0)
        picks = rng.choice(len(cut.halo_idx), size=n_a, p=wl / max(wl.sum(), 1e-30))
        t0_io, io_ms = time.perf_counter(), 0.0
        if dag.has_leaf_points:
            pts, offs, _ = dag.read_leaf_points(cut.halo_idx, return_offsets=True)
            io_ms = 1e3 * (time.perf_counter() - t0_io)
            cnt = np.maximum(1, offs[1:] - offs[:-1])[picks]
            sub = np.asarray(pts[offs[picks] + rng.integers(cnt)], float)
        else:
            mu_a = cut.leaf_params if cut.leaf_mu is None else cut.leaf_mu
            eps = rng.standard_normal((n_a, len(dag.param_names)))
            sub = mu_a[picks] + np.einsum("ki,kji->kj", eps, cut.leaf_L[picks])
        dn = {nm: sub[:, j] for j, nm in enumerate(dag.param_names)}
        sd = odag.resolve_params(dn, trs, trw, static_p=stp)
        res = np.column_stack(
            [np.asarray(sd[p] if p in sd else pr[p][:n_a], float) for p in sp]
        )
        return res, cut, io_ms

    def _probe_ext(self, hx, hlw, ext_prop):
        if len(hx) < 2:
            return
        m, vesss, ae, aw = self.model, [], [], []
        eim = getattr(m, "_eim_active", False)
        for idx in np.argsort(hlw)[::-1][: min(4, len(hx))]:
            m.update(**self._to_dict(hx[idx]))
            st = m.prepare_intrinsic(m.current_params, use_eim=eim)
            u5 = np.clip(self._rng.random((32, 5)), 1e-8, 1 - 1e-8)
            ra, dec, cth, psi, lr = ext_prop.sample_logratio(u5)
            ll3 = m.extrinsic_marg.eval_3d_marg(st, ra, dec, cth, psi)
            if np.any(ok := np.isfinite(lw := lr + ll3)):
                w = np.exp(np.where(ok, lw - float(np.max(lw[ok])), -np.inf))
                vesss.append(_ess(w))
                ae.append((ra[ok], dec[ok], cth[ok], psi[ok]))
                aw.append(w[ok] / max(float(w[ok].sum()), 1e-30))
        if vesss and float(np.median(vesss)) < 9.0 and ae:
            cat = [np.concatenate([e[k] for e in ae]) for k in range(4)]
            ext_prop.fit(cat[0], cat[1], np.concatenate(aw), cat[2], cat[3])

    def _run_amis(self):
        sp, m, n_a = self.sampling_params, self.model, int(self.n_amis_samples)
        df_s, rng, d = self.df_student, self._rng, len(sp)
        m3d = getattr(m, "marginalize_extrinsic_rqmc", False)
        use_3d = bool(
            getattr(m, "mode_decomposition", False)
            and m3d
            and self.extrinsic_mode in ("auto", "3d")
        )
        (box, m_col), em = self._box_spec(), getattr(m, "extrinsic_marg", None)
        bnds = (
            (
                em.ra_min,
                em.ra_max,
                em.dec_min,
                em.dec_max,
                em.cos_incl_min,
                em.cos_incl_max,
                em.pol_period,
            )
            if em
            else None
        )
        ext_p = Extrinsic4DProposal(bounds=bnds) if use_3d else None
        dag_cut_s = dag_io_ms = 0.0
        if self.dag_file:
            iv, cut, dag_io_ms = self._seed_from_dag()
            dag_cut_s = float(cut.t_cut_s)
            if use_3d and cut.sky_ra is not None:
                ext_p.fit(cut.sky_ra, cut.sky_dec, cut.sky_probs)
        else:
            p_fa = m.prior_rvs(size=n_a)
            iv = np.column_stack([np.asarray(p_fa[p], float) for p in sp])
        if m_col is not None:
            iv[:, m_col] *= rng.choice((-1.0, 1.0), len(iv))
        fv = np.empty((0, d), float)
        if (fp := getattr(m, "fid_params", None)) and not self.dag_file:
            st_f = m.sampling_transforms
            fd = st_f.apply(dict(fp), inverse=False) if st_f else dict(fp)
            if len(vv := [float(fd[p]) for p in sp if p in fd]) == d:
                m.update(**self._to_dict(vv))
                fv = np.array([vv], float) if np.isfinite(m.logprior) else fv
        iv0, hx, hlp2, hlw, prop = np.vstack([fv, iv])[:n_a], None, None, None, None
        r_props, hist_c, last = [], [], self.n_amis_rounds - 1
        uc = None if use_3d else getattr(em, "update_conditional_proposal", None)
        for r_idx in range(-1, self.n_amis_rounds):
            xr = iv0 if r_idx < 0 else prop[0](rng.random((n_a, d + 3)))
            r_props.append((len(xr), None if r_idx < 0 else prop[1]))
            pts, ep = [], (ext_p if use_3d else None)
            kc = (not use_3d) and (em is not None)
            for vec in xr:
                ll1, lp, _, aux, _ = self._eval_point(vec, ep, max(self.k_ext, 8), kc)
                if not use_3d and aux is not None:
                    hist_c.append(aux)
                if np.isfinite(ll1) and np.isfinite(lp):
                    pts.append((vec, lp + ll1, lp))
            if r_idx < 0 and not pts:
                pts = [(v, 0.0, 0.0) for v in iv0[: min(len(iv0), max(8, d + 2))]]
            if pts:
                bx = np.array([p[0] for p in pts], float)
                blp = np.array([(p[1], p[2]) for p in pts], float)
                hx = bx if hx is None else np.vstack([hx, bx])
                hlp2 = blp if hlp2 is None else np.vstack([hlp2, blp])
                l0, tot_n = hlp2[:, 1], sum(nr for nr, _ in r_props)
                ps = [math.log(nr) + (l0 if f is None else f(hx)) for nr, f in r_props]
                hlw = hlp2[:, 0] - (logsumexp(np.stack(ps, 0), 0) - math.log(tot_n))
                xw = hx.copy() if m_col is not None else hx
                if m_col is not None:
                    xw[:, m_col] = np.abs(xw[:, m_col])
                ws = np.exp(hlw - float(np.max(hlw)))
                ws /= max(float(ws.sum()), 1e-30)
                sh = {j: float(np.angle(ws @ np.exp(1j * xw[:, j]))) for j in box[2]}
                y0, unb = _box_map(xw, box, sh, True)[0], None
                if r_idx >= 1 and _ess(ws) >= max(24.0, 4.0 * d):
                    mu_u, coefs = ws @ y0, []
                    s_u = np.sqrt(np.maximum(ws @ ((y0 - mu_u) ** 2), 1e-8))
                    zu = (y0 - mu_u) / s_u
                    for j in range(1, min(d, 6)):
                        pu = np.c_[np.ones(len(zu)), zu[:, :j], zu[:, :j] ** 2]
                        pw = pu * ws[:, None]
                        lhs = pw.T @ pu + 1e-2 * np.eye(pu.shape[1])
                        bu = np.linalg.solve(lhs, pw.T @ zu[:, j])
                        zu[:, j] -= pu @ bu
                        coefs.append((j, bu))
                    unb, y0 = (mu_u, s_u, coefs), zu
                mus, chols, wts = _fit_student_em(y0, hlw, self.n_mix, df_s, infl=1.03)
                if r_idx == last:
                    mus, chols = np.r_[mus, mus], np.r_[chols, chols * 1.5]
                    wts = np.r_[0.94 * wts, 0.06 * wts]
                prop = _make_prop(mus, chols, wts, df_s, box, sh, m_col, unb)
                if uc is not None and len(hist_c) == len(hx) >= 8:
                    uc(hx, np.array(hist_c, float), hlw)
                if r_idx == last:
                    self._build_eim(hx, hlw, prop[0])
        if use_3d and ext_p is not None and hx is not None:
            self._probe_ext(hx, hlw, ext_p)
        return prop, use_3d, ext_p, dag_cut_s, dag_io_ms

    def run(self):
        t0, m, d = time.perf_counter(), self.model, len(self.sampling_params)
        self._n_likelihood_evals = 0
        if em := getattr(m, "extrinsic_marg", None):
            em.reset_conditional_proposal()
            em.n_rqmc = int(getattr(self, "extrinsic_rqmc_samples", em.n_rqmc))
        if hasattr(m, "clear_eim_roq"):
            m.clear_eim_roq()
        (sfn, lq_fn), use_3d, ext_p, dag_cut_s, dag_io_ms = self._run_amis()
        r_scr = max(1, int(self.n_scrambles))
        n_per = 1 << max(
            4, int(round(math.log2(max(1.0, self.n_prod_samples / r_scr))))
        )
        vecs = sfn(
            np.vstack([_sob(d + 3, n_per, self.seed + 101 + j) for j in range(r_scr)])
        )
        lqs, n_tot = lq_fn(vecs), len(vecs)
        lws, lls, lps = (
            np.full(n_tot, -np.inf),
            np.full(n_tot, -np.inf),
            np.full(n_tot, -np.inf),
        )
        ljs, recs, vesss = np.zeros(n_tot), [None] * n_tot, []
        recon = hasattr(m, "reconstruct") and bool(
            getattr(m, "marginalize_extrinsic_rqmc", False)
        )

        def _eval_p(k):
            ep = ext_p if use_3d else None
            ll, lp, lj, ve, rc = self._eval_point(vecs[k], ep, self.k_ext, False, recon)
            if use_3d and ve is not None:
                vesss.append(ve)
            if np.isfinite(ll) and np.isfinite(lp):
                lls[k], lps[k], ljs[k], recs[k], lws[k] = (
                    ll,
                    lp,
                    lj,
                    rc,
                    lp + ll - lqs[k],
                )

        for k in range(n_tot):
            _eval_p(k)
        lz, lze = _scramble_logz(lws, r_scr, n_per)
        mode, fb, max_dl = self.exact_verify_mode, False, 0.0
        ok_w = np.nonzero(np.isfinite(lws))[0]
        if getattr(m, "_eim_active", False) and mode != "none" and len(ok_w):
            do_a = mode == "mode_a"
            if mode == "mode_b":
                pw = np.exp(lws[ok_w] - float(np.max(lws[ok_w])))
                n_au = min(len(ok_w), self.exact_verify_audit_samples)
                cdf, u = (
                    np.cumsum(pw) / float(np.sum(pw)),
                    (np.arange(n_au) + self._rng.random()) / n_au,
                )
                au = ok_w[np.clip(np.searchsorted(cdf, u), 0, len(ok_w) - 1)]
                dls, ep, ev = [], (ext_p if use_3d else None), self._eval_point
                ke = self.k_ext
                for i in au:
                    u5 = _sob(5, ke, self._rng.integers(1 << 30)) if use_3d else None
                    rs = None if (use_3d or not em) else em._rng.bit_generator.state
                    try:
                        m._eim_active = False
                        ll_ex = ev(vecs[i], ep, ke, u5=u5, use_eim=False)[0]
                    finally:
                        m._eim_active = True
                    if rs is not None:
                        em._rng.bit_generator.state = rs
                    ll_im = (
                        ev(vecs[i], ep, ke, u5=u5, use_eim=True)[0]
                        if (use_3d or em)
                        else lls[i]
                    )
                    if np.isfinite(ll_ex + ll_im):
                        dls.append(ll_ex - ll_im)
                if dls:
                    dl_a = np.asarray(dls, float)
                    max_dl, wa = float(np.max(np.abs(dl_a))), np.exp(dl_a - max(dls))
                    bad_k = _pareto_k(wa) > 0.7 and float(np.ptp(dl_a)) > 0.5
                    bad_q = float(np.quantile(np.abs(dl_a), 0.98)) > 1.0
                    if bad_k or _ess(wa) < 0.25 * len(wa) or bad_q:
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
        ew, pw = (_ess(wn), _pareto_k(wn)) if len(wn) else (0.0, 0.0)
        vm = float(np.median(vesss)) if vesss else 0.0
        self._telemetry = {
            "ess": ew,
            "pareto_k": pw,
            "exact_verify_mode": mode,
            "log_evidence": float(lz),
            "log_evidence_err": float(lze),
            "n_likelihood_evals": int(self._n_likelihood_evals),
            "wall_time_s": t_r,
            "wall_model_setup_s": t_m,
            "wall_sampling_s": t_m + t_r,
            "dag_cut_s": dag_cut_s,
            "dag_io_ms": dag_io_ms,
            "vess_ext_med": vm,
            "mode_a_fallback": bool(fb),
            "mode_b_max_dl": max_dl,
        }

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
