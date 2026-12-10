# Copyright (C) 2026  Alex Nitz
"""Next-Gen GAMES sampler (OverlapDAG + LocalCovarianceProposal + 7D/3D RQMC)."""

import json
import logging
import math
import time

import numpy as np
from scipy.special import logsumexp, ndtri
from scipy.stats import qmc

from pycbc.inference.io import overlap_dag as odag
from pycbc.inference.io.dynesty import DynestyFile
from pycbc.inference.models.tools import str_to_bool
from pycbc.transforms import apply_transforms
from pycbc.waveform import FailedWaveformError

from .base import BaseSampler, setup_output
from .games6 import (
    FactorizedProposal,
    LocalCovarianceProposal,
    _pieces_logpdf,
    _prior_pieces,
)


def _ess(w):
    return float(np.sum(w) ** 2 / max(float(np.sum(w * w)), 1e-30))


def _ess_lw(lw):
    ok = np.isfinite(lw)
    return _ess(np.exp(lw[ok] - float(np.max(lw[ok])))) if np.any(ok) else 0.0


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


def _at_tau(st, tau):
    lw, ll = st["logw"], st.get("loglr")
    if tau >= 1.0 or ll is None:
        return lw
    ok = np.isfinite(lw) & np.isfinite(ll)
    return np.where(ok, lw - (1.0 - tau) * np.where(ok, ll, 0.0), -np.inf)


def _init_tau(st0, target):
    if _ess_lw(st0["logw"]) >= target:
        return 1.0
    taus = np.linspace(0.05, 1.0, 96)
    esss = np.array([_ess_lw(_at_tau(st0, float(t))) for t in taus])
    esss[~np.isfinite(esss)] = 0.0
    ll = st0.get("loglr")
    ok = np.isfinite(st0["logw"]) & np.isfinite(ll) if ll is not None else None
    if ok is not None and np.any(ok):
        ll_max, ll_med = float(np.max(ll[ok])), float(np.median(ll[ok]))
        if ll_max - ll_med > 6.0:
            ll_ok, thr = ll[ok], ll_med + 0.50 * (ll_max - ll_med)
            valid = np.zeros(len(taus), bool)
            for j, t in enumerate(taus):
                lwt = _at_tau(st0, float(t))[ok]
                if np.any(np.isfinite(lwt)):
                    wt = np.exp(lwt - float(np.max(lwt)))
                    m_ll = float(np.dot(wt, ll_ok) / max(float(wt.sum()), 1e-30))
                    valid[j] = m_ll >= thr
            valid[-1] = True
            esss = np.where(valid, esss, 0.0)
    if len(hit := np.nonzero(esss >= target)[0]):
        return max(0.05, float(taus[hit[-1]]))
    if (em := float(np.max(esss))) > 0.0:
        near = np.nonzero(esss >= 0.95 * em)[0]
        return max(0.05, float(taus[near[-1]]))
    return 1.0


def _step_tau(tau, tau_rounds, last_st):
    if tau >= 1.0:
        return 1.0, 0
    tau_rounds += 1
    now = _ess_lw(_at_tau(last_st, tau))
    n_last = max(len(last_st["logw"]), 1)
    last_eff = now / n_last
    gate = last_eff >= 0.20
    if (not gate and tau_rounds < 2) or not np.isfinite(now) or now <= 0.0:
        return tau, tau_rounds
    span = 1.0 - tau
    deltas = np.unique(
        np.concatenate([np.geomspace(max(span * 1e-6, 1e-8), span, 80), [span]])
    )
    floor = 0.25 * now
    cap = min(1.0, max(tau * 2.5, 0.05)) if (not gate or now < 0.02 * n_last) else None
    best = None
    for dt in deltas:
        t = min(1.0, float(tau + dt))
        if cap is not None and t > cap + 1e-12:
            continue
        if _ess_lw(_at_tau(last_st, t)) >= floor:
            best = t
    if best is not None:
        return best, 0
    if tau_rounds >= 2:
        return min(1.0, max(tau * 2.0, 0.05)), 0
    return tau, tau_rounds


def _sample_sob_lcp(pi, n, seed):
    sob = qmc.Sobol(pi.dim + 1, scramble=True, seed=int(seed))
    ord_z = np.argsort(pi._cz[:, 0])
    w_adj = pi.weights / np.maximum(np.exp(pi.logz), 1e-12)
    w_adj /= max(float(np.sum(w_adj)), 1e-30)
    cdf = np.cumsum(w_adj[ord_z])
    cdf[-1] = 1.0
    bs = max(64, 1 << math.ceil(math.log2(max(n, 2))))
    out, got = np.empty((n, pi.dim)), 0
    while got < n:
        u = np.clip(sob.random(bs), 1e-8, 1.0 - 1e-8)
        idx = ord_z[np.clip(np.searchsorted(cdf, u[:, 0]), 0, pi.n - 1)]
        z = ndtri(u[:, 1:])
        x = (pi._cz[idx] + np.einsum("nij,nj->ni", pi.chol[idx], z)) @ pi._Winv
        if pi._lo is not None:
            x = x[pi._inside(x)]
        take = min(len(x), n - got)
        out[got : got + take] = x[:take]
        got += take
    return out


def _wrap_prop(prop, mod_i, phis, sh, box_lo, m_col, rng):
    """Wrap proposal with cyclic and mirror symmetries."""
    m_phis = [j for j in phis if j in mod_i]
    inner = prop.inner if isinstance(prop, FactorizedProposal) else prop

    def _fwd(x):
        if not m_phis:
            return x
        y = x.copy()
        for j in m_phis:
            y[:, j] = ((y[:, j] - sh[j] + math.pi) % (2.0 * math.pi)) + sh[j] - math.pi
        return y

    def sfn(n, seed=None):
        use_sob = isinstance(inner, LocalCovarianceProposal) and (
            seed is not None or inner._lo is not None
        )
        if not use_sob:
            x = prop.sample(n)
        else:
            sd = int(rng.integers(1 << 30)) if seed is None else int(seed)
            if isinstance(prop, FactorizedProposal):
                x = np.empty((n, prop.dim))
                x[:, prop.model_idx] = _sample_sob_lcp(inner, n, sd)
                x[:, prop.defer_idx] = prop.prior_draw(n)
            else:
                x = _sample_sob_lcp(inner, n, sd)
        for j in m_phis:
            if np.isfinite(box_lo[j]):
                x[:, j] = box_lo[j] + ((x[:, j] - box_lo[j]) % (2.0 * math.pi))
        if m_col is not None:
            x[:, m_col] *= rng.choice((-1.0, 1.0), len(x))
        return x

    def lpdf(x):
        if m_col is None:
            return prop.logpdf(_fwd(x))
        xf = x.copy()
        xf[:, m_col] = -x[:, m_col]
        lp = prop.logpdf(_fwd(np.r_[x, xf]))
        n = len(lp) // 2
        return np.logaddexp(lp[:n], lp[n:]) - math.log(2.0)

    return sfn, lpdf


class GamesNextSampler(BaseSampler):
    """Next-Gen GAMES sampler (OverlapDAG + LocalCovarianceProposal + 7D/3D RQMC)."""

    name, io = "games_next", DynestyFile
    _SPECS = json.loads(
        '{"nlive":256,"n_amis_rounds":4,"n_amis_samples":256,"n_prod_samples":2048,'
        '"n_scrambles":8,"df_student":6.0,"n_mix":6,"use_eim_roq":true,'
        '"max_rank":48,"exact_verify_mode":"mode_b","exact_verify_audit_samples":80,'
        '"seed":0,"dag_file":"","dag_cull":true,"loglr_region":20.0,'
        '"dag_neighbor_hops":1,"extrinsic_mode":"7d","k_ext":8,"target_ess":0.25,'
        '"extrinsic_rqmc_samples":64,"k_local":160,"max_centres":4000,'
        '"bw_scale":1.45,"gen_defer":0.2,"target_ess_count":0}'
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
        self.log_evidence, self._n_likelihood_evals, self._last_vess = -np.inf, 0, 0.0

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

    def _wp(self):
        m = self.model
        wtr = m.waveform_transforms
        return apply_transforms(m.current_params, wtr) if wtr else m.current_params

    def _eval_point(self, vec, use_3d=False, recon=False, u_ext=None, use_eim=None):
        m, em = self.model, getattr(self.model, "extrinsic_marg", None)
        m.update(**self._to_dict(vec))
        if not np.isfinite(lp := float(m.logprior)):
            return -np.inf, lp, 0.0, None
        lj, lognl = float(m.logjacobian), float(getattr(m, "lognl", 0.0))
        self._last_vess = 0.0
        try:
            self._n_likelihood_evals += 1
            if use_3d and em is not None:
                eim = getattr(m, "_eim_active", False) if use_eim is None else use_eim
                wp = self._wp()
                st = m.prepare_intrinsic(wp, use_eim=eim)
                sd = self._rng.integers(1 << 30)
                u4 = _sob(4, self.k_ext, sd) if u_ext is None else u_ext
                ra = em.ra_min + (em.ra_max - em.ra_min) * u4[:, 0]
                sd0, sd1 = math.sin(em.dec_min), math.sin(em.dec_max)
                dec = np.arcsin(np.clip(sd0 + (sd1 - sd0) * u4[:, 1], -1.0, 1.0))
                cth = em.cos_incl_min + (em.cos_incl_max - em.cos_incl_min) * u4[:, 2]
                psi = em.pol_period * u4[:, 3]
                res = em.eval_3d_marg(st, ra, dec, cth, psi, return_cache=recon)
                ll3, cache = res if recon else (res, None)
                if not np.any(ok := np.isfinite(ll3)):
                    return -np.inf, lp, lj, None
                ll = float(logsumexp(ll3[ok]) - math.log(len(u4))) + lognl
                rc = None
                if recon:
                    w = np.exp(np.where(ok, ll3 - float(np.max(ll3[ok])), -np.inf))
                    idx_r = int(self._rng.choice(len(u4), p=w / w.sum()))
                    rc = em.reconstruct_3d(wp, cache, idx_r, self._rng)
                return ll, lp, lj, rc
            is_rqmc = getattr(m, "mode_decomposition", False) and getattr(
                m, "marginalize_extrinsic_rqmc", False
            )
            if em is not None and is_rqmc:
                eim = True if use_eim is None else bool(use_eim)
                wp = self._wp()
                ll_lr, aux = m.eval_extrinsic_marg(
                    wp,
                    z_int=vec,
                    return_cache=recon,
                    use_eim=eim,
                    fixed_u=u_ext,
                    n_rqmc=self.extrinsic_rqmc_samples,
                )
                if not np.isfinite(ll_lr):
                    return -np.inf, lp, lj, None
                rc = None
                if aux is not None:
                    self._last_vess = float(
                        aux.get("vess", 0.0)
                        if isinstance(aux, dict)
                        else getattr(aux, "vess", 0.0)
                    )
                if recon:
                    d = em.reconstruct_extrinsic(wp, aux, rng=self._rng)
                    rc = {**d, "loglikelihood": lognl + d["loglr"]}
                return float(ll_lr) + lognl, lp, lj, rc
            if not np.isfinite(ll := float(m.loglikelihood)):
                return -np.inf, lp, lj, None
            return ll, lp, lj, m.reconstruct() if recon else None
        except FailedWaveformError:
            return -np.inf, lp, lj, None

    def _box_spec(self, pr_sp=None):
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
                if (rm := getattr(t, "rmax", None)) is not None and (
                    pz := getattr(t, "_z", None)
                ) in sp:
                    lo[jz := sp.index(pz)], hi[jz] = -float(rm), float(rm)
        if pr_sp is not None:
            for j, p in enumerate(sp):
                if j in phis or (np.isfinite(lo[j]) and np.isfinite(hi[j])):
                    continue
                if p not in pr_sp:
                    continue
                v = np.asarray(pr_sp[p], float)
                v = v[np.isfinite(v)]
                if not len(v):
                    continue
                if j == m_col:
                    mx = float(np.max(np.abs(v)))
                    pad = 0.02 * max(2.0 * mx, 1e-9)
                    lo[j], hi[j] = -mx - pad, mx + pad
                else:
                    vmin, vmax = float(np.min(v)), float(np.max(v))
                    pad = 0.02 * max(vmax - vmin, 1e-9)
                    if not np.isfinite(lo[j]):
                        lo[j] = vmin - pad
                    if not np.isfinite(hi[j]):
                        hi[j] = vmax + pad
        return (lo, hi, tuple(sorted(set(phis)))), m_col

    def _build_eim(self, hx, hlw, sfn):
        m = self.model
        if not (self.use_eim_roq and getattr(m, "mode_decomposition", False)):
            return
        if hx is None or not len(hx):
            return
        oi, td, wtr = np.argsort(hlw)[::-1], self._to_dict, m.waveform_transforms
        band = oi[hlw[oi] >= float(hlw[oi[0]]) - 12.0]
        nb = min(40, len(band))
        sel = (
            band[np.linspace(0, len(band) - 1, nb, dtype=int)]
            if nb >= 8
            else oi[: min(24, len(oi))]
        )
        xs = sfn(24) if sfn else ()
        cal = []
        for v in [*hx[sel], *xs]:
            m.update(**td(v))
            if np.isfinite(m.logprior):
                p = m.current_params
                cal.append(dict(p if wtr is None else apply_transforms(p, wtr)))
        if cal:
            m.build_eim_roq(cal, max_rank=self.max_rank, tol=1e-5)

    def _seed_from_dag(self):
        m, sp, rng = self.model, self.sampling_params, self._rng
        dag, n_a = odag.OverlapDAG.load(self.dag_file), int(self.n_amis_samples)
        pr = m.prior_rvs(size=max(n_a, 256))
        trs, trw, stp = m.sampling_transforms, m.waveform_transforms, m.static_params
        pr_d = {k: pr[k] for k in pr.dtype.names}
        prd = odag.resolve_params(pr_d, trs, trw, None, stp)
        dep = set(dag.param_names)
        ts_all = list(getattr(trs, "sampling_transforms", ())) + list(trw or ())
        pairs = [
            (
                {str(x) for a in ("_inputs", "inputs") for x in getattr(t, a, ())},
                {str(x) for a in ("_outputs", "outputs") for x in getattr(t, a, ())},
            )
            for t in ts_all
        ]
        for _ in range(len(pairs) + 1):
            n0 = len(dep)
            for ins, outs in pairs:
                if outs and outs <= dep:
                    dep |= ins
            if len(dep) == n0:
                break
        for _ in range(len(pairs) + 1):
            n0 = len(dep)
            for ins, outs in pairs:
                if ins & dep:
                    dep |= outs
            if len(dep) == n0:
                break
        exr = {
            k: float(med)
            for k, v in prd.items()
            if k not in dep and np.isfinite(med := np.median(v))
        }
        sc_fn = odag.make_non_aliased_tier0_scorer(m, dag)

        def _fallback_sc(pd, _f):
            st = odag.resolve_params(pd, trs, trw, static_p=stp)
            n = len(next(iter(pd.values())))
            out, fn = np.full(n, -np.inf), getattr(m, "eval_tier0_loglr", None)
            for i in range(n):
                if len(p := {k: float(st[k][i]) for k in sp if k in st}) == len(sp):
                    m.update(**p)
                    if np.isfinite(m.logprior):
                        out[i] = float(fn(self._wp()) if fn else m.loglikelihood)
            return out

        is_hm = getattr(m, "mode_decomposition", False) and (
            getattr(m, "n_active_modes", 1) > 1
            or not getattr(m, "is_aligned_single_stream", True)
        )
        hm_a = (
            0.36 if getattr(m, "n_active_modes", 1) > 5 else (0.16 if is_hm else 0.04)
        )
        cut = odag.cut_dag(
            dag,
            sc_fn or _fallback_sc,
            self.loglr_region,
            self.dag_cull,
            self.dag_neighbor_hops,
            exr,
            hm_allowance=hm_a,
        )
        fin = np.isfinite(cut.leaf_ll)
        if np.any(fin):
            ml = float(np.max(cut.leaf_ll[fin]))
            med = float(np.median(cut.leaf_ll[fin]))
            span = max(ml - med, 1.0)
            b_hi, b_lo = min(1.0, 14.0 / span), min(0.5, 4.0 / span)
            ll_s = np.where(fin, cut.leaf_ll - ml, -np.inf)
            w_hi = cut.leaf_mass * np.exp(b_hi * ll_s)
            w_lo = cut.leaf_mass * np.exp(b_lo * ll_s)
            p_hi = w_hi / max(float(w_hi.sum()), 1e-30)
            p_lo = w_lo / max(float(w_lo.sum()), 1e-30)
            wl_n = 0.60 * p_hi + 0.40 * p_lo
            wl_n /= max(float(wl_n.sum()), 1e-30)
        else:
            wl_n = cut.leaf_mass / max(float(cut.leaf_mass.sum()), 1e-30)
        picks = rng.choice(len(cut.halo_idx), size=n_a, p=wl_n)
        t0_io, io_ms = time.perf_counter(), 0.0
        if dag.has_leaf_points:
            pts, offs, _ = dag.read_leaf_points(cut.halo_idx, return_offsets=True)
            io_ms = 1e3 * (time.perf_counter() - t0_io)
            cnt = np.maximum(1, offs[1:] - offs[:-1])[picks]
            sub = np.asarray(pts[offs[picks] + rng.integers(cnt)], float)
            dlq = np.log(np.maximum(wl_n[picks], 1e-300)) - np.log(
                np.maximum(cut.leaf_mass[picks], 1e-300)
            )
            lq_spec = ("rel", dlq)
        else:
            mu_a = cut.leaf_params if cut.leaf_mu is None else cut.leaf_mu
            eps = rng.standard_normal((n_a, len(dag.param_names)))
            sub = mu_a[picks] + np.einsum("ki,kji->kj", eps, cut.leaf_L[picks])
            d_dag = len(dag.param_names)
            try:
                inv_L = np.linalg.inv(cut.leaf_L)
            except np.linalg.LinAlgError:
                inv_L = np.linalg.pinv(cut.leaf_L)
            diag_L = np.diagonal(cut.leaf_L, axis1=1, axis2=2)
            log_det = np.sum(np.log(np.maximum(np.abs(diag_L), 1e-30)), axis=1)
            diff = sub[:, None, :] - mu_a[None, :, :]
            z = np.einsum("kij,nkj->nki", inv_L, diff)
            lc = (
                np.log(np.maximum(wl_n, 1e-300))[None, :]
                - 0.5 * (d_dag * math.log(2.0 * math.pi) + np.sum(z * z, axis=2))
                - log_det[None, :]
            )
            log_q_dag = logsumexp(lc, axis=1)
        dn = {nm: sub[:, j] for j, nm in enumerate(dag.param_names)}
        sd = odag.resolve_params(dn, trs, trw, static_p=stp)
        if not dag.has_leaf_points:
            if set(dag.param_names) <= set(m.variable_params):
                dag_pcs = [
                    pd
                    for pd in getattr(m.prior_distribution, "distributions", ())
                    if set(pd.params) <= (dep & set(sd))
                ]
                lp_dag = (
                    _pieces_logpdf(
                        dag_pcs, {p: sd[p] for pd in dag_pcs for p in pd.params}
                    )
                    if dag_pcs
                    else np.zeros(n_a)
                )
                lq_spec = ("rel", log_q_dag - lp_dag)
            else:
                other_pcs = [
                    pd
                    for pd in getattr(m.prior_distribution, "distributions", ())
                    if not (set(pd.params) & dep)
                ]
                lp_other = (
                    _pieces_logpdf(
                        other_pcs,
                        {p: prd[p][:n_a] for pd in other_pcs for p in pd.params},
                    )
                    if other_pcs
                    else np.zeros(n_a)
                )
                lq_spec = ("abs", lp_other + log_q_dag)
        res = np.column_stack(
            [np.asarray(sd[p] if p in sd else prd[p][:n_a], float) for p in sp]
        )
        return res, cut, io_ms, lq_spec

    def _fit_prop(self, strata, box, m_col, prior_sd, tau=1.0, indep_u=None):
        indep_u = indep_u or {}
        sp, m, rng, d = (
            self.sampling_params,
            self.model,
            self._rng,
            len(self.sampling_params),
        )
        lo, hi, phis = box
        xs, ws = [], []
        skip_low = tau >= 1.0 and sum(
            float(s.get("ess", 0.0)) for s in strata if float(s.get("tau", 1.0)) >= 1.0
        ) >= 150.0
        for s in strata:
            if not len(s["x"]):
                continue
            lw_t = _at_tau(s, tau)
            ess_t = _ess_lw(lw_t)
            low_t = skip_low and float(s.get("tau", 1.0)) < 1.0 and ess_t < 5.0
            if ess_t <= 0.0 or low_t:
                continue
            ok_s = np.isfinite(lw_t)
            w_s = np.where(
                ok_s,
                np.exp(np.where(ok_s, lw_t - float(np.max(lw_t[ok_s])), -np.inf)),
                0.0,
            )
            ws.append(w_s * (ess_t / max(float(w_s.sum()), 1e-30)))
            xs.append(s["x"])
        if not xs:
            x_cat = np.vstack([s["x"] for s in strata if len(s["x"])])
            w = np.full(len(x_cat), 1.0 / max(len(x_cat), 1), float)
        else:
            x_cat = np.vstack(xs)
            w = np.concatenate(ws)
            w /= max(float(w.sum()), 1e-30)
        nz = int(np.count_nonzero(w > 0))
        if nz < 2:
            w = np.full(len(x_cat), 1.0 / max(len(x_cat), 1), float)
            nz = len(x_cat)
        eff_w = _ess(w)
        s_idx = np.argsort(w)[::-1]
        cw_cum = np.cumsum(w[s_idx])
        m_keep = int(np.searchsorted(cw_cum, 0.995)) + 1
        n_eff_cap = max(max(32, 3 * d), int(round(2.5 * eff_w)))
        m_keep = min(
            len(x_cat),
            nz,
            n_eff_cap,
            max(m_keep, min(len(x_cat), nz, max(32, 3 * d))),
        )
        if m_keep <= int(self.max_centres):
            ord_i = s_idx[:m_keep]
        else:
            p_top = w[s_idx[:m_keep]]
            p_top = p_top / max(float(p_top.sum()), 1e-30)
            ord_i = rng.choice(
                s_idx[:m_keep], size=int(self.max_centres), replace=False, p=p_top
            )
        n = len(ord_i)
        xw = x_cat.copy()
        if m_col is not None:
            xw[:, m_col] = np.abs(xw[:, m_col])
        sh = {j: float(np.angle(w @ np.exp(1j * xw[:, j]))) for j in phis}
        for j in phis:
            xw[:, j] = (
                ((xw[:, j] - sh[j] + math.pi) % (2.0 * math.pi)) + sh[j] - math.pi
            )
        defer = []
        if (
            tau >= 0.15
            and prior_sd is not None
            and self.gen_defer > 0
            and eff_w >= max(40.0, 3.0 * d)
        ):
            scale = np.where(
                prior_sd > 0, prior_sd, np.maximum(np.std(xw, axis=0), 1e-12)
            )
            try:
                lam, vecs_e = np.linalg.eigh(
                    np.atleast_2d(np.cov((xw / scale).T, aweights=w))
                )
            except (np.linalg.LinAlgError, ValueError):
                lam, vecs_e = np.ones(d), np.eye(d)
            lam_cut = min(
                0.8,
                max(0.35, 0.85 * (1.0 - math.sqrt(min(0.8, d / max(eff_w, 1.0)))) ** 2),
            )
            informative = lam < lam_cut
            if np.any(informative):
                load = np.abs(vecs_e[:, informative]).max(axis=1)
                vset = set(m.variable_params)
                defer_thr = self.gen_defer if tau >= 1.0 else 0.75 * self.gen_defer
                cand = {
                    sp[j]
                    for j in range(d)
                    if prior_sd[j] > 0
                    and load[j] < defer_thr
                    and (sp[j] in vset or sp[j] in indep_u)
                }
                pcs = [
                    pd
                    for pd in getattr(m.prior_distribution, "distributions", ())
                    if set(pd.params) <= cand
                ]
                v_dn_set = {q for pd in pcs for q in pd.params}
                u_dn_set = {p for p in cand if p in indep_u}
                cd = [i for i, p in enumerate(sp) if p in v_dn_set or p in u_dn_set]
                if cd and d - len(cd) >= 2:
                    defer = cd
        mod_i = [i for i in range(d) if i not in defer]
        slo, shi = lo[mod_i].copy(), hi[mod_i].copy()
        for k, j in enumerate(mod_i):
            if j in phis:
                slo[k], shi[k] = sh[j] - math.pi, sh[j] + math.pi
        sbox = (slo, shi) if np.any(np.isfinite(slo) | np.isfinite(shi)) else None
        kl = max(2, min(int(self.k_local), max(12, n // 4), n - 1)) if n > 2 else 2
        pi = LocalCovarianceProposal(
            xw[ord_i][:, mod_i],
            rng,
            k=kl,
            scale=self.bw_scale,
            weights=w[ord_i],
            bounds=sbox,
        )
        if defer:
            dn = [sp[i] for i in defer]
            pcs = _prior_pieces(m.prior_distribution, [p for p in dn if p in v_dn_set])
            u_dn = [(i, p, *indep_u[p]) for i, p in enumerate(dn) if p in u_dn_set]

            def _draw_defer(sz):
                drawn = {}
                for dd in pcs:
                    rv = dd.rvs(sz)
                    for q in dd.params:
                        drawn[q] = rv[q]
                for _, p, lo_p, hi_p in u_dn:
                    drawn[p] = rng.uniform(lo_p, hi_p, sz)
                return np.column_stack([drawn[p] for p in dn])

            def _logpdf_defer(xd):
                out = (
                    _pieces_logpdf(
                        pcs, {p: xd[:, i] for i, p in enumerate(dn) if p in v_dn_set}
                    )
                    if pcs
                    else np.zeros(len(xd), float)
                )
                for i, _, lo_p, hi_p in u_dn:
                    col = xd[:, i]
                    out = out + np.where(
                        (col >= lo_p) & (col <= hi_p), -math.log(hi_p - lo_p), -np.inf
                    )
                return out

            pi = FactorizedProposal(
                pi,
                mod_i,
                defer,
                _draw_defer,
                d,
                defer_logpdf=_logpdf_defer,
            )
        self._last_defer = [sp[i] for i in defer]
        return _wrap_prop(pi, mod_i, phis, sh, lo, m_col, rng)

    def _sampling_prior_stats(self, indep_u):
        m, sp, rng = self.model, self.sampling_params, self._rng
        if not hasattr(m, "prior_rvs"):
            return None, None
        pr_d = m.prior_rvs(size=8192)
        pr_map = {k: np.asarray(pr_d[k], float) for k in pr_d.dtype.names}
        if m.sampling_transforms is not None and not (set(sp) <= set(pr_map)):
            try:
                pr_map.update(m.sampling_transforms.apply(dict(pr_map), inverse=False))
            except (KeyError, ValueError, FloatingPointError, TypeError):
                pass
        pr_sp = {}
        for p in sp:
            if p in indep_u:
                lo_p, hi_p = indep_u[p]
                pr_sp[p] = rng.uniform(lo_p, hi_p, len(pr_d))
            elif p in pr_map:
                v = np.asarray(pr_map[p], float)
                pr_sp[p] = v[np.isfinite(v)]
        prior_sd = np.array(
            [
                (indep_u[p][1] - indep_u[p][0]) / math.sqrt(12.0)
                if p in indep_u
                else (
                    float(np.std(pr_sp[p])) if p in pr_sp and len(pr_sp[p]) > 1 else 0.0
                )
                for p in sp
            ]
        )
        return prior_sd, pr_sp

    def _run_amis(self):
        sp, m, n_a = self.sampling_params, self.model, int(self.n_amis_samples)
        rng, d = self._rng, len(sp)
        log = logging.getLogger(__name__)
        m3d = getattr(m, "marginalize_extrinsic_rqmc", False)
        use_3d = bool(
            getattr(m, "mode_decomposition", False)
            and m3d
            and self.extrinsic_mode == "3d"
        )
        indep_u = {
            k: tuple(map(float, b))
            for tr in getattr(m.sampling_transforms, "sampling_transforms", ())
            for k, b in getattr(tr, "independent_uniform_bounds", {}).items()
        }
        prior_sd, pr_sp = self._sampling_prior_stats(indep_u)
        self._last_defer = []
        (box, m_col), em = self._box_spec(pr_sp), getattr(m, "extrinsic_marg", None)
        dag_cut_s, dag_io_ms, dag_n_leaves, lq_spec = 0.0, 0.0, 0, None
        if self.dag_file:
            iv, cut, dag_io_ms, lq_spec = self._seed_from_dag()
            dag_cut_s, dag_n_leaves = float(cut.t_cut_s), int(len(cut.halo_idx))
        else:
            p_fa = m.prior_rvs(size=n_a)
            iv = np.column_stack([np.asarray(p_fa[p], float) for p in sp])
        if m_col is not None and not self.dag_file:
            iv[:, m_col] *= rng.choice((-1.0, 1.0), len(iv))
        fv = np.empty((0, d), float)
        if (fp := getattr(m, "fid_params", None)) and not self.dag_file:
            st_f = m.sampling_transforms
            fd = st_f.apply(dict(fp), inverse=False) if st_f else dict(fp)
            if len(vv := [float(fd[p]) for p in sp if p in fd]) == d:
                m.update(**self._to_dict(vv))
                fv = np.array([vv], float) if np.isfinite(m.logprior) else fv
        iv0, strata, warm, prop = np.vstack([fv, iv])[:n_a], [], [], None
        n_q = self.k_ext if use_3d else int(self.extrinsic_rqmc_samples)
        u_crn = (
            _sob(4 if use_3d else 5, n_q, self.seed + 31) if em is not None else None
        )
        thr_w = max(60.0, 4.0 * d)

        def _eval_batch(xr, is_seed=False):
            pts = []
            for k, vec in enumerate(xr):
                ll1, lp, _, _ = self._eval_point(
                    vec, use_3d=use_3d, u_ext=u_crn, use_eim=False
                )
                if np.isfinite(ll1) and np.isfinite(lp):
                    q0 = lp
                    if is_seed and lq_spec is not None and k < len(lq_spec[1]):
                        kind, val = lq_spec
                        q0 = (lp + float(val[k])) if kind == "rel" else float(val[k])
                    pts.append((vec, ll1, lp, q0 if is_seed else 0.0))
            if is_seed and not pts:
                pts = [(v, 0.0, 0.0, 0.0) for v in iv0[: min(len(iv0), max(8, d + 2))]]
            if not pts:
                return None
            bx = np.array([p[0] for p in pts], float)
            bll = np.array([p[1] for p in pts], float)
            blp = np.array([p[2] for p in pts], float)
            blq = np.array([p[3] for p in pts], float) if is_seed else prop[1](bx)
            ok = np.isfinite(blq)
            bx, bll, lw = bx[ok], bll[ok], (bll + blp - blq)[ok]
            if not len(bx):
                return None
            return {"x": bx, "logw": lw, "loglr": bll, "ess": _ess_lw(lw)}

        if (st0 := _eval_batch(iv0, is_seed=True)) is not None:
            st0["tau"] = 1.0
            strata.append(st0)
            tau = _init_tau(st0, target=min(256.0, 0.35 * n_a))
            prop = self._fit_prop(
                strata, box, m_col, prior_sd, tau=tau, indep_u=indep_u
            )
            log.info(
                "AMIS seed n=%d ess=%.1f tau=%.3f defer=%s",
                len(st0["x"]),
                st0["ess"],
                tau,
                self._last_defer,
            )
        else:
            tau = 1.0
        tau_rounds, tau1_done, last_eff = 0, 0, 0.0
        anneal_done, max_anneal = 0, 8
        tau1_ess_sum, best_tau1_eff, no_gain = 0.0, 0.0, 0
        min_tau1 = (
            min(self.n_amis_rounds, 3)
            if self.n_amis_rounds >= 3
            else self.n_amis_rounds
        )
        max_tau1 = self.n_amis_rounds + (2 if self.n_amis_rounds >= 4 else 0)
        r_idx = 0
        ess_tgt = min(1500.0, 1.5 * n_a)
        while (tau < 1.0 and anneal_done < max_anneal) or (
            tau >= 1.0
            and tau1_done < max_tau1
            and not (
                tau1_done >= min_tau1
                and (
                    (last_eff >= self.target_ess and tau1_ess_sum >= ess_tgt)
                    or (no_gain >= 2 and last_eff >= 0.30)
                )
            )
        ):
            xr = iv0 if prop is None else prop[0](n_a)
            if (st_r := _eval_batch(xr, is_seed=False)) is not None:
                st_r["tau"] = float(tau)
                strata.append(st_r)
                last_eff = st_r["ess"] / max(len(xr), 1)
                tau_eff = _ess_lw(_at_tau(st_r, tau)) / max(len(xr), 1)
                if tau < 1.0:
                    anneal_done += 1
                    tau, tau_rounds = _step_tau(tau, tau_rounds, st_r)
                    if tau < 1.0 and anneal_done >= max_anneal:
                        tau = 1.0
                else:
                    tau1_done += 1
                    tau1_ess_sum += st_r["ess"]
                    if last_eff > best_tau1_eff + 0.015:
                        best_tau1_eff, no_gain = last_eff, 0
                    else:
                        no_gain += 1
                    if last_eff >= 0.10 and sum(s["ess"] for s in strata) >= thr_w:
                        warm.append(st_r)
                prop = self._fit_prop(
                    strata, box, m_col, prior_sd, tau=tau, indep_u=indep_u
                )
                log.info(
                    "AMIS r=%d eff=%.3f tau_eff=%.3f ess=%.1f tau=%.3f defer=%s",
                    r_idx,
                    last_eff,
                    tau_eff,
                    st_r["ess"],
                    tau,
                    self._last_defer,
                )
            elif tau < 1.0:
                anneal_done += 1
                if anneal_done >= max_anneal:
                    tau = 1.0
                    if strata:
                        prop = self._fit_prop(
                            strata, box, m_col, prior_sd, tau=1.0, indep_u=indep_u
                        )
            else:
                tau1_done += 1
            r_idx += 1
        if strata and tau < 1.0:
            prop = self._fit_prop(
                strata, box, m_col, prior_sd, tau=1.0, indep_u=indep_u
            )
        self._amis_info = {
            "dag_n_leaves": dag_n_leaves,
            "amis_rounds": int(r_idx),
            "amis_tau_final": float(tau),
            "amis_eff_last": float(last_eff),
            "deferred_params": json.dumps(list(self._last_defer)),
        }
        use_st = warm if sum(s["ess"] for s in warm) >= thr_w else strata
        hx = np.vstack([s["x"] for s in use_st]) if use_st else iv0
        hlw = (
            np.concatenate([s["logw"] for s in use_st]) if use_st else np.zeros(len(hx))
        )
        self._build_eim(hx, hlw, prop[0] if prop else None)
        return prop, use_3d, dag_cut_s, dag_io_ms

    def run(self):
        t0, m = time.perf_counter(), self.model
        self._n_likelihood_evals, self._last_vess = 0, 0.0
        if em := getattr(m, "extrinsic_marg", None):
            em.reset_conditional_proposal()
            em.n_rqmc = int(getattr(self, "extrinsic_rqmc_samples", em.n_rqmc))
        if hasattr(m, "clear_eim_roq"):
            m.clear_eim_roq()
        (sfn, lq_fn), use_3d, dag_cut_s, dag_io_ms = self._run_amis()
        r_scr = max(1, int(self.n_scrambles))
        n_per = 1 << max(
            4, int(round(math.log2(max(1.0, self.n_prod_samples / r_scr))))
        )
        recon = hasattr(m, "reconstruct") and bool(
            getattr(m, "marginalize_extrinsic_rqmc", False)
        )
        vx, vll, vlp, vlj, vlq, vrc, vesss = [], [], [], [], [], [], []
        for j in range(r_scr):
            xb = sfn(n_per, seed=self.seed + 101 + j)
            lqb, rcb = lq_fn(xb), [None] * n_per
            llb, lpb, ljb = (
                np.full(n_per, -np.inf),
                np.full(n_per, -np.inf),
                np.zeros(n_per),
            )
            for k in range(n_per):
                ll, lp, lj, rc = self._eval_point(xb[k], use_3d=use_3d, recon=recon)
                if self._last_vess > 0:
                    vesss.append(self._last_vess)
                if np.isfinite(ll) and np.isfinite(lp):
                    llb[k], lpb[k], ljb[k], rcb[k] = ll, lp, lj, rc
            vx.append(xb)
            vll.append(llb)
            vlp.append(lpb)
            vlj.append(ljb)
            vlq.append(lqb)
            vrc.extend(rcb)
            if self.target_ess_count > 0 and j >= 1:
                lw_now = np.concatenate(vlp) + np.concatenate(vll) - np.concatenate(vlq)
                if _ess_lw(lw_now) >= self.target_ess_count:
                    break
        r_used = len(vx)
        vecs, lls, lps = np.vstack(vx), np.concatenate(vll), np.concatenate(vlp)
        ljs, lqs = np.concatenate(vlj), np.concatenate(vlq)
        lws = np.where(
            np.isfinite(lls) & np.isfinite(lps) & np.isfinite(lqs),
            lps + lls - lqs,
            -np.inf,
        )
        lz, lze = _scramble_logz(lws, r_used, n_per)
        mode, fb, max_dl = self.exact_verify_mode, False, 0.0
        ok_w = np.nonzero(np.isfinite(lws))[0]
        if getattr(m, "_eim_active", False) and mode != "none" and len(ok_w):
            do_a = mode == "mode_a"
            if mode == "mode_b":
                pw = np.exp(lws[ok_w] - float(np.max(lws[ok_w])))
                n_au = min(len(ok_w), self.exact_verify_audit_samples)
                cdf = np.cumsum(pw) / float(np.sum(pw))
                u_s = (np.arange(n_au) + self._rng.random()) / n_au
                au, dls = ok_w[np.clip(np.searchsorted(cdf, u_s), 0, len(ok_w) - 1)], []
                prev_frz = bool(getattr(em, "freeze_sky_cache", False)) if em else False
                if em is not None:
                    em.freeze_sky_cache = True
                try:
                    for i in au:
                        sd = self._rng.integers(1 << 30)
                        u_e = (
                            _sob(
                                4 if use_3d else 5,
                                self.k_ext if use_3d else em.n_rqmc,
                                sd,
                            )
                            if (use_3d or em)
                            else None
                        )
                        ll_ex = self._eval_point(
                            vecs[i], use_3d=use_3d, u_ext=u_e, use_eim=False
                        )[0]
                        ll_im = (
                            self._eval_point(
                                vecs[i], use_3d=use_3d, u_ext=u_e, use_eim=True
                            )[0]
                            if (use_3d or em)
                            else lls[i]
                        )
                        if np.isfinite(ll_ex + ll_im):
                            dls.append(ll_ex - ll_im)
                finally:
                    if em is not None:
                        em.freeze_sky_cache = prev_frz
                if dls:
                    dl_a = np.asarray(dls, float)
                    max_dl, wa = float(np.max(np.abs(dl_a))), np.exp(dl_a - max(dls))
                    bad = (_pareto_k(wa) > 0.7 and float(np.ptp(dl_a)) > 1.0) or _ess(
                        wa
                    ) < 0.50 * len(wa)
                    if bad or float(np.quantile(np.abs(dl_a), 0.98)) > 1.0:
                        fb = do_a = True
                    else:
                        lz += float(logsumexp(dl_a) - math.log(len(dl_a)))
            if do_a:
                m.clear_eim_roq()
                for i in ok_w:
                    ll, lp, lj, rc = self._eval_point(
                        vecs[i], use_3d=use_3d, recon=recon, use_eim=False
                    )
                    if np.isfinite(ll) and np.isfinite(lp):
                        lls[i], lps[i], ljs[i], vrc[i], lws[i] = (
                            ll,
                            lp,
                            lj,
                            rc,
                            lp + ll - lqs[i],
                        )
                lz, lze = _scramble_logz(lws, r_used, n_per)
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
            for k in vrc[idx[0]] if recon and vrc[idx[0]] else ():
                samp.setdefault(k, np.array([vrc[i][k] for i in idx], float))
            self._samples = samp
        t_r, t_m = time.perf_counter() - t0, float(getattr(m, "_setup_time_s", 0.0))
        self._telemetry = {
            "ess": _ess(wn) if len(wn) else 0.0,
            "pareto_k": _pareto_k(wn) if len(wn) else 0.0,
            "exact_verify_mode": mode,
            "log_evidence": float(lz),
            "log_evidence_err": float(lze),
            "n_likelihood_evals": int(self._n_likelihood_evals),
            "wall_time_s": t_r,
            "wall_model_setup_s": t_m,
            "wall_sampling_s": t_m + t_r,
            "dag_cut_s": dag_cut_s,
            "dag_io_ms": dag_io_ms,
            "vess_ext_med": float(np.median(vesss)) if vesss else 0.0,
            "mode_a_fallback": bool(fb),
            "mode_b_max_dl": max_dl,
            **getattr(self, "_amis_info", {}),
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
