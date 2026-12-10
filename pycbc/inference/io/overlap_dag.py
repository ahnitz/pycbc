# Copyright (C) 2026  Alex Nitz
"""Parameter-agnostic dual-mode overlap_dag_v1 HDF5 schema, builder, and cut."""

import json
import math
import os
import time
from collections import namedtuple
from contextlib import nullcontext

import h5py
import numpy as np
from scipy.ndimage import maximum_filter1d

from pycbc.conversions import tau0_from_mass1_mass2
from pycbc.psd.analytical import aLIGOZeroDetHighPower
from pycbc.waveform import FailedWaveformError, get_fd_waveform_sequence
from pycbc.waveform import parameters as wp

_EX = {"distance", "coa_phase", "inclination", "approximant", "f_lower", "f_final"}
_WFK = tuple(sorted(set(wp.fd_waveform_params) - _EX - {"delta_f"}))
_ALIGNED_APPS = frozenset(
    (
        "TaylorF2",
        "IMRPhenomXAS",
        "IMRPhenomD",
        "IMRPhenomD_NRTidal",
        "IMRPhenomD_NRTidalv2",
    )
)
DAGCutResult = namedtuple(
    "DAGCutResult",
    "halo_idx leaf_ll leaf_r2 leaf_mass leaf_mu leaf_L leaf_params n_total_leaves "
    "n_eval_cut n_surv_raw n_surv_halo sky_ra sky_dec sky_probs t_cut_s",
)
_OPT = (
    "leaf_mu leaf_L_tril leaf_point_offset leaf_total_counts leaf_map_mass "
    "leaf_point_logp leaf_gmm_w leaf_gmm_mu leaf_gmm_L_tril"
).split()
_REQ = ("leaf_prior_mass", "leaf_neighbors", "leaf_neighbor_offset")
_LVA = ("f_low_eval", "match_threshold", "descent_radius")
_FA = ("f_lower", "f_high", "bank_inclination")
_SA = ("approximant", "waveform_transforms_ini", "map_prior_ini")


def resolve_params(part, samp_tr=None, wf_tr=None, defs=None, static_p=None):
    """Resolve parameter dicts through PyCBC sampling/waveform transforms."""
    n, defs = len(next(iter(part.values()))), defs or {}
    st = {k: np.asarray(v, float) for k, v in part.items()}
    ts = list(getattr(samp_tr, "sampling_transforms", ())) + list(wf_tr or ())
    for _ in range(4):
        n0 = len(st)
        for t in ts:
            ins = {
                str(x)
                for x in (getattr(t, "inputs", None) or getattr(t, "_inputs", ()))
            }
            outs = {
                str(x)
                for x in (getattr(t, "outputs", None) or getattr(t, "_outputs", ()))
            }
            for s, d, rev in ((ins, outs, False), (outs, ins, True)):
                if (
                    s
                    and not d <= st.keys()
                    and (s & st.keys())
                    and s <= st.keys() | defs.keys()
                ):
                    fn = t.inverse_transform if rev else t.transform
                    inp = {k: st[k] if k in st else np.full(n, defs[k]) for k in s}
                    try:
                        for k, v in fn(inp).items():
                            st.setdefault(str(k), np.asarray(v, float))
                    except (KeyError, ValueError, NotImplementedError):
                        pass
        if len(st) == n0:
            break
    for k, v in (static_p or {}).items():
        if k not in st and isinstance(v, (int, float, np.floating)):
            st[k] = np.full(n, float(v))
    return st


def _psd_sqw(psd, fk):
    psd = aLIGOZeroDetHighPower(16385, 0.125, float(fk[0])) if psd is None else psd
    sf = getattr(psd, "sample_frequencies", None)
    xs = np.arange(len(psd)) * float(psd.delta_f) if sf is None else sf.numpy()
    sn = psd(fk) if callable(psd) else np.interp(fk, xs, psd.numpy())
    return np.sqrt(4.0 * np.gradient(fk) / np.maximum(np.asarray(sn, float), 1e-60))


def _gen_wf(pd, n, fk, sqw, approx, inc=0.0, mask=None):
    skip = set()
    if approx in _ALIGNED_APPS:
        skip.update(("spin1x", "spin1y", "spin2x", "spin2y"))
        inc = 0.0
    if approx in ("IMRPhenomXAS", "IMRPhenomD"):
        skip.update(("lambda1", "lambda2"))
    V, keys = (
        np.empty((n, len(fk)), complex),
        [k for k in _WFK if k in pd and k not in skip],
    )
    b = dict(
        approximant=approx,
        inclination=float(inc),
        coa_phase=0.0,
        distance=100.0,
        sample_points=fk,
        f_ref=20.0,
    )
    for i in range(n):
        v = get_fd_waveform_sequence(**{**b, **{k: float(pd[k][i]) for k in keys}})[0]
        v = v.numpy() * sqw * (1.0 if mask is None else mask)
        V[i] = v / math.sqrt(max(float(np.vdot(v, v).real), 1e-300))
    return V


class OverlapDAG:
    """Zero-hardcoded-parameter loader/saver for overlap_dag_v1 HDF5 files."""

    def __init__(self, **kw):
        self.__dict__.update(kw)
        self.param_names, self.n_levels = list(self.param_names), len(self.levels)

    @property
    def has_leaf_points(self):
        lp = getattr(self, "leaf_points", None) is not None
        lo = getattr(self, "leaf_point_offset", None) is not None
        return bool(getattr(self, "_has_csr_disk", False) or (lp and lo))

    @classmethod
    def load(cls, path):
        with h5py.File(path, "r") as f:
            fa, lvs = f.attrs, []
            if str(fa.get("dag_format", "")) != "overlap_dag_v1":
                raise ValueError(f"{path}: bad dag_format")
            for d in range(int(fa["n_levels"])):
                g = f[f"level_{d}"]
                lv = {k: float(g.attrs[k]) for k in _LVA}
                for k in ("params", "parents", "parent_offset"):
                    if k in g:
                        lv[k] = g[k][:].astype("f8" if k == "params" else "i8")
                lvs.append(lv)
            kw = {k: (f[k][:] if k in f else None) for k in _OPT}
            kw.update({k: f[k][:].astype("f8" if "mass" in k else "i8") for k in _REQ})
            kw.update({k: float(fa.get(k, 0.0)) for k in _FA})
            kw.update({k: None if k not in fa else str(fa[k]) for k in _SA})
            return cls(
                **kw,
                param_names=json.loads(fa["param_names"]),
                levels=lvs,
                leaf_points=None,
                seed=int(fa.get("seed", 0)),
                path=path,
                _has_csr_disk="leaf_points" in f,
            )

    def save(self, path):
        if dn := os.path.dirname(path):
            os.makedirs(dn, exist_ok=True)
        dt = dict(params="f4", parents="u4", leaf_points="f4", leaf_neighbors="u4")
        with h5py.File(path, "w") as f:
            fa = f.attrs
            fa["dag_format"], fa["param_names"] = (
                "overlap_dag_v1",
                json.dumps(self.param_names),
            )
            for k in ("approximant", *_FA, "n_levels", "seed"):
                fa[k] = getattr(self, k, 0)
            for k in _SA[1:]:
                if (v := getattr(self, k, None)) is not None:
                    fa[k] = str(v)
            for d, lv in enumerate(self.levels):
                g = f.create_group(f"level_{d}")
                g.attrs.update({k: float(lv[k]) for k in _LVA})
                for k in ("params", "parents", "parent_offset"):
                    if k in lv:
                        g.create_dataset(k, data=np.asarray(lv[k], dt.get(k, "u8")))
            for k in (*_REQ, *_OPT, "leaf_points"):
                if (v := getattr(self, k, None)) is not None:
                    df = "u8" if "offset" in k else ("f8" if "mass" in k else None)
                    a = np.asarray(v, tp) if (tp := dt.get(k, df)) else v
                    ch = (
                        (min(4096, len(a)), a.shape[1])
                        if k == "leaf_points" and len(a)
                        else (
                            (min(4096, len(a)),)
                            if k == "leaf_point_logp" and len(a)
                            else None
                        )
                    )
                    f.create_dataset(k, data=a, chunks=ch)
        self.path = path
        return path

    def unpack_leaf_chol(self, idx):
        d = len(self.param_names)
        if getattr(self, "leaf_L_tril", None) is None:
            return np.broadcast_to(np.eye(d), (len(idx), d, d)).copy()
        out, ti = np.zeros((len(idx), d, d)), np.tril_indices(d)
        out[:, ti[0], ti[1]] = self.leaf_L_tril[idx]
        return out

    def read_leaf_points(self, leaf_ids, return_offsets=False):
        """Coalesced contiguous hyperslab reader for surviving leaf pools."""
        if not self.has_leaf_points:
            raise ValueError("OverlapDAG has no leaf_points")
        ids, d_dag = np.asarray(leaf_ids, "i8"), len(self.param_names)
        if not len(ids):
            e = np.empty((0, d_dag), "f4")
            return (e, np.zeros(1, "i8"), None) if return_offsets else e
        offs, ord_i = self.leaf_point_offset, np.argsort(ids)
        hs, sl = ids[ord_i], [None] * len(ids)
        mem = getattr(self, "leaf_points", None) is not None
        with nullcontext() if mem else h5py.File(self.path, "r") as f:
            ds, i = self.leaf_points if mem else f["leaf_points"], 0
            while i < len(hs):
                p0, j = int(offs[int(hs[i])]), i + 1
                while j < len(hs) and offs[int(hs[j])] == offs[int(hs[j - 1]) + 1]:
                    j += 1
                blk = ds[p0 : int(offs[int(hs[j - 1]) + 1])]
                for k in range(i, j):
                    lk = int(hs[k])
                    a, b = int(offs[lk]) - p0, int(offs[lk + 1]) - p0
                    sl[int(ord_i[k])] = blk[a:b]
                i = j
        oo = np.r_[0, np.cumsum([len(s) for s in sl])].astype("i8")
        pts = np.concatenate(sl, 0)
        return (pts, oo, None) if return_offsets else pts


def _t0_est(d, f=20.0, hm=True, n=0):
    if not hm:
        return np.zeros(n)
    mt = np.maximum(d["mass1"] + d["mass2"], 1e-6)
    e = np.maximum(d["mass1"] * d["mass2"] / (mt * mt), 1e-6)
    c0 = 256.0 * (math.pi * max(f, 5.0)) ** (8 / 3)
    return 5.0 / (c0 * (4.92549e-6 * mt * e**0.6) ** (5 / 3))


def _csr(rows):
    flat = np.asarray([x for r in rows for x in r], "u4")
    return flat, np.r_[0, np.cumsum([len(r) for r in rows])].astype("u8")


def _wov(Vr, t0r, t0q, dw, vq, E):
    lo = int(np.searchsorted(t0r, t0q - dw)) if np.isfinite(dw) else 0
    hi = int(np.searchsorted(t0r, t0q + dw, "right")) if np.isfinite(dw) else len(t0r)
    if hi <= lo:
        return lo, ()
    return lo, np.abs((Vr[lo:hi].conj() * vq[None]) @ E).max(1)


def _match_rows(Vq, t0q, Vr, t0r, E, dw, thr, skip_self=False):
    rows = []
    for i in range(len(Vq)):
        lo, ov = _wov(Vr, t0r, t0q[i], dw, Vq[i], E)
        if skip_self and len(ov) > 1:
            ov[i - lo] = -1.0
            top = np.argsort(ov)[-min(10, len(ov) - 1) :]
            rows.append((lo + top[ov[top] >= thr]).tolist())
        elif skip_self:
            rows.append([])
        elif len(ov):
            hi = np.nonzero(ov >= thr)[0]
            rows.append((lo + hi).tolist() if len(hi) else [lo + int(np.argmax(ov))])
        else:
            rows.append([int(np.clip(lo, 0, len(t0r) - 1))])
    return rows


def _chol_local_floor(cov, fallback_diag=None):
    """Cholesky with leaf-local eigenvalue flooring and jitter fallback."""
    sym = 0.5 * (cov + cov.T)
    if fallback_diag is not None:
        sym = sym + np.diag(np.asarray(fallback_diag, float))
    ev, vc = np.linalg.eigh(sym)
    ev_fl = np.maximum(ev, 1e-12 * max(float(np.max(ev)), 1e-12))
    spd = (vc * ev_fl[None, :]) @ vc.T
    try:
        return np.linalg.cholesky(spd)
    except np.linalg.LinAlgError:
        d = cov.shape[0]
        jit = 1e-9 * max(float(np.max(ev)), 1e-12) * np.eye(d)
        return np.linalg.cholesky(spd + jit)


def _fit_leaf_gmm(pts_l, K, rng, gvar=None):
    """Fit a K-component local Gaussian mixture to a leaf's routed points."""
    X = np.asarray(pts_l, float)
    n, d = X.shape
    n_tril = (d * (d + 1)) // 2
    ti = np.tril_indices(d)
    w = np.zeros(K, "f4")
    mu = np.zeros((K, d), "f4")
    Lt = np.zeros((K, n_tril), "f4")
    rank_def = n <= d + 1
    fb = (
        1e-4 * np.maximum(np.asarray(gvar, float), 1e-12)
        if (rank_def and gvar is not None)
        else (1e-4 * np.ones(d) if rank_def else None)
    )
    if n < 8 or K <= 1:
        m0 = np.mean(X, axis=0) if n else np.zeros(d)
        cov = np.atleast_2d(np.cov(X, rowvar=False)) if n >= 2 else np.zeros((d, d))
        L0 = _chol_local_floor(cov, fallback_diag=fb)
        w[0], mu[0], Lt[0] = 1.0, m0.astype("f4"), L0[ti].astype("f4")
        return w, mu, Lt

    k_eff = min(K, max(1, n // 8))
    mu_l = np.mean(X, axis=0)
    sd_l = np.maximum(np.std(X, axis=0), 1e-8)
    Xs = (X - mu_l) / sd_l
    C_leaf = np.atleast_2d(np.cov(Xs, rowvar=False)) + 1e-6 * np.eye(d)
    if k_eff == 1:
        L_p = _chol_local_floor(
            np.atleast_2d(np.cov(X, rowvar=False)) * 1.04, fallback_diag=fb
        )
        w[0], mu[0], Lt[0] = 1.0, mu_l.astype("f4"), L_p[ti].astype("f4")
        return w, mu, Lt

    c_idx = [int(rng.integers(n))]
    for _ in range(1, k_eff):
        d2 = np.min(
            np.sum((Xs[:, None, :] - Xs[c_idx][None, :, :]) ** 2, axis=-1), axis=1
        )
        s_d2 = float(np.sum(d2))
        pr = d2 / s_d2 if s_d2 > 1e-30 else None
        c_idx.append(int(rng.choice(n, p=pr)))
    reg = 0.015 * C_leaf + 1e-6 * np.eye(d)
    ak = np.full(k_eff, 1.0 / k_eff)
    mk = Xs[c_idx].copy()
    Ck = np.broadcast_to(0.5 * C_leaf + reg, (k_eff, d, d)).copy()
    for _ in range(12):
        log_p = np.empty((n, k_eff))
        for c in range(k_eff):
            Lc = _chol_local_floor(Ck[c] + 1e-8 * np.eye(d))
            z = np.linalg.solve(Lc, (Xs - mk[c]).T).T
            log_p[:, c] = (
                math.log(max(float(ak[c]), 1e-12))
                - 0.5 * (d * math.log(2.0 * math.pi) + np.sum(z * z, axis=1))
                - float(np.sum(np.log(np.maximum(np.diag(Lc), 1e-30))))
            )
        m_lp = np.max(log_p, axis=1, keepdims=True)
        lse = m_lp + np.log(np.sum(np.exp(log_p - m_lp), axis=1, keepdims=True))
        resp = np.exp(log_p - lse)
        nk = np.maximum(np.sum(resp, axis=0), 1e-6)
        ak = nk / n
        for c in range(k_eff):
            if nk[c] < d + 2.0:
                mk[c], Ck[c] = np.zeros(d), C_leaf + reg
            else:
                rc = resp[:, c : c + 1]
                mk[c] = np.sum(rc * Xs, axis=0) / nk[c]
                df = Xs - mk[c]
                Ck[c] = ((df * rc).T @ df) / nk[c] + reg
    ak = ak / max(float(np.sum(ak)), 1e-30)
    w[:k_eff] = ak.astype("f4")
    for c in range(k_eff):
        mu[c] = (mu_l + mk[c] * sd_l).astype("f4")
        C_phys = (Ck[c] * sd_l[:, None]) * sd_l[None, :] * 1.04
        L_p = _chol_local_floor(C_phys)
        Lt[c] = L_p[ti].astype("f4")
    return w, mu, Lt


def build_overlap_dag(prior, pnames, approx, f_lo, f_hi, psd, specs, **kw):
    """Build parameter-name-agnostic overlap_dag_v1 from prior + specs."""
    inc, seed = float(kw.get("bank_inclination", 0.0)), int(kw.get("seed", 0))
    n_st, st_pts = int(kw.get("n_stream", 100_000)), bool(kw.get("store_leaf_points"))
    gmm_k = int(kw.get("gmm_components", 0 if st_pts else 4))
    need_pts = st_pts or gmm_k > 1
    mx_p, rng = int(kw.get("max_points_per_leaf", 2000)), np.random.default_rng(seed)
    pnames, d_dag = list(pnames), len(pnames)
    n_pool = max(20_000, max(nc for _, _, nc in specs) * 2)
    s_tr, w_tr = kw.get("sampling_transforms"), kw.get("waveform_transforms")
    stp = kw.get("static_params")

    def _draw(m):
        rb = prior.rvs(m)
        return resolve_params({k: rb[k] for k in rb.dtype.names}, s_tr, w_tr, None, stp)

    pool = _draw(n_pool)
    hm, wfk = ("mass1" in pool and "mass2" in pool), [k for k in _WFK if k in pool]
    t0p = _t0_est(pool, f_lo, hm, n_pool)
    wc = np.maximum(t0p / np.median(t0p), 0.05) ** 0.75 if hm else np.ones(n_pool)
    wc, levs = wc / float(np.sum(wc)), []
    fk = np.geomspace(min(float(f) for f, _, _ in specs), min(float(f_hi), 640.0), 128)
    sqw = _psd_sqw(psd, fk)
    E = np.exp((2j * math.pi) * np.outer(fk, np.linspace(-0.025, 0.025, 13)))
    for flo, mth, nc in specs:
        idx = rng.choice(n_pool, size=min(int(nc), n_pool), replace=False, p=wc)
        pm = np.column_stack([pool[p][idx] for p in pnames])
        wfd = {k: pool[k][idx] for k in wfk}
        t0 = _t0_est(wfd, max(flo, 20.0), hm, len(pm))
        oc, mk = np.argsort(t0) if hm else np.arange(len(pm)), (fk >= flo).astype(float)
        wd = {k: v[oc] for k, v in wfd.items()}
        Vc = _gen_wf(wd, len(pm), fk, sqw, approx, inc, mk)
        dw = max(0.45, 2.8 * math.sqrt(max(0.0, 1 - mth))) if hm else np.inf
        keep, bV, bt0, nb = [], np.empty((len(pm), 128), complex), np.empty(len(pm)), 0
        for i in range(len(pm)):
            ov = _wov(bV[:nb], bt0[:nb], t0[oc[i]], dw, Vc[i], E)[1] if nb else ()
            if not (len(ov) and float(np.max(ov)) >= mth):
                keep.append(i)
                bV[nb], bt0[nb], nb = Vc[i], t0[oc[i]], nb + 1
        sel = oc[np.asarray(keep, int)]
        ws, bv, bt = {k: wfd[k][sel] for k in wfk}, bV[:nb], bt0[:nb]
        levs.append((flo, mth, pm[sel].astype("f4"), ws, bv, bt, mk))

    pars = [None] * len(levs)
    ch_of = [[[] for _ in range(len(lv[2]))] for lv in levs[:-1]]
    for d in range(1, len(levs)):
        pl, cl, ml = levs[d - 1], levs[d], max(0.30, levs[d - 1][1] - 0.07)
        dw = max(0.55, 3.4 * math.sqrt(max(0, 1 - ml))) if hm else np.inf
        t0c = _t0_est(cl[3], max(pl[0], 20.0), hm, len(cl[2]))
        Vc_p = cl[4] * pl[6][None]
        Vc_p /= np.sqrt(np.maximum(np.sum(np.abs(Vc_p) ** 2, 1), 1e-300))[:, None]
        links = _match_rows(Vc_p, t0c, pl[4], pl[5], E, dw, ml)
        for i, row in enumerate(links):
            for p in row:
                ch_of[d - 1][int(p)].append(i)
        pars[d] = _csr(links)
    ch_of, llv = [[np.asarray(r, "i8") for r in g] for g in ch_of], levs[-1]
    nl_r, pb, lb = len(llv[2]), [], []
    cnt, sx = np.zeros(nl_r, "i8"), np.zeros((nl_r, d_dag))
    sxx = np.zeros((nl_r, d_dag, d_dag))
    dt0 = max(0.65, 3.5 * math.sqrt(max(0, 1 - levs[0][1]))) if hm else np.inf
    Vr = [lv[4] for lv in levs]
    for off_s in range(0, n_st, 4000):
        ab = _draw(bs := min(4000, n_st - off_s))
        Xb = np.column_stack([ab[p] for p in pnames])
        wfb, lids = {k: ab[k] for k in wfk}, np.empty(bs, "i8")
        t0b = _t0_est(wfb, max(levs[0][0], 20.0), hm, bs)
        Vq = _gen_wf(wfb, bs, fk, sqw, approx, inc, llv[6])
        for k in range(bs):
            n0 = len(levs[0][2])
            lo0 = int(np.searchsorted(levs[0][5], t0b[k] - dt0)) if hm else 0
            hi0 = int(np.searchsorted(levs[0][5], t0b[k] + dt0, "right")) if hm else n0
            cand = np.arange(lo0, hi0) if hi0 > lo0 else np.array([min(lo0, n0 - 1)])
            for dlv in range(len(levs)):
                ov = np.abs((Vr[dlv][cand].conj() * Vq[k][None]) @ E).max(1)
                if dlv == len(levs) - 1:
                    lids[k] = int(cand[int(np.argmax(ov))])
                else:
                    top = cand[np.argsort(ov)[-min(4, len(cand)) :]]
                    nxt = np.unique(np.concatenate([ch_of[dlv][int(p)] for p in top]))
                    cand = nxt if len(nxt) else cand
        np.add.at(cnt, lids, 1)
        np.add.at(sx, lids, Xb)
        np.add.at(sxx, lids, Xb[:, :, None] * Xb[:, None, :])
        if need_pts:
            pb.append(Xb.astype("f4"))
            lb.append(lids)
    keep, remap = np.nonzero(cnt > 0)[0], np.full(nl_r, -1, "i8")
    remap[keep] = np.arange(len(keep), dtype="i8")
    nl, p_fin, t0_lk, V_lk = len(keep), llv[2][keep], llv[5][keep], llv[4][keep]
    if pars[-1] is not None:
        op, oo = pars[-1]
        pars[-1] = _csr([op[oo[oi] : oo[oi + 1]].tolist() for oi in keep])
    ck, mu = cnt[keep].astype(float), sx[keep] / cnt[keep, None]
    mass, gvar = ck / float(np.sum(ck)), np.maximum(np.var(mu, axis=0), 1e-8)
    dwn = max(0.50, 3.0 * math.sqrt(max(0.0, 1.0 - llv[1]))) if hm else np.inf
    nbrs = _match_rows(V_lk, t0_lk, V_lk, t0_lk, E, dwn, max(0.6, llv[1] - 0.14), 1)
    ti, (nbr_f, nbr_o) = np.tril_indices(d_dag), _csr(nbrs)
    ci = sxx[keep] / ck[:, None, None] - mu[:, :, None] * mu[:, None, :]
    sym_c = 0.5 * (ci + ci.swapaxes(1, 2))
    sym_c[ck <= d_dag + 1] += 1e-4 * np.diag(gvar)
    ev, vc = np.linalg.eigh(sym_c)
    ev_fl = np.maximum(ev, 1e-12 * np.maximum(ev[:, -1:], 1e-12))
    L = np.linalg.cholesky((vc * ev_fl[:, None, :]) @ vc.swapaxes(1, 2))
    lp_p = lp_o = lp_c = lp_m = gmm_w = gmm_mu = gmm_lt = None
    if need_pts:
        ap, al = np.vstack(pb), remap[np.concatenate(lb)]
        ol = np.argsort(al, kind="mergesort")
        ap, lp_c_mem = ap[ol], np.bincount(al[ol], minlength=nl).astype("u8")
        ro = np.r_[0, np.cumsum(lp_c_mem)].astype("u8")
        if gmm_k > 1:
            n_tril = (d_dag * (d_dag + 1)) // 2
            gmm_w = np.zeros((nl, gmm_k), "f4")
            gmm_mu = np.zeros((nl, gmm_k, d_dag), "f4")
            gmm_lt = np.zeros((nl, gmm_k, n_tril), "f4")
            for li in range(nl):
                gmm_w[li], gmm_mu[li], gmm_lt[li] = _fit_leaf_gmm(
                    ap[int(ro[li]) : int(ro[li + 1])], gmm_k, rng, gvar=gvar
                )
        if st_pts:
            lp_c = lp_c_mem
            lp_m = lp_c / float(len(ap))
            kc = np.minimum(lp_c, mx_p).astype("u8") if mx_p > 0 else lp_c
            lp_o = np.r_[0, np.cumsum(kc)].astype("u8")
            sel = [np.arange(int(ro[i]), int(ro[i] + kc[i])) for i in np.nonzero(kc)[0]]
            lp_p = ap[np.concatenate(sel)] if sel else np.empty((0, d_dag), "f4")
    hlv = []
    for d, v in enumerate(levs):
        hd = dict(f_low_eval=float(v[0]), match_threshold=float(v[1]))
        hd["descent_radius"] = float(v[1])
        hd["params"] = p_fin if d == len(levs) - 1 else v[2]
        if d > 0:
            hd.update(parents=pars[d][0], parent_offset=pars[d][1])
        hlv.append(hd)
    ltr = np.ascontiguousarray(L[:, ti[0], ti[1]], "f4")
    dk = (
        "param_names approximant f_lower f_high levels leaf_prior_mass leaf_neighbors "
        "leaf_neighbor_offset leaf_mu leaf_L_tril leaf_points leaf_point_offset "
        "leaf_total_counts leaf_map_mass leaf_gmm_w leaf_gmm_mu leaf_gmm_L_tril "
        "seed bank_inclination map_prior_ini waveform_transforms_ini"
    ).split()
    dv = (
        pnames,
        approx,
        f_lo,
        f_hi,
        hlv,
        mass,
        nbr_f,
        nbr_o,
        mu,
        ltr,
        lp_p,
        lp_o,
        lp_c,
        lp_m,
        gmm_w,
        gmm_mu,
        gmm_lt,
        seed,
        inc,
        kw.get("map_prior_ini"),
        kw.get("waveform_transforms_ini"),
    )
    return OverlapDAG(**dict(zip(dk, dv, strict=True)))


def make_non_aliased_tier0_scorer(model, dag=None):
    """5-band strided IFFT non-aliased (2, 2) Tier-0 scorer for DAG cuts."""
    if not (
        hasattr(model, "data")
        and hasattr(model, "psds")
        and getattr(model, "ifos", None)
    ):
        return None
    s_tr, w_tr = (
        getattr(model, "sampling_transforms", None),
        getattr(model, "waveform_transforms", None),
    )
    stp = getattr(model, "static_params", None) or {}
    pr = model.prior_rvs(size=128)
    prd = resolve_params({k: pr[k] for k in pr.dtype.names}, s_tr, w_tr, None, stp)
    if not ("mass1" in prd and "mass2" in prd):
        return None
    ifos = list(model.ifos)
    df0, n_f = float(model.data[ifos[0]].delta_f), len(model.data[ifos[0]])
    kmin_d, kmax_d = getattr(model, "kmin", {}), getattr(model, "kmax", {})
    f_lo = max(
        float(getattr(dag, "f_lower", 20.0) or 20.0),
        *(float(kmin_d.get(i, 0)) * float(model.data[i].delta_f) for i in ifos),
    )
    f_hi = min(
        float(getattr(dag, "f_high", 640.0) or 640.0),
        (n_f - 1) * df0,
        640.0,
        *(float(kmax_d.get(i, n_f - 1)) * float(model.data[i].delta_f) for i in ifos),
    )
    if f_hi <= f_lo + 4.0 * df0:
        return None
    m1, m2 = (
        np.maximum(prd["mass1"], prd["mass2"]),
        np.minimum(prd["mass1"], prd["mass2"]),
    )
    mc_min = max(
        0.3, float(np.min((m1 * m2) ** 0.6 / np.maximum(m1 + m2, 1e-6) ** 0.2))
    )
    q_max = max(1.0, float(np.quantile(m1 / np.maximum(m2, 1e-6), 0.99)))
    m2_m = mc_min * ((1.0 + q_max) ** 0.2) / (q_max**0.6)
    tcd = getattr(model, "marginalized_extrinsic_priors", {}).get("tc")
    tb = (
        getattr(tcd, "bounds", {}).get("tc", (-0.15, 0.15))
        if tcd is not None
        else (-0.15, 0.15)
    )
    tc_lo, tc_hi = float(tb[0]) - 0.03, float(tb[1]) + 0.03
    tc_mid, tc_hw = 0.5 * (tc_lo + tc_hi), max(0.05, 0.5 * (tc_hi - tc_lo))
    T_obs, n_tf, freqs_f = 1.0 / df0, max(2, 2 * (n_f - 1)), np.arange(n_f) * df0
    dt_f, t_grid = (
        T_obs / n_tf,
        np.arange(-tc_hw, tc_hw + 1e-9, min(1.0 / 2048.0, tc_hw / 16.0)),
    )
    d_sh, psd_arr = [], []
    for ifo in ifos:
        ds, ps = model.data[ifo], model.psds[ifo]
        fa = np.arange(len(ds)) * float(ds.delta_f)
        dv = (
            ds.numpy()
            if (len(ds) == n_f and abs(float(ds.delta_f) - df0) < 1e-12)
            else np.interp(freqs_f, fa, ds.numpy())
        )
        d_sh.append(
            dv
            * np.exp(
                (2j * math.pi) * freqs_f * (tc_mid - float(getattr(ds, "epoch", 0.0)))
            )
        )
        pa = np.arange(len(ps)) * float(ps.delta_f)
        psd_arr.append(
            ps.numpy()
            if (len(ps) == n_f and abs(float(ps.delta_f) - df0) < 1e-12)
            else np.interp(freqs_f, pa, ps.numpy())
        )
    bands, fk_p, off = [], [], 0
    for b0, b1 in (
        (20.0, 38.0),
        (38.0, 70.0),
        (70.0, 130.0),
        (130.0, 260.0),
        (260.0, 640.0),
    ):
        a0, a1 = max(b0, f_lo), min(b1, f_hi)
        if a1 <= a0 + 2.0 * df0:
            continue
        ks_a = np.arange(
            int(math.ceil((a0 + df0) / df0)), min(n_f, int(math.floor(a1 / df0)) + 1)
        )
        if len(ks_a) < 2:
            continue
        t_ch = max(
            0.0,
            tau0_from_mass1_mass2(q_max * m2_m, m2_m, a0)
            - tau0_from_mass1_mass2(q_max * m2_m, m2_m, a1),
        )
        stride = max(1, int(T_obs / min(T_obs, max(1.5, t_ch + 2.0 * tc_hw + 0.8))))
        ks = ks_a[::stride] if len(ks_a[::stride]) >= 2 else ks_a
        stride = 1 if len(ks) == len(ks_a) else stride
        fb, dfb = freqs_f[ks], df0 * stride
        nf = 1 << max(
            7, int(math.ceil(math.log2(max(2.2 * (fb[-1] - fb[0]) / dfb, len(ks) * 2))))
        )
        dt_b, dw, wb = (
            (1.0 / dfb) / nf,
            np.empty((len(ifos), len(ks)), complex),
            np.empty((len(ifos), len(ks))),
        )
        n_po = min(n_tf // 2, int(math.ceil((tc_hw + 0.08) / dt_f)))
        n_pr = max(0, min(n_tf - n_po, int(round(min(T_obs, 1.0 / dfb) / dt_f)) - n_po))
        wt = np.zeros(n_tf)
        wt[:n_po] = 1.0
        if n_pr > 0:
            wt[n_tf - n_pr :] = 1.0
        bmask = (np.arange(n_f) >= ks_a[0]) & (np.arange(n_f) <= ks_a[-1])
        for ii in range(len(ifos)):
            wb[ii] = np.where(
                (p := psd_arr[ii][ks]) > 0, 4.0 * dfb / np.maximum(p, 1e-60), 0.0
            )
            dw[ii] = (
                np.fft.rfft(
                    np.fft.irfft(np.where(bmask, d_sh[ii], 0.0), n=n_tf) * wt, n=n_tf
                )[ks]
                if stride > 1
                else d_sh[ii][ks]
            ) * wb[ii]
        mh, km = min(nf // 2 - 1, int(math.ceil(tc_hw / dt_b)) + 3), len(ks) // 2
        iw, tw = (
            np.r_[np.arange(nf - mh, nf), np.arange(0, mh + 1)],
            np.r_[np.arange(-mh, 0), np.arange(0, mh + 1)] * dt_b,
        )
        pt = np.clip(np.searchsorted(tw, t_grid) - 1, 0, len(tw) - 2)
        fk_p.append(fb)
        bands.append(
            (
                slice(off, off + len(ks)),
                dw,
                wb,
                nf,
                iw,
                np.exp((-2j * math.pi) * (fb[km] - fb[0]) * tw),
                np.exp((2j * math.pi) * fb[km] * t_grid),
                pt,
                (t_grid - tw[pt]) / (tw[pt + 1] - tw[pt]),
            )
        )
        off += len(ks)
    if not bands:
        return None
    _aligned_map = {
        "IMRPhenomXPHM": "IMRPhenomXAS",
        "IMRPhenomXPHM-SpinTaylor": "IMRPhenomXAS",
        "IMRPhenomXHM": "IMRPhenomXAS",
        "IMRPhenomPv2": "IMRPhenomD",
        "IMRPhenomPv3HM": "IMRPhenomD",
        "IMRPhenomPv2_NRTidal": "IMRPhenomD_NRTidal",
        "IMRPhenomPv2_NRTidalv2": "IMRPhenomD_NRTidalv2",
    }
    _aligned_apps = _ALIGNED_APPS
    fk = np.concatenate(fk_p)
    dag_app = str(getattr(dag, "approximant", "") or "")
    src_app = str(stp.get("approximant", dag_app or "IMRPhenomXPHM"))
    approx = dag_app if dag_app in _aligned_apps else _aligned_map.get(src_app, src_app)
    zero_xy = approx in _aligned_apps
    drop_lam = approx in ("IMRPhenomXAS", "IMRPhenomD")
    f_ref, cw = (
        float(stp.get("f_ref", f_lo)),
        max(1, int(round(2.0 * 0.023 / (t_grid[1] - t_grid[0]))) | 1),
    )
    inc_def = 0.0 if zero_xy else float(getattr(dag, "bank_inclination", 0.0) or 0.0)

    def _band_r2(Hp, Hc=None):
        n = len(Hp)
        zp = np.zeros((n, len(ifos), len(t_grid)), complex)
        sp2 = np.zeros((n, len(ifos)))
        if Hc is not None:
            zc = np.zeros((n, len(ifos), len(t_grid)), complex)
            sc2 = np.zeros((n, len(ifos)))
            spc = np.zeros((n, len(ifos)), complex)
        for sl, dw, wb, nf, iw, de, pm, pt, ft in bands:
            hp_b = Hp[:, sl]
            sp2 += (np.abs(hp_b) ** 2) @ wb.T
            bp = (np.fft.ifft(hp_b[:, None, :] * dw[None], n=nf, axis=-1) * nf)[
                :, :, iw
            ] * de[None, None]
            zp += (
                bp[:, :, pt] * (1.0 - ft)[None, None]
                + bp[:, :, pt + 1] * ft[None, None]
            ) * pm[None, None]
            if Hc is not None:
                hc_b = Hc[:, sl]
                sc2 += (np.abs(hc_b) ** 2) @ wb.T
                spc += (hc_b * np.conj(hp_b)) @ wb.T
                bc = (np.fft.ifft(hc_b[:, None, :] * dw[None], n=nf, axis=-1) * nf)[
                    :, :, iw
                ] * de[None, None]
                zc += (
                    bc[:, :, pt] * (1.0 - ft)[None, None]
                    + bc[:, :, pt + 1] * ft[None, None]
                ) * pm[None, None]
        det_r2 = (np.abs(zp) ** 2) / np.maximum(sp2[:, :, None], 1e-30)
        dof_ex = 0.0
        if Hc is not None:
            beta = spc / np.maximum(sp2, 1e-30)
            z_orth = zc - beta[:, :, None] * zp
            s_orth = sc2 - (np.abs(spc) ** 2) / np.maximum(sp2, 1e-30)
            act = (s_orth / np.maximum(sc2, 1e-30)) > 1e-4
            r2_c = np.where(
                act[:, :, None],
                (np.abs(z_orth) ** 2) / np.maximum(s_orth[:, :, None], 1e-30),
                0.0,
            )
            det_r2 = det_r2 + r2_c
            dof_ex = 2.0 * np.sum(act, axis=1)
        r2 = np.max(
            np.sum(maximum_filter1d(det_r2, size=cw, axis=2, mode="nearest"), axis=1),
            axis=1,
        )
        return np.maximum(0.0, r2 - dof_ex)

    def _score(pd, _f):
        st = resolve_params(pd, s_tr, w_tr, static_p=stp)
        n, wfk = len(next(iter(st.values()))), [k for k in _WFK if k in st]
        H = np.zeros((n, len(fk)), complex)
        for i in range(n):
            pi = {k: float(st[k][i]) for k in wfk}
            if zero_xy:
                for sk in ("spin1x", "spin1y", "spin2x", "spin2y"):
                    pi[sk] = 0.0
                pi["inclination"] = 0.0
            else:
                pi.setdefault("inclination", inc_def)
            if drop_lam:
                pi.pop("lambda1", None)
                pi.pop("lambda2", None)
            pi["f_ref"] = float(pi.get("f_ref", f_ref))
            try:
                H[i] = np.conj(
                    get_fd_waveform_sequence(
                        approximant=approx,
                        coa_phase=0.0,
                        distance=100.0,
                        sample_points=fk,
                        **pi,
                    )[0].numpy()
                )
            except (FailedWaveformError, RuntimeError, ValueError):
                pass
        r2 = _band_r2(H)
        return (
            0.5 * r2 - 4.0 * np.log(np.maximum(np.sqrt(np.maximum(r2, 0.0)), 1.0)),
            r2,
            None,
        )

    is_hm = getattr(model, "mode_decomposition", False) and (
        getattr(model, "n_active_modes", 1) > 1
        or not getattr(model, "is_aligned_single_stream", True)
    )
    if is_hm and src_app not in _aligned_apps:
        drop_lam_2 = "lambda1" not in stp and src_app.startswith("IMRPhenomX")

        def _score_2pol(pd, _f):
            st = resolve_params(pd, s_tr, w_tr, static_p=stp)
            n, wfk = len(next(iter(st.values()))), [k for k in _WFK if k in st]
            Hp, Hc = np.zeros((n, len(fk)), complex), np.zeros((n, len(fk)), complex)
            for i in range(n):
                pi = {k: float(st[k][i]) for k in wfk}
                pi.setdefault("inclination", math.pi / 3.0)
                if drop_lam_2:
                    pi.pop("lambda1", None)
                    pi.pop("lambda2", None)
                pi["f_ref"] = float(pi.get("f_ref", f_ref))
                try:
                    hp_i, hc_i = get_fd_waveform_sequence(
                        approximant=src_app,
                        coa_phase=0.0,
                        distance=100.0,
                        sample_points=fk,
                        **pi,
                    )
                    Hp[i], Hc[i] = np.conj(hp_i.numpy()), np.conj(hc_i.numpy())
                except (FailedWaveformError, RuntimeError, ValueError):
                    pass
            r2 = _band_r2(Hp, Hc)
            return (
                0.5 * r2 - 4.0 * np.log(np.maximum(np.sqrt(np.maximum(r2, 0.0)), 1.0)),
                r2,
                None,
            )

        _score.leaf_rescore_fn = _score_2pol

    return _score


def cut_dag(
    dag,
    eval_fn,
    loglr_region=20.0,
    dag_cull=True,
    neighbor_hops=1,
    extra_ref=None,
    hm_allowance=None,
    leaf_rescore_fn=None,
):
    """Hierarchical triangle-inequality descent + multi-hop halo expansion."""
    t0, alive, n_eval, rho2_max, sky = time.perf_counter(), None, 0, 0.0, None
    if leaf_rescore_fn is None:
        leaf_rescore_fn = getattr(eval_fn, "leaf_rescore_fn", None)

    def _ev(d_lv, ids, fn=eval_fn):
        nonlocal n_eval
        lv = dag.levels[d_lv]
        pd = {nm: lv["params"][ids, j] for j, nm in enumerate(dag.param_names)}
        for k, v in (extra_ref or {}).items():
            pd.setdefault(k, np.full(len(ids), float(v)))
        res = fn(pd, float(lv["f_low_eval"]))
        n_eval += len(ids)
        if isinstance(res, tuple):
            sd = res[2] if len(res) > 2 else None
            return np.asarray(res[0], float), 0.5 * np.asarray(res[1], float), sd
        va = np.asarray(res, float)
        return va, va, None

    hm_a = 0.04 if hm_allowance is None else float(hm_allowance)
    for d in range(dag.n_levels) if dag_cull else (dag.n_levels - 1,):
        lv, n = dag.levels[d], len(dag.levels[d]["params"])
        if alive is None:
            idx = np.arange(n, dtype="i8")
        else:
            h, po = np.r_[0, np.cumsum(alive[lv["parents"]])], lv["parent_offset"]
            idx = np.nonzero(h[po[1:]] > h[po[:-1]])[0]
        if not len(idx):
            raise RuntimeError(f"cut_dag: level {d} reached 0 nodes")
        vals, ll_r2, sd = _ev(d, idx)
        sky = sd if (d == dag.n_levels - 1 and sd is not None) else sky
        here, med = float(np.nanmax(ll_r2)), float(np.nanmedian(ll_r2))
        rho2_max = max(rho2_max, 2.0 * max(0.0, here - med))
        thr = float(lv["descent_radius"])
        om2 = max(0.0, 1.0 - thr * thr)
        last_lv = d == dag.n_levels - 1
        cut_d = here - (
            0.5 * rho2_max * (om2 + hm_a) + 1.5 * thr * math.sqrt(rho2_max * om2)
        )
        cut_d -= loglr_region if last_lv else 5.5
        if here - med > 9.0:
            cut_d = max(cut_d, med + (5.0 if last_lv else 3.8))
        alive = np.zeros(n, bool)
        alive[idx[ll_r2 >= cut_d]] = True
        last_idx, last_vals, last_r2, last_med = idx, vals, ll_r2, med
    n_tot = len(dag.levels[-1]["params"])
    l_ll, l_r2 = np.full(n_tot, -np.inf), np.full(n_tot, -np.inf)
    l_ll[last_idx], l_r2[last_idx] = last_vals, last_r2
    best_r2 = float(np.nanmax(l_r2))
    r_leaf = float(dag.levels[-1]["match_threshold"])
    om2_l = max(0.0, 1.0 - r_leaf * r_leaf)
    cut_l = best_r2 - loglr_region - 1.5 - 0.5 * rho2_max * (om2_l + hm_a)
    cut_l = max(cut_l, last_med + 4.5) if best_r2 - last_med > 7.5 else cut_l
    passed = np.nonzero(l_r2 >= cut_l)[0]
    if not len(passed):
        passed = np.array([int(last_idx[int(np.argmax(last_r2))])], "i8")
    used_fn = eval_fn
    if leaf_rescore_fn is not None and len(passed) > 40:
        cand_p = passed[np.argsort(l_r2[passed])[::-1][: min(len(passed), 3000)]]
        v2, r2_2, _ = _ev(dag.n_levels - 1, cand_p, fn=leaf_rescore_fn)
        if np.any(np.isfinite(r2_2)):
            l_ll[cand_p], l_r2[cand_p] = v2, r2_2
            best_2, med_2 = float(np.nanmax(r2_2)), float(np.nanmedian(r2_2))
            rho2_2 = max(rho2_max, 2.0 * max(0.0, best_2 - med_2))
            hm_2 = min(hm_a, 0.10)
            cut_2 = best_2 - loglr_region - 1.5 - 0.5 * rho2_2 * (om2_l + hm_2)
            if best_2 - med_2 > 7.5:
                cut_2 = max(cut_2, med_2 + 4.5)
            kept = cand_p[r2_2 >= cut_2]
            passed = kept if len(kept) else cand_p[[int(np.nanargmax(r2_2))]]
            used_fn = leaf_rescore_fn
    halo, front = set(passed.tolist()), set(passed.tolist())
    nbrs, noff = dag.leaf_neighbors, dag.leaf_neighbor_offset
    for _ in range(int(neighbor_hops)):
        front = {nb for lid in front for nb in nbrs[noff[lid] : noff[lid + 1]]} - halo
        halo |= front
    halo_idx = np.array(sorted(halo), "i8")
    miss = (
        halo_idx[~np.isfinite(l_ll[halo_idx])]
        if used_fn is eval_fn
        else np.setdiff1d(halo_idx, cand_p, assume_unique=True)
    )
    if len(miss):
        l_ll[miss], l_r2[miss], _ = _ev(dag.n_levels - 1, miss, fn=used_fn)
    sr, sd, sp = sky if isinstance(sky, tuple) and len(sky) == 3 else (None, None, None)
    lmu = getattr(dag, "leaf_mu", None)
    mu = None if lmu is None else lmu[halo_idx]
    out = (
        halo_idx,
        l_ll[halo_idx],
        l_r2[halo_idx],
        dag.leaf_prior_mass[halo_idx],
        mu,
        dag.unpack_leaf_chol(halo_idx),
        dag.levels[-1]["params"][halo_idx],
        n_tot,
        n_eval,
        len(passed),
        len(halo_idx),
        sr,
        sd,
        sp,
        time.perf_counter() - t0,
    )
    return DAGCutResult(*out)
