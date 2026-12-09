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

from pycbc.waveform import get_fd_waveform_sequence
from pycbc.waveform import parameters as wp

_SK = {"distance", "coa_phase", "inclination", "approximant", "f_lower", "f_final"}
_WFK = tuple(sorted(set(wp.fd_waveform_params) - _SK - {"delta_f"}))
_F = "halo_idx leaf_ll leaf_r2 leaf_mass leaf_mu leaf_L leaf_params n_total_leaves "
_F += "n_eval_cut n_surv_raw n_surv_halo sky_ra sky_dec sky_probs t_cut_s"
DAGCutResult = namedtuple("DAGCutResult", _F)
_OPT = ("leaf_mu", "leaf_L_tril", "leaf_point_offset", "leaf_total_counts")
_OPT += ("leaf_map_mass", "leaf_point_logp")
_LVA = ("f_low_eval", "match_threshold", "descent_radius")


def resolve_params(part, samp_tr=None, wf_tr=None, defs=None, static_p=None):
    """Resolve parameter dicts through PyCBC sampling/waveform transforms."""
    n, defs = len(next(iter(part.values()))), defs or {}
    st = {k: np.asarray(v, float) for k, v in part.items()}
    ts = list(getattr(samp_tr, "sampling_transforms", ())) + list(wf_tr or ())
    for _ in range(4):
        n0 = len(st)
        for t in ts:
            ins = {str(x) for x in getattr(t, "_inputs", getattr(t, "inputs", ()))}
            outs = {str(x) for x in getattr(t, "_outputs", getattr(t, "outputs", ()))}
            for s, d, rev in ((ins, outs, False), (outs, ins, True)):
                if s and not d.issubset(st) and (s & st.keys()):
                    fn = t.inverse_transform if rev else t.transform
                    inp = {k: st.get(k, np.full(n, float(defs.get(k, 0)))) for k in s}
                    try:
                        for k, v in fn(inp).items():
                            st.setdefault(str(k), np.asarray(v, float))
                    except Exception:
                        pass
        if len(st) == n0:
            break
    for k, v in (static_p or {}).items():
        if k not in st and isinstance(v, (int, float, np.floating)):
            st[k] = np.full(n, float(v))
    return st


def _psd_sqw(psd, fk):
    if psd is None or callable(psd):
        x = fk / 215.0
        d0 = 111 * (1 - x**2 + 0.5 * x**4) / (1 + 0.5 * x**2)
        sn = psd(fk) if callable(psd) else 1e-46 * (x**-4.14 - 5 * x**-2 + d0)
    else:
        sf = getattr(psd, "sample_frequencies", None)
        xs = np.arange(len(psd)) * float(psd.delta_f) if sf is None else sf.numpy()
        sn = np.interp(fk, xs, psd.numpy())
    return np.sqrt(4.0 * np.gradient(fk) / np.maximum(np.asarray(sn, float), 1e-60))


def _gen_wf(pd, n, fk, sqw, approx, inc=0.0):
    V, keys = np.empty((n, len(fk)), complex), [k for k in _WFK if k in pd]
    f0 = float(pd["f_ref"][0]) if "f_ref" in pd else 20.0
    b = {"approximant": approx, "inclination": float(inc), "coa_phase": 0.0}
    b.update(distance=100.0, sample_points=fk)
    for i in range(n):
        kw = {**b, **{k: float(pd[k][i]) for k in keys}}
        kw.setdefault("f_ref", f0)
        v = get_fd_waveform_sequence(**kw)[0].numpy() * sqw
        V[i] = v / math.sqrt(max(float(np.vdot(v, v).real), 1e-300))
    return V


class OverlapDAG:
    """Zero-hardcoded-parameter loader/saver for overlap_dag_v1 HDF5 files."""

    def __init__(self, **kw):
        for k, v in kw.items():
            setattr(self, k, v)
        self.param_names, self.n_levels = list(self.param_names), len(self.levels)
        self._has_csr_disk = bool(getattr(self, "_has_csr_disk", False))

    @property
    def has_leaf_points(self):
        pt = getattr(self, "leaf_points", None) is not None
        return self._has_csr_disk or (pt and self.leaf_point_offset is not None)

    @classmethod
    def load(cls, path):
        with h5py.File(path, "r") as f:
            fa, levels = f.attrs, []
            if str(fa.get("dag_format", "")) != "overlap_dag_v1":
                raise ValueError(f"{path}: bad dag_format")
            for d in range(int(fa["n_levels"])):
                g = f[f"level_{d}"]
                lv = {k: float(g.attrs[k]) for k in _LVA}
                lv["params"] = g["params"][:].astype(float)
                if d > 0:
                    lv["parents"] = g["parents"][:].astype("i8")
                    lv["parent_offset"] = g["parent_offset"][:].astype("i8")
                levels.append(lv)
            kw = {k: (f[k][:] if k in f else None) for k in _OPT}
            kw.update(param_names=json.loads(fa["param_names"]), levels=levels)
            for k in ("f_lower", "f_high", "bank_inclination"):
                kw[k] = float(fa.get(k, 0.0))
            for k in ("approximant", "waveform_transforms_ini", "map_prior_ini"):
                kw[k] = None if k not in fa else str(fa[k])
            for k in ("leaf_prior_mass", "leaf_neighbors", "leaf_neighbor_offset"):
                kw[k] = f[k][:].astype("f8" if "mass" in k else "i8")
            csr = "leaf_points" in f and "leaf_point_offset" in f
            kw.update(leaf_points=None, seed=int(fa.get("seed", 0)), path=path)
            return cls(**kw, _has_csr_disk=csr)

    def save(self, path):
        if os.path.dirname(path):
            os.makedirs(os.path.dirname(path), exist_ok=True)
        with h5py.File(path, "w") as f:
            fa = f.attrs
            fa["dag_format"] = "overlap_dag_v1"
            fa["param_names"] = json.dumps(self.param_names)
            for k in ("approximant", "f_lower", "f_high", "n_levels", "seed"):
                fa[k] = getattr(self, k, 0)
            fa["bank_inclination"] = getattr(self, "bank_inclination", 0.0)
            for k in ("waveform_transforms_ini", "map_prior_ini"):
                if (v := getattr(self, k, None)) is not None:
                    fa[k] = str(v)
            for d, lv in enumerate(self.levels):
                g = f.create_group(f"level_{d}")
                for k in _LVA:
                    g.attrs[k] = float(lv[k])
                g.create_dataset("params", data=np.asarray(lv["params"], "f4"))
                if d > 0:
                    g.create_dataset("parents", data=np.asarray(lv["parents"], "u4"))
                    po = np.asarray(lv["parent_offset"], "u8")
                    g.create_dataset("parent_offset", data=po)
            for k, dt in (
                ("leaf_prior_mass", "f8"),
                ("leaf_neighbors", "u4"),
                ("leaf_neighbor_offset", "u8"),
            ):
                f.create_dataset(k, data=np.asarray(getattr(self, k), dt))
            for k in _OPT:
                if (v := getattr(self, k, None)) is not None:
                    f.create_dataset(k, data=v)
            if (pts := getattr(self, "leaf_points", None)) is not None:
                pts = np.asarray(pts, "f4")
                ch = (min(4096, len(pts)), pts.shape[1]) if len(pts) else None
                f.create_dataset("leaf_points", data=pts, chunks=ch)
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
        hs, slices, lps = ids[ord_i], [None] * len(ids), [None] * len(ids)
        mem = getattr(self, "leaf_points", None) is not None
        with nullcontext() if mem else h5py.File(self.path, "r") as f:
            ds = self.leaf_points if mem else f["leaf_points"]
            dlp = self.leaf_point_logp if mem else f.get("leaf_point_logp")
            i, empty = 0, np.empty((0, d_dag), "f4")
            while i < len(hs):
                p0, j = int(offs[int(hs[i])]), i + 1
                while j < len(hs) and offs[int(hs[j])] == offs[int(hs[j - 1]) + 1]:
                    j += 1
                p1 = int(offs[int(hs[j - 1]) + 1])
                blk = ds[p0:p1] if p1 > p0 else empty
                lblk = dlp[p0:p1] if (dlp is not None and p1 > p0) else None
                for k in range(i, j):
                    lk, dst = int(hs[k]), int(ord_i[k])
                    s0, s1 = int(offs[lk]) - p0, int(offs[lk + 1]) - p0
                    slices[dst] = blk[s0:s1]
                    if lblk is not None:
                        lps[dst] = lblk[s0:s1]
                i = j
        oo = np.r_[0, np.cumsum([len(s) for s in slices])].astype("i8")
        lpo = np.concatenate(lps) if lps[0] is not None else None
        pts = np.concatenate(slices, 0)
        return (pts, oo, lpo) if return_offsets else pts


def _t0_est(d, f=20.0):
    mt = np.maximum(d["mass1"] + d["mass2"], 1e-6)
    eta = np.maximum(d["mass1"] * d["mass2"] / (mt * mt), 1e-6)
    c = 4.92549e-6 * mt * eta**0.6
    return 5.0 / (256.0 * (math.pi * max(f, 5.0)) ** (8 / 3) * c ** (5 / 3))


def _csr_pack(rows):
    fl = np.asarray([x for r in rows for x in r], "u4")
    return fl, np.r_[0, np.cumsum([len(r) for r in rows])].astype("u8")


def _wov(Vr, t0r, t0q, dw, hm, vq, E):
    lo = int(np.searchsorted(t0r, t0q - dw)) if hm else 0
    hi = int(np.searchsorted(t0r, t0q + dw, "right")) if hm else len(t0r)
    if hi <= lo:
        return lo, ()
    return lo, np.abs((Vr[lo:hi].conj() * vq[None]) @ E).max(1)


def build_overlap_dag(prior, pnames, approx, f_lo, f_hi, psd, specs, **kw):
    """Build parameter-name-agnostic overlap_dag_v1 from prior + specs."""
    wf_tr, st_tr = kw.get("waveform_transforms"), kw.get("sampling_transforms")
    st_p, inc = kw.get("static_params"), float(kw.get("bank_inclination", 0.0))
    n_stream = int(kw.get("n_stream", 100_000))
    store_pts = bool(kw.get("store_leaf_points", False))
    max_ppl, seed = int(kw.get("max_points_per_leaf", 2000)), int(kw.get("seed", 0))
    rng, pnames, d_dag = np.random.default_rng(seed), list(pnames), len(pnames)
    n_pool = max(20_000, max(nc for _, _, nc in specs) * 2)
    rb = prior.rvs(n_pool)
    pr0 = {k: rb[k] for k in rb.dtype.names}
    pool = resolve_params(pr0, st_tr, wf_tr, static_p=st_p)
    hm, wfk = ("mass1" in pool and "mass2" in pool), [k for k in _WFK if k in pool]
    t0p = _t0_est(pool, f_lo) if hm else np.ones(n_pool)
    wc = np.power(np.maximum(t0p / np.median(t0p), 0.05), 0.75) if hm else t0p
    wc /= float(np.sum(wc))
    levs, dts = [], np.linspace(-0.025, 0.025, 13)
    for flo, mth, nc in specs:
        idx = rng.choice(n_pool, size=min(int(nc), n_pool), replace=False, p=wc)
        pm = np.column_stack([pool[p][idx] for p in pnames])
        wfd = {k: pool[k][idx] for k in wfk}
        fk = np.geomspace(float(flo), min(float(f_hi), 640.0), 128)
        sqw, E = _psd_sqw(psd, fk), np.exp((2j * math.pi) * np.outer(fk, dts))
        t0 = _t0_est(wfd, max(flo, 20.0)) if hm else np.zeros(len(pm))
        oc = np.argsort(t0) if hm else np.arange(len(pm))
        Vc = _gen_wf({k: v[oc] for k, v in wfd.items()}, len(pm), fk, sqw, approx, inc)
        dw = max(0.45, 2.8 * math.sqrt(max(0.0, 1 - mth))) if hm else np.inf
        keep, bV, bt0, nb = [], np.empty((len(pm), 128), complex), np.empty(len(pm)), 0
        for i in range(len(pm)):
            ov = _wov(bV[:nb], bt0[:nb], t0[oc[i]], dw, hm, Vc[i], E)[1] if nb else ()
            if not (len(ov) and float(np.max(ov)) >= mth):
                keep.append(i)
                bV[nb], bt0[nb], nb = Vc[i], t0[oc[i]], nb + 1
        sel = oc[np.asarray(keep, int)]
        ws = {k: wfd[k][sel] for k in wfk}
        levs.append((flo, mth, pm[sel].astype("f4"), ws, bV[:nb], bt0[:nb], fk, sqw, E))
    pars = [None] * len(levs)
    ch_of = [[[] for _ in range(len(lv[2]))] for lv in levs[:-1]]
    for d in range(1, len(levs)):
        pl, cl, ml = levs[d - 1], levs[d], max(0.30, levs[d - 1][1] - 0.07)
        Vc = _gen_wf(cl[3], len(cl[2]), pl[6], pl[7], approx, inc)
        dw = max(0.55, 3.4 * math.sqrt(max(0.0, 1 - ml))) if hm else np.inf
        t0c, links = (_t0_est(cl[3], max(pl[0], 20.0)) if hm else np.zeros(len(Vc))), []
        for i in range(len(Vc)):
            lo, ov = _wov(pl[4], pl[5], t0c[i], dw, hm, Vc[i], pl[8])
            row = [int(np.clip(lo, 0, len(pl[5]) - 1))]
            if len(ov):
                hi_l = np.nonzero(ov >= ml)[0]
                row = (lo + (hi_l if len(hi_l) else [int(np.argmax(ov))])).tolist()
            links.append(row)
            for p in row:
                ch_of[d - 1][int(p)].append(i)
        pars[d] = _csr_pack(links)
    ch_of = [[np.asarray(r, "i8") for r in g] for g in ch_of]
    llv, nl_r = levs[-1], len(levs[-1][2])
    cnt, sx = np.zeros(nl_r, "i8"), np.zeros((nl_r, d_dag))
    sxx, pb, lb = np.zeros((nl_r, d_dag, d_dag)), [], []
    dt0_0 = max(0.65, 3.5 * math.sqrt(max(0.0, 1 - levs[0][1]))) if hm else np.inf
    Vr = [_gen_wf(lv[3], len(lv[2]), llv[6], llv[7], approx, inc) for lv in levs[:-1]]
    Vr.append(llv[4])
    for off_s in range(0, n_stream, 4000):
        bs = min(4000, n_stream - off_s)
        rb = prior.rvs(bs)
        pr = {k: rb[k] for k in rb.dtype.names}
        ab = resolve_params(pr, st_tr, wf_tr, static_p=st_p)
        Xb = np.column_stack([ab[p] for p in pnames])
        wfb, lids = {k: ab[k] for k in wfk}, np.empty(bs, "i8")
        t0b = _t0_est(wfb, max(levs[0][0], 20.0)) if hm else np.zeros(bs)
        Vq = _gen_wf(wfb, bs, llv[6], llv[7], approx, inc)
        for k in range(bs):
            n0 = len(levs[0][2])
            lo0 = int(np.searchsorted(levs[0][5], t0b[k] - dt0_0)) if hm else 0
            hi0 = (
                int(np.searchsorted(levs[0][5], t0b[k] + dt0_0, "right")) if hm else n0
            )
            cand = np.arange(lo0, hi0) if hi0 > lo0 else np.array([min(lo0, n0 - 1)])
            for dlv in range(len(levs) - 1):
                ov = np.abs((Vr[dlv][cand].conj() * Vq[k][None]) @ llv[8]).max(1)
                top = cand[np.argsort(ov)[-min(4, len(cand)) :]]
                nxt = np.unique(np.concatenate([ch_of[dlv][int(p)] for p in top]))
                cand = nxt if len(nxt) else cand
            ov_f = np.abs((Vr[-1][cand].conj() * Vq[k][None]) @ llv[8]).max(1)
            lids[k] = int(cand[int(np.argmax(ov_f))])
        np.add.at(cnt, lids, 1)
        np.add.at(sx, lids, Xb)
        np.add.at(sxx, lids, Xb[:, :, None] * Xb[:, None, :])
        if store_pts:
            pb.append(Xb.astype("f4"))
            lb.append(lids)
    keep, remap = np.nonzero(cnt > 0)[0], np.full(nl_r, -1, "i8")
    remap[keep] = np.arange(len(keep), dtype="i8")
    nl, p_fin, t0_lk, V_lk = len(keep), llv[2][keep], llv[5][keep], llv[4][keep]
    if pars[-1] is not None:
        op, oo = pars[-1]
        pars[-1] = _csr_pack([op[oo[oi] : oo[oi + 1]].tolist() for oi in keep])
    ck, mu = cnt[keep].astype(float), sx[keep] / cnt[keep, None]
    mass, gvar = ck / float(np.sum(ck)), np.maximum(np.var(mu, axis=0), 1e-8)
    nbr_l, dwn = [], max(0.50, 3.0 * math.sqrt(max(0.0, 1 - llv[1]))) if hm else np.inf
    for i in range(nl):
        lo, ms = _wov(V_lk, t0_lk, t0_lk[i], dwn, hm, V_lk[i], llv[8])
        if len(ms) <= 1:
            nbr_l.append([])
        else:
            ms[i - lo] = -1.0
            top = np.argsort(ms)[-min(10, len(ms) - 1) :]
            nbr_l.append((lo + top[ms[top] >= max(0.60, llv[1] - 0.14)]).tolist())
    ci = sxx[keep] / ck[:, None, None] - mu[:, :, None] * mu[:, None, :]
    ev, vc = np.linalg.eigh(0.5 * (ci + ci.swapaxes(1, 2)) + 1e-4 * np.diag(gvar))
    L = np.linalg.cholesky((vc * np.maximum(ev, 1e-9)[:, None, :]) @ vc.swapaxes(1, 2))
    ti, (nbr_f, nbr_o) = np.tril_indices(d_dag), _csr_pack(nbr_l)
    lp_p = lp_o = lp_c = lp_m = None
    if store_pts:
        ap, al = np.vstack(pb), remap[np.concatenate(lb)]
        ol = np.argsort(al, kind="mergesort")
        ap, lp_c = ap[ol], np.bincount(al[ol], minlength=nl).astype("u8")
        lp_m, ro = lp_c / float(len(ap)), np.r_[0, np.cumsum(lp_c)].astype("u8")
        kc = np.minimum(lp_c, max_ppl).astype("u8") if max_ppl > 0 else lp_c
        lp_o = np.r_[0, np.cumsum(kc)].astype("u8")
        sel = [np.arange(int(ro[i]), int(ro[i] + kc[i])) for i in np.nonzero(kc)[0]]
        lp_p = ap[np.concatenate(sel)] if sel else np.empty((0, d_dag), "f4")
    hlv = []
    for d, v in enumerate(levs):
        pv = p_fin if d == len(levs) - 1 else v[2]
        hd = {"f_low_eval": float(v[0]), "match_threshold": float(v[1])}
        hd.update(descent_radius=float(v[1]), params=pv)
        if d > 0:
            hd.update(parents=pars[d][0], parent_offset=pars[d][1])
        hlv.append(hd)
    meta = {"param_names": pnames, "approximant": approx, "f_lower": f_lo}
    meta.update(f_high=f_hi, levels=hlv, leaf_prior_mass=mass)
    meta.update(leaf_neighbors=nbr_f, leaf_neighbor_offset=nbr_o, leaf_mu=mu)
    meta["leaf_L_tril"] = np.ascontiguousarray(L[:, ti[0], ti[1]], "f4")
    meta.update(leaf_points=lp_p, leaf_point_offset=lp_o, leaf_point_logp=None)
    meta.update(leaf_total_counts=lp_c, leaf_map_mass=lp_m, seed=seed)
    meta.update(bank_inclination=inc, map_prior_ini=kw.get("map_prior_ini"))
    meta["waveform_transforms_ini"] = kw.get("waveform_transforms_ini")
    return OverlapDAG(**meta)


def cut_dag(
    dag, eval_fn, loglr_region=20.0, dag_cull=True, neighbor_hops=1, extra_ref=None
):
    """Hierarchical triangle-inequality descent + multi-hop halo expansion."""
    t0, alive, n_eval, rho2_max, sky = time.perf_counter(), None, 0, 0.0, None

    def _ev(d_lv, ids):
        nonlocal n_eval
        lv = dag.levels[d_lv]
        pd = {nm: lv["params"][ids, j] for j, nm in enumerate(dag.param_names)}
        for k, v in (extra_ref or {}).items():
            pd.setdefault(k, np.full(len(ids), float(v)))
        res = eval_fn(pd, float(lv["f_low_eval"]))
        n_eval += len(ids)
        if isinstance(res, tuple):
            sd0 = res[2] if len(res) > 2 else None
            return np.asarray(res[0], float), 0.5 * np.asarray(res[1], float), sd0
        va = np.asarray(res, float)
        return va, va, None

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
        pen = 0.5 * rho2_max * om2 + 1.5 * thr * math.sqrt(rho2_max * om2)
        cut_d = here - pen - (5.5 if d < dag.n_levels - 1 else loglr_region)
        if here - med > 9.0:
            cut_d = max(cut_d, med + (3.8 if d < dag.n_levels - 1 else 5.0))
        alive = np.zeros(n, bool)
        alive[idx[ll_r2 >= cut_d]] = True
        last_idx, last_vals, last_r2, last_med = idx, vals, ll_r2, med
    n_tot = len(dag.levels[-1]["params"])
    l_ll, l_r2 = np.full(n_tot, -np.inf), np.full(n_tot, -np.inf)
    l_ll[last_idx], l_r2[last_idx] = last_vals, last_r2
    best_r2 = float(np.nanmax(l_r2))
    cut_l = best_r2 - loglr_region - 1.5
    cut_l = max(cut_l, last_med + 5.0) if best_r2 - last_med > 9.0 else cut_l
    passed = np.nonzero(l_r2 >= cut_l)[0]
    if not len(passed):
        passed = np.array([int(last_idx[int(np.argmax(last_r2))])], "i8")
    halo, front = set(passed.tolist()), set(passed.tolist())
    nbrs, noff = dag.leaf_neighbors, dag.leaf_neighbor_offset
    for _ in range(int(neighbor_hops)):
        front = {nb for lid in front for nb in nbrs[noff[lid] : noff[lid + 1]]} - halo
        halo |= front
    halo_idx = np.array(sorted(halo), "i8")
    miss = halo_idx[~np.isfinite(l_ll[halo_idx])]
    if len(miss):
        l_ll[miss], l_r2[miss], _ = _ev(dag.n_levels - 1, miss)
    sr, sd, sp = sky if isinstance(sky, tuple) and len(sky) == 3 else (None, None, None)
    mu = None if dag.leaf_mu is None else dag.leaf_mu[halo_idx]
    lp, c_l = dag.levels[-1]["params"][halo_idx], dag.unpack_leaf_chol(halo_idx)
    res_a = (halo_idx, l_ll[halo_idx], l_r2[halo_idx], dag.leaf_prior_mass[halo_idx])
    res_a += (mu, c_l, lp, n_tot, n_eval, len(passed), len(halo_idx))
    return DAGCutResult(*res_a, sr, sd, sp, time.perf_counter() - t0)
