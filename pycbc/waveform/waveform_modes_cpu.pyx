"""Cython kernel for co-precessing to J-frame Wigner-D mode twisting."""

cdef extern from "complex.h":
    double complex conj(double complex)

cdef extern from "math.h":
    double cos(double)
    double sin(double)

import numpy
cimport cython, numpy


cdef inline int _fill_wigner(
    int ell, int emm, int s, double pref, int *fact,
    double *wc, int *wcb, int *wsb,
):
    cdef int kmin = (emm - s) if (emm - s > 0) else 0
    cdef int kmax = (ell + emm) if (ell + emm < ell - s) else (ell - s)
    cdef int kk, idx = 0
    cdef double td
    for kk in range(kmin, kmax + 1):
        td = pref / (
            float(fact[ell + emm - kk]) * float(fact[kk])
            * float(fact[s - emm + kk]) * float(fact[ell - s - kk])
        )
        wc[idx] = -td if ((kk - emm + s) & 1) else td
        wcb[idx] = 2 * ell + emm - s - 2 * kk
        wsb[idx] = s - emm + 2 * kk
        idx += 1
    return idx


cdef inline double _eval_wigner(int n, double *wc, int *wcb, int *wsb, double *cp, double *sp):
    cdef int t
    cdef double acc = 0.0
    for t in range(n):
        acc += wc[t] * cp[wcb[t]] * sp[wsb[t]]
    return acc


@cython.boundscheck(False)
@cython.wraparound(False)
def twist_coprec_c(
    double complex[:, ::1] h_cp_all,
    double[:, ::1] al4, double[:, ::1] be4, double[:, ::1] ga4,
    double off_angle, long[::1] cp_ell, long[::1] cp_mp, int split_coprec,
):
    """Twist co-precessing modes (M_cp, N_f) into J-frame (h_pos, h_neg_conj)."""
    cdef int m_cp = h_cp_all.shape[0], n_f = h_cp_all.shape[1], n_out = 0
    cdef int k, j, ell, mp, emm, mi, row, ji, it, npairs = 0
    cdef int[5] mp_to_idx, ell_base
    cdef int[9] fact
    cdef int[4] active_mp
    cdef double cb, sb, hb, als, ph, pref
    cdef double complex e1, e1c, eg, tp, tn
    cdef double[4][9] cp, sp
    cdef double complex[4][9] emv
    cdef double complex[4] egv
    cdef double[45][5] wcn, wcp
    cdef int[45][5] wcbn, wsbn, wcbp, wsbp
    cdef int[45] wln, wlp, pk, pemm, pmi, pji
    cdef double complex[5] hsp, hsn

    fact[0] = 1
    for k in range(1, 9):
        fact[k] = fact[k - 1] * k
    for k in range(5):
        mp_to_idx[k] = -1
    for k in range(4):
        active_mp[k] = 0
    for k in range(m_cp):
        mp = cp_mp[k]
        if 1 <= mp <= 4:
            mp_to_idx[mp], active_mp[mp - 1] = mp - 1, 1
        n_out += 2 * cp_ell[k] + 1
    if not split_coprec:
        n_out = 21
    ell_base[2], ell_base[3], ell_base[4] = 0, 5, 12

    for k in range(m_cp):
        ell, mp = cp_ell[k], cp_mp[k]
        mi = mp_to_idx[mp]
        for emm in range(-ell, ell + 1):
            pk[npairs], pemm[npairs], pmi[npairs] = k, emm, mi
            pji[npairs] = npairs if split_coprec else (ell_base[ell] + ell + emm)
            pref = (float(fact[ell + emm]) * float(fact[ell - emm])
                    * float(fact[ell - mp]) * float(fact[ell + mp])) ** 0.5
            wln[npairs] = _fill_wigner(ell, emm, -mp, pref, fact, wcn[npairs], wcbn[npairs], wsbn[npairs])
            wlp[npairs] = _fill_wigner(ell, emm, mp, pref, fact, wcp[npairs], wcbp[npairs], wsbp[npairs])
            npairs += 1

    h_pos = numpy.zeros((n_out, n_f), dtype=numpy.complex128)
    h_neg_conj = numpy.zeros((n_out, n_f), dtype=numpy.complex128)
    cdef double complex[:, ::1] hpv = h_pos, hnv = h_neg_conj

    for j in range(n_f):
        for mi in range(4):
            if active_mp[mi] == 0:
                continue
            hb = 0.5 * be4[mi, j]
            cb, sb = cos(hb), sin(hb)
            cp[mi][0], sp[mi][0] = 1.0, 1.0
            for it in range(1, 9):
                cp[mi][it], sp[mi][it] = cp[mi][it - 1] * cb, sp[mi][it - 1] * sb
            als = al4[mi, j] - off_angle
            e1 = cos(als) - 1j * sin(als)
            e1c = conj(e1)
            emv[mi][4] = 1.0 + 0.0j
            for emm in range(1, 5):
                emv[mi][4 + emm] = emv[mi][3 + emm] * e1
                emv[mi][4 - emm] = emv[mi][5 - emm] * e1c
            ph = (mi + 1) * ga4[mi, j]
            egv[mi] = cos(ph) + 1j * sin(ph)
        for k in range(m_cp):
            ell, mp = cp_ell[k], cp_mp[k]
            eg = h_cp_all[k, j] * egv[mp_to_idx[mp]]
            hsp[k] = -eg if (mp & 1) else eg
            hsn[k] = -eg if ((ell + mp) & 1) else eg
        for row in range(npairs):
            k, emm, mi, ji = pk[row], pemm[row], pmi[row], pji[row]
            tp = hsp[k] * _eval_wigner(wln[row], wcn[row], wcbn[row], wsbn[row], cp[mi], sp[mi]) * emv[mi][4 + emm]
            tn = hsn[k] * _eval_wigner(wlp[row], wcp[row], wcbp[row], wsbp[row], cp[mi], sp[mi]) * emv[mi][4 - emm]
            if split_coprec:
                hpv[ji, j], hnv[ji, j] = tp, tn
            else:
                hpv[ji, j] += tp
                hnv[ji, j] += tn
    return h_pos, h_neg_conj
