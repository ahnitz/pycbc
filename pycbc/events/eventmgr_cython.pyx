import numpy as np
cimport numpy as cnp
import cython
from cython import wraparound, boundscheck, cdivision
from libc.math cimport M_PI, sqrt, rint
from libc.math cimport round as cround


ctypedef fused REALTYPE:
    float
    double


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def findchirp_cluster_over_window_cython\
        (cnp.ndarray[cnp.int32_t, ndim=1] times,
         cnp.ndarray[REALTYPE, ndim=1] absvalues, int window_length,
         cnp.ndarray[cnp.int32_t, ndim=1] indices, int tlen):
    cdef int j = 0
    cdef int curr_ind = 0
    cdef int i
    
    for i in range(tlen):
        if ((times[i] - times[curr_ind]) > window_length):
            j += 1
            indices[j] = i
            curr_ind = i
        elif (absvalues[i] > absvalues[curr_ind]):
            indices[j] = i
            curr_ind = i
    return j


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def logsignalrateinternals_computepsignalbins(
    double[:] pdif,
    double[:] tdif,
    double[:] sdif,
    int[:] pbin,
    int[:] tbin,
    int[:] sbin,
    float[:] p,
    double[:] t,
    float[:] s,
    float[:] sig,
    float[:] pref,
    double[:] tref,
    float[:] sref,
    float[:] sigref,
    double[:] shift,
    long int[:] rtype,
    double sense,
    double senseref,
    double twidth,
    double pwidth,
    double swidth,
    int to_shift_ref,
    int to_shift_ifo,
    int length
):
    cdef:
        int idx, ridx

    for idx in range(length):
        ridx = rtype[idx]
        pdif[idx] = (pref[ridx] - p[ridx]) % (M_PI * 2)
        if pdif[idx] < 0:
            # C modulus operator is not same as python's, correct for this
            pdif[idx] += (M_PI * 2)
        tdif[idx] = shift[ridx] * to_shift_ref + tref[ridx] - shift[ridx] * to_shift_ifo - t[ridx]
        sdif[idx] = (s[ridx] * sense * sqrt(sigref[ridx])) / (sref[ridx] * senseref * sqrt(sig[ridx]))

    for idx in range(length):
        tbin[idx] = <int>rint(tdif[idx] / twidth)
        pbin[idx] = <int>rint(pdif[idx] / pwidth)
        sbin[idx] = <int>rint(sdif[idx] / swidth)


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def logsignalrateinternals_compute2detrate(
    int[:] nbinned0,
    int[:] nbinned1,
    int[:] nbinned2,
    long int c0_size,
    long int c1_size,
    long int c2_size,
    float[:] rate,
    long int[:] rtype,
    float[:] sref,
    float[:,:,::1] two_det_weights, # This declares a C-contiguous array
    float max_penalty,
    float ref_snr,
    int length
):
    cdef:
        int idx, ridx, id0, id1, id2
        float rescale_fac

    for idx in range(length):
        ridx = rtype[idx]
        id0 = nbinned0[idx] + c0_size / 2
        id1 = nbinned1[idx] + c1_size / 2
        id2 = nbinned2[idx] + c2_size / 2

        # For bins that exist in the signal pdf histogram, apply that pdf value,
        # otherwise apply the "max penalty" value.
        # The bins are specified by 3 indexes (corresponding to the time
        # difference, phase difference and relative sensitivity dimensions).
        if (id0 > 0) and (id0 < c0_size) and (id1 > 0) and (id1 < c1_size) and (id2 > 0) and (id2 < c2_size):
            rate[ridx] = two_det_weights[id0, id1, id2]
        else:
            rate[ridx] = max_penalty
        # Scale by signal population SNR
        rescale_fac = ref_snr / sref[ridx]
        rate[ridx] *= (rescale_fac*rescale_fac*rescale_fac*rescale_fac)


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def timecoincidence_constructfold(
    double[:] fold1,
    double[:] fold2,
    double[:] t1,
    double[:] t2,
    double slide_step,
    int length1,
    int length2
):
    cdef:
        int idx

    for idx in range(length1):
        fold1[idx] = t1[idx] % slide_step

    for idx in range(length2):
        fold2[idx] = t2[idx] % slide_step


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def timecoincidence_findidxlen(
    long int[:] left,
    long int[:] right,
    int leftlength,
):
    cdef:
        int idx, tslength

    tslength = 0
    for idx in range(leftlength):
        tslength += right[idx] - left[idx]
    return tslength


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def timecoincidence_constructidxs(
    unsigned int[:] idx1,
    unsigned int[:] idx2,
    long int[:] sort1,
    long int[:] sort2,
    long int[:] left,
    long int[:] right,
    int leftlength,
    int sort2length
):
    cdef:
        int idx, jdx, count, currlen

    # Construct sort1
    count = 0
    for idx in range(leftlength):
        currlen = right[idx] - left[idx]
        for jdx in range(currlen):
            idx1[count] = sort1[idx]
            count += 1

    # Construct sort2
    count = 0
    for idx in range(leftlength):
        for jdx in range(left[idx], right[idx]):
            idx2[count] = sort2[jdx % sort2length]
            count += 1


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def timecoincidence_getslideint(
    int [:] slide,
    double[:] t1,
    double[:] t2,
    unsigned int[:] idx1,
    unsigned int[:] idx2,
    double slide_step
):
    cdef:
        int idx, length

    length = idx1.shape[0]

    for idx in range(length):
        diff = (t1[idx1[idx]] - t2[idx2[idx]]) / slide_step
        slide[idx] = <int>(cround(diff))


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def coincbuffer_expireelements(
    float[:] cbuffer,
    int[:] timer1,
    int[:] timer2,
    int time1,
    int time2,
    int expiration,
    int length,
):
    cdef:
        int idx, keep_count

    keep_count = 0
    for idx in range(length):
        if (timer1[idx] >= (time1 - expiration)) and (timer2[idx] >= (time2 - expiration)):
            cbuffer[keep_count] = cbuffer[idx]
            timer1[keep_count] = timer1[idx]
            timer2[keep_count] = timer2[idx]
            keep_count += 1

    return keep_count


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def coincbuffer_numgreater(
    float[:] cbuffer,
    int length,
    float value
):
    cdef:
        int idx, count

    count = 0
    for idx in range(length):
        count += cbuffer[idx] > value
    return count


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def timecluster_cython(
    unsigned int[:] indices,
    long int[:] left,
    long int[:] right,
    REALTYPE[:] stat,
    int leftlen,
):
    cdef:
        int i, j, k, max_loc
        long int l, r
        REALTYPE max_val

    # i is the index we are inspecting, j is the next one to save
    i = 0
    j = 0
    while i < leftlen:
        l = left[i]
        r = right[i]

        # If there are no other points to compare it is obviously the max
        if (r - l) == 1:
            indices[j] = i
            j += 1
            i += 1
            continue

        # Find the location of the maximum within the time interval around i
        # Following block replaces max_loc = argmax(stat[l:r]) + l
        max_val = stat[l]
        max_loc = l
        for k in range(l + 1, r):
            if stat[k] > max_val:
                max_val = stat[k]
                max_loc = k

        # If this point is the max, we can skip to the right boundary
        if max_loc == i:
            indices[j] = i
            i = r
            j += 1

        # If the max is later than i, we can skip to it
        elif max_loc > i:
            i = max_loc

        elif max_loc < i:
            i += 1
    return j

ctypedef fused numeric_type:
    cython.int
    cython.long

@boundscheck(False)
@wraparound(False)
cdef inline Py_ssize_t _lower_bound(
    numeric_type [::1] arr,
    Py_ssize_t n,
    numeric_type value,
) noexcept nogil:
    # first index i with arr[i] >= value; arr assumed ascending
    cdef Py_ssize_t lo = 0
    cdef Py_ssize_t hi = n
    cdef Py_ssize_t mid
    while lo < hi:
        mid = lo + ((hi - lo) >> 1)   # signed-safe midpoint
        if arr[mid] < value:
            lo = mid + 1
        else:
            hi = mid
    return lo

@boundscheck(False)
@wraparound(False)
@cdivision(True)          # no division survives in the hot loop
def get_coinc_indexes_cython_twodet_twocoinc(
    numeric_type [::1] idxarr1,
    numeric_type [::1] idxarr2,
    numeric_type offset1,
    numeric_type offset2,
    numeric_type wraparound1,
    numeric_type wraparound2,
    numeric_type [::1] outputs
):
    cdef Py_ssize_t n1 = idxarr1.shape[0]
    cdef Py_ssize_t n2 = idxarr2.shape[0]
    cdef Py_ssize_t outpos = 0
    cdef Py_ssize_t k1 = 0
    cdef Py_ssize_t k2 = 0
    cdef Py_ssize_t i1, i2, p1, p2
    cdef numeric_type cpos1, cpos2
    cdef numeric_type off1, off2, comp1, comp2

    if n1 == 0 or n2 == 0:
        return 0

    # One-time offset reduction into [0, wraparound): keeps the single-pivot
    # guarantee even for slides larger than a block or negative time delays.
    off1 = offset1 % wraparound1
    if off1 < 0:
        off1 += wraparound1
    off2 = offset2 % wraparound2
    if off2 < 0:
        off2 += wraparound2

    # Wrap complement, so the hot loop never underflows (unsigned-safe).
    comp1 = wraparound1 - off1     # in (0, wraparound1]
    comp2 = wraparound2 - off2

    with nogil:
        p1 = _lower_bound(idxarr1, n1, off1)
        p2 = _lower_bound(idxarr2, n2, off2)

        while k1 < n1 and k2 < n2:
            i1 = p1 + k1
            if i1 >= n1:
                i1 -= n1
            i2 = p2 + k2
            if i2 >= n2:
                i2 -= n2

            if idxarr1[i1] >= off1:
                cpos1 = idxarr1[i1] - off1
            else:
                cpos1 = idxarr1[i1] + comp1
            if idxarr2[i2] >= off2:
                cpos2 = idxarr2[i2] - off2
            else:
                cpos2 = idxarr2[i2] + comp2

            if cpos1 == cpos2:
                outputs[outpos] = cpos1
                outpos += 1
                k1 += 1
                k2 += 1
            elif cpos1 < cpos2:
                k1 += 1
            else:
                k2 += 1

    return outpos


cdef inline void _bit_add(
    cnp.int32_t[:] bit, Py_ssize_t max_rank, Py_ssize_t idx, int delta
) noexcept nogil:
    while idx <= max_rank:
        bit[idx] += delta
        idx += idx & -idx


cdef inline int _bit_prefix(cnp.int32_t[:] bit, Py_ssize_t idx) noexcept nogil:
    cdef int total = 0
    while idx > 0:
        total += bit[idx]
        idx -= idx & -idx
    return total


@boundscheck(False)
@wraparound(False)
def hollow_rate_counts_cython(
    double[:] eval_times,
    cnp.int32_t[:] eval_lo_rank,
    cnp.int32_t[:] eval_hi_rank,
    double[:] ctx_times,
    cnp.int32_t[:] ctx_tids,
    cnp.int32_t[:] ctx_dur_rank,
    double inner_half,
    double outer_half,
    cnp.int32_t[:] counts,
    cnp.int32_t[:] bit,
    cnp.int32_t[:] out_tid_count,
    cnp.int32_t[:] out_tid_same_count,
):
    """Count distinct templates in ``[t-outer, t-inner] U [t+inner, t+outer]``."""
    cdef Py_ssize_t n_eval = eval_times.shape[0]
    cdef Py_ssize_t n_ctx = ctx_times.shape[0]
    cdef Py_ssize_t max_rank = bit.shape[0] - 1
    cdef Py_ssize_t l_start = 0
    cdef Py_ssize_t l_end = 0
    cdef Py_ssize_t r_start = 0
    cdef Py_ssize_t r_end = 0
    cdef Py_ssize_t k
    cdef int distinct = 0
    cdef int tid, rank, lo_r, hi_r
    cdef double t, l_lo, l_hi, r_lo, r_hi

    with nogil:
        for k in range(n_eval):
            t = eval_times[k]
            l_lo = t - outer_half
            l_hi = t - inner_half
            r_lo = t + inner_half
            r_hi = t + outer_half

            while l_end < n_ctx and ctx_times[l_end] <= l_hi:
                tid = ctx_tids[l_end]
                if counts[tid] == 0:
                    distinct += 1
                    _bit_add(bit, max_rank, ctx_dur_rank[l_end], 1)
                counts[tid] += 1
                l_end += 1

            while l_start < l_end and ctx_times[l_start] < l_lo:
                tid = ctx_tids[l_start]
                counts[tid] -= 1
                if counts[tid] == 0:
                    distinct -= 1
                    _bit_add(bit, max_rank, ctx_dur_rank[l_start], -1)
                l_start += 1

            while r_end < n_ctx and ctx_times[r_end] <= r_hi:
                tid = ctx_tids[r_end]
                if counts[tid] == 0:
                    distinct += 1
                    _bit_add(bit, max_rank, ctx_dur_rank[r_end], 1)
                counts[tid] += 1
                r_end += 1

            while r_start < r_end and ctx_times[r_start] < r_lo:
                tid = ctx_tids[r_start]
                counts[tid] -= 1
                if counts[tid] == 0:
                    distinct -= 1
                    _bit_add(bit, max_rank, ctx_dur_rank[r_start], -1)
                r_start += 1

            out_tid_count[k] = distinct
            lo_r = eval_lo_rank[k]
            hi_r = eval_hi_rank[k]
            if hi_r >= lo_r:
                out_tid_same_count[k] = _bit_prefix(bit, hi_r) - _bit_prefix(
                    bit, lo_r - 1
                )
            else:
                out_tid_same_count[k] = 0


@boundscheck(False)
@wraparound(False)
def hollow_window_counts_cython(
    double[:] eval_win_starts,
    double[:] eval_win_ends,
    cnp.int32_t[:] eval_lo_rank,
    cnp.int32_t[:] eval_hi_rank,
    double[:] ctx_times,
    cnp.int32_t[:] ctx_tids,
    cnp.int32_t[:] ctx_dur_rank,
    cnp.int32_t[:] counts,
    cnp.int32_t[:] bit,
    cnp.int32_t[:] out_tid_count,
    cnp.int32_t[:] out_tid_same_count,
    cnp.int32_t[:] out_raw_count,
):
    """Count distinct and raw templates in ``[win_start, win_end]``."""
    cdef Py_ssize_t n_eval = eval_win_starts.shape[0]
    cdef Py_ssize_t n_ctx = ctx_times.shape[0]
    cdef Py_ssize_t max_rank = bit.shape[0] - 1
    cdef Py_ssize_t start = 0
    cdef Py_ssize_t end = 0
    cdef Py_ssize_t k
    cdef int distinct = 0
    cdef int raw = 0
    cdef int tid, lo_r, hi_r
    cdef double w_lo, w_hi

    with nogil:
        for k in range(n_eval):
            w_lo = eval_win_starts[k]
            w_hi = eval_win_ends[k]

            while end < n_ctx and ctx_times[end] <= w_hi:
                tid = ctx_tids[end]
                if counts[tid] == 0:
                    distinct += 1
                    _bit_add(bit, max_rank, ctx_dur_rank[end], 1)
                counts[tid] += 1
                raw += 1
                end += 1

            while start < end and ctx_times[start] < w_lo:
                tid = ctx_tids[start]
                counts[tid] -= 1
                raw -= 1
                if counts[tid] == 0:
                    distinct -= 1
                    _bit_add(bit, max_rank, ctx_dur_rank[start], -1)
                start += 1

            out_tid_count[k] = distinct
            out_raw_count[k] = raw
            lo_r = eval_lo_rank[k]
            hi_r = eval_hi_rank[k]
            if hi_r >= lo_r:
                out_tid_same_count[k] = _bit_prefix(bit, hi_r) - _bit_prefix(
                    bit, lo_r - 1
                )
            else:
                out_tid_same_count[k] = 0


