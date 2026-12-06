""" Optimized inner loop functions for the relative likelihood model
"""
cdef extern from "complex.h":
    double complex exp(double complex)
    double norm(double complex)
    double complex conj(double complex)
    double real(double complex)
    double imag(double complex)

# the phase passes need sine and cosine separately, in real buffers
cdef extern from "math.h":
    double cos(double)
    double sin(double)
    double M_PI

import numpy
cimport cython, numpy

# the complex form is used by the time shift, exp(-2 pi i dtc f)
cdef double MINUS_TWO_PI = -2.0 * M_PI
cdef double complex MINUS_TWO_PI_J = -2.0j * M_PI

# Used for calculating the cross terms of
# two signals when analyzing multiple signals
cpdef likelihood_parts_multi(double [::1] freqs,
                     double fp,
                     double fc,
                     double dtc,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double fp2,
                     double fc2,
                     double dtc2,
                     double complex[::1] hp2,
                     double complex[::1] hc2,
                     double complex[::1] h002,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     ) :
    cdef size_t i
    cdef double complex hd=0, r0, r0n, r1

    N = freqs.shape[0]
    for i in range(N):
        r0n = (exp(MINUS_TWO_PI_J * dtc * freqs[i])
               * (fp * hp[i] + fc * hc[i])) / h00[i]
        r0n *= conj((exp(MINUS_TWO_PI_J * dtc2 * freqs[i])
               * (fp2 * hp2[i] + fc2 * hc2[i])) / h002[i])
        r1 = r0n - r0
        if i > 0:
            hd += a0[i-1] * r0 + a1[i-1] * r1

        r0 = r0n
    return hd

# Used for calculating the cross terms of
# two signals when analyzing multiple signals
# + allows for frequency-varying antenna response
cpdef likelihood_parts_multi_v(double [::1] freqs,
                     double[::1] fp,
                     double[::1] fc,
                     double[::1] dtc,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double[::1] fp2,
                     double[::1] fc2,
                     double[::1] dtc2,
                     double complex[::1] hp2,
                     double complex[::1] hc2,
                     double complex[::1] h002,
                     double complex[::1] a0,
                     double complex[::1] a1,

                     ) :
    cdef size_t i
    cdef double complex hd=0, r0, r0n, r1

    N = freqs.shape[0]
    for i in range(N):
        r0n = (exp(MINUS_TWO_PI_J * dtc[i] * freqs[i])
               * (fp[i] * hp[i] + fc[i] * hc[i])) / h00[i]
        r0n *= conj((exp(MINUS_TWO_PI_J * dtc2[i] * freqs[i])
               * (fp2[i] * hp2[i] + fc2[i] * hc2[i])) / h002[i])
        r1 = r0n - r0

        if i > 0:
            hd += a0[i-1] * r0 + a1[i-1] * r1

        r0 = r0n
    return hd

# Used for calculating the cross terms of
# two signals when analyzing multiple signals
# with no antenna response applied
cpdef likelihood_parts_det_multi(double [::1] freqs,
                     double dtc,
                     double complex[::1] hp,
                     double complex[::1] h00,
                     double dtc2,
                     double complex[::1] hp2,
                     double complex[::1] h002,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     ) :
    cdef size_t i
    cdef double complex hd=0, r0, r0n, r1
    cdef int N

    N = freqs.shape[0]
    for i in range(N):
        r0n = conj((exp(MINUS_TWO_PI_J * dtc * freqs[i])
               * (hp[i])) / h00[i])
        r0n *= ((exp(MINUS_TWO_PI_J * dtc2 * freqs[i])
               * (hp2[i])) / h002[i])
        r1 = r0n - r0
        if i > 0:
            hd += a0[i-1] * r0 + a1[i-1] * r1

        r0 = r0n
    return hd


# Standard likelihood
cpdef likelihood_parts(double [::1] freqs,
                     double fp,
                     double fc,
                     double dtc,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ) :
    cdef size_t i
    cdef double complex hd=0, r0, r0n, r1, x0, x1, x0n;
    cdef double hh=0

    N = freqs.shape[0]
    for i in range(N):
        r0n = (exp(MINUS_TWO_PI_J * dtc * freqs[i])
               * (fp * hp[i] + fc * hc[i])) / h00[i]
        r1 = r0n - r0

        x0n = norm(r0n)
        x1 = x0n - x0

        if i > 0:
            hd += a0[i-1] * r0 + a1[i-1] * r1
            hh += real(b0[i-1] * x0 + b1[i-1] * x1)

        r0 = r0n
        x0 = x0n
    return conj(hd), hh

# Likelihood where no antenna response is applied
cpdef likelihood_parts_det(double [::1] freqs,
                     double dtc,
                     double complex[::1] hp,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ) :
    cdef size_t i
    cdef double complex hd=0, r0, r0n, r1, x0=0, x1, x0n;
    cdef double hh=0
    cdef int N

    N = freqs.shape[0]
    for i in range(N):
        r0n = (exp(MINUS_TWO_PI_J * dtc * freqs[i])
               * (hp[i])) / h00[i]
        r1 = r0n - r0

        x0n = norm(r0n)
        x1 = x0n - x0

        if i > 0:
            hd += a0[i-1] * r0 + a1[i-1] * r1
            hh += real(b0[i-1] * x0 + b1[i-1] * x1)

        r0 = r0n
        x0 = x0n
    return conj(hd), hh


# Used where the antenna response may be frequency varying
cpdef likelihood_parts_v(double [::1] freqs,
                     double[::1] fp,
                     double[::1] fc,
                     double[::1] dtc,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ) :
    cdef size_t i
    cdef double complex hd=0, r0, r0n, r1, x0, x0n, x1
    cdef double hh=0

    N = freqs.shape[0]
    for i in range(N):
        r0n = (exp(MINUS_TWO_PI_J * dtc[i] * freqs[i])
               * (fp[i] * hp[i] + fc[i] * hc[i])) / h00[i]
        r1 = r0n - r0

        x0n = norm(r0n)
        x1 = x0n - x0

        if i > 0:
            hd += a0[i-1] * r0 + a1[i-1] * r1
            hh += real(b0[i-1] * x0 + b1[i-1] * x1)

        r0 = r0n
        x0 = x0n
    return conj(hd), hh

# Used where the antenna response may be frequency varying
# and there is a polarization vector marginalization
@cython.boundscheck(False)  # Deactivate bounds checking
@cython.wraparound(False)   # Deactivate negative indexing.
cpdef likelihood_parts_v_pol(double [::1] freqs,
                     double[::1] fp,
                     double[::1] fc,
                     double[::1] dtc,
                     double complex[::1] pol_phase,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ) :
    cdef size_t i, j
    cdef double complex hd, r0, r0n, tw
    cdef double app, acc, apc, cp, sp, ph
    cdef int N = freqs.shape[0]
    cdef int num_samples = pol_phase.shape[0]

    cdef numpy.ndarray[numpy.complex128_t, ndim=1] hdv = numpy.empty(num_samples, dtype=numpy.complex128)
    cdef numpy.ndarray[numpy.float64_t, ndim=1] hhv = numpy.empty(num_samples, dtype=numpy.float64)
    cdef double complex[::1] ar = numpy.empty(N, dtype=numpy.complex128)
    cdef double complex[::1] br = numpy.empty(N, dtype=numpy.complex128)

    for i in range(N):
        ph = MINUS_TWO_PI * dtc[i] * freqs[i]
        tw = (cos(ph) + 1.0j * sin(ph)) / h00[i]
        ar[i] = tw * (fp[i] * hp[i] + fc[i] * hc[i])
        br[i] = tw * (fp[i] * hc[i] - fc[i] * hp[i])
    hh_coefficients(ar, br, b0, b1, N, &app, &acc, &apc)

    for j in range(num_samples):
        cp = real(pol_phase[j])
        sp = imag(pol_phase[j])

        hd = 0
        for i in range(N):
            r0n = cp * ar[i] + sp * br[i]

            if i > 0:
                hd += a0[i-1] * r0 + a1[i-1] * (r0n - r0)

            r0 = r0n
        hdv[j] = conj(hd)
        hhv[j] = cp * cp * app + sp * sp * acc + cp * sp * apc
    return hdv, hhv
# Used where the antenna response may be frequency varying
# and there is a polarization vector marginalization
@cython.boundscheck(False)  # Deactivate bounds checking
@cython.wraparound(False)   # Deactivate negative indexing.
cpdef likelihood_parts_v_time(double [::1] freqs,
                     double[::1] fp,
                     double[::1] fc,
                     double[::1] times,
                     double[::1] dtc,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ) :
    cdef size_t i, j
    cdef double complex hd, r0, r0n
    cdef double hh=0, x0=0, x0n, tw, ph
    cdef int N = freqs.shape[0]
    cdef int num_samples = dtc.shape[0]

    cdef numpy.ndarray[numpy.complex128_t, ndim=1] hdv = numpy.empty(num_samples, dtype=numpy.complex128)
    cdef numpy.ndarray[numpy.float64_t, ndim=1] hhv = numpy.empty(num_samples, dtype=numpy.float64)
    cdef double complex[::1] hr = numpy.empty(N, dtype=numpy.complex128)
    cdef double [::1] sphase = numpy.empty(N, dtype=numpy.float64)
    cdef double [::1] cphase = numpy.empty(N, dtype=numpy.float64)

    for i in range(N):
        ph = MINUS_TWO_PI * times[i] * freqs[i]
        hr[i] = ((cos(ph) + 1.0j * sin(ph))
                 * (fp[i] * hp[i] + fc[i] * hc[i])) / h00[i]

        x0n = norm(hr[i])
        if i > 0:
            hh += b0[i-1] * x0 + b1[i-1] * (x0n - x0)

        x0 = x0n

    for j in range(num_samples):
        tw = MINUS_TWO_PI * dtc[j]
        for i in range(N):
            sphase[i] = sin(tw * freqs[i])
            cphase[i] = cos(tw * freqs[i])

        hd = 0
        for i in range(N):
            r0n = (cphase[i] + 1.0j * sphase[i]) * hr[i]

            if i > 0:
                hd += a0[i-1] * r0 + a1[i-1] * (r0n - r0)

            r0 = r0n
        hdv[j] = conj(hd)
        hhv[j] = hh
    return hdv, hhv
# Used where the antenna response may be frequency varying
# and there is a polarization vector marginalization
@cython.boundscheck(False)  # Deactivate bounds checking
@cython.wraparound(False)   # Deactivate negative indexing.
cpdef likelihood_parts_v_pol_time(double [::1] freqs,
                     double[::1] fp,
                     double[::1] fc,
                     double[::1] times,
                     double[::1] dtc,
                     double complex[::1] pol_phase,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ) :
    cdef size_t i, j
    cdef double complex hd, r0, r0n, tw
    cdef double app, acc, apc, cp, sp, ph, twj
    cdef int N = freqs.shape[0]
    cdef int num_samples = pol_phase.shape[0]

    cdef numpy.ndarray[numpy.complex128_t, ndim=1] hdv = numpy.empty(num_samples, dtype=numpy.complex128)
    cdef numpy.ndarray[numpy.float64_t, ndim=1] hhv = numpy.empty(num_samples, dtype=numpy.float64)
    cdef double complex[::1] ar = numpy.empty(N, dtype=numpy.complex128)
    cdef double complex[::1] br = numpy.empty(N, dtype=numpy.complex128)
    cdef double [::1] sphase = numpy.empty(N, dtype=numpy.float64)
    cdef double [::1] cphase = numpy.empty(N, dtype=numpy.float64)

    for i in range(N):
        ph = MINUS_TWO_PI * times[i] * freqs[i]
        tw = (cos(ph) + 1.0j * sin(ph)) / h00[i]
        ar[i] = tw * (fp[i] * hp[i] + fc[i] * hc[i])
        br[i] = tw * (fp[i] * hc[i] - fc[i] * hp[i])
    hh_coefficients(ar, br, b0, b1, N, &app, &acc, &apc)

    for j in range(num_samples):
        cp = real(pol_phase[j])
        sp = imag(pol_phase[j])
        twj = MINUS_TWO_PI * dtc[j]
        for i in range(N):
            sphase[i] = sin(twj * freqs[i])
            cphase[i] = cos(twj * freqs[i])

        hd = 0
        for i in range(N):
            r0n = ((cphase[i] + 1.0j * sphase[i])
                   * (cp * ar[i] + sp * br[i]))

            if i > 0:
                hd += a0[i-1] * r0 + a1[i-1] * (r0n - r0)

            r0 = r0n
        hdv[j] = conj(hd)
        hhv[j] = cp * cp * app + sp * sp * acc + cp * sp * apc
    return hdv, hhv
# Calculate <h|h> for a bank of samples without a sample loop. A time
# shift has unit modulus, so it drops out of |fp * hp + fc * hc|^2 and
# leaves a quadratic form in (fp, fc). Each sample is then
# fp * fp * app + fc * fc * acc + fp * fc * apc. The factor of two in the
# cross term is folded into apc, which is a real part, not a modulus.
@cython.boundscheck(False)  # Deactivate bounds checking
@cython.wraparound(False)   # Deactivate negative indexing.
@cython.cdivision(True)     # Disable checking for dividing by zero
cdef void hh_coefficients(double complex[::1] hpr,
                     double complex[::1] hcr,
                     double [::1] b0,
                     double [::1] b1,
                     int N,
                     double *app,
                     double *acc,
                     double *apc,
                     ) :
    cdef size_t i
    cdef double p0=0, c0=0, x0=0, p0n, c0n, x0n
    cdef double sp=0, sc=0, sx=0

    for i in range(N):
        p0n = norm(hpr[i])
        c0n = norm(hcr[i])
        x0n = 2.0 * (real(hpr[i]) * real(hcr[i])
                     + imag(hpr[i]) * imag(hcr[i]))

        if i > 0:
            sp += b0[i-1] * p0 + b1[i-1] * (p0n - p0)
            sc += b0[i-1] * c0 + b1[i-1] * (c0n - c0)
            sx += b0[i-1] * x0 + b1[i-1] * (x0n - x0)

        p0 = p0n
        c0 = c0n
        x0 = x0n
    app[0] = sp
    acc[0] = sc
    apc[0] = sx

# Standard likelihood but simultaneously handling multiple sky or time points
#
# The phase is calculated in a separate pass. Nothing in it depends on the
# previous element, so the sine and cosine vectorize; they cannot while the
# serial r0 carry shares the loop.
@cython.boundscheck(False)  # Deactivate bounds checking
@cython.wraparound(False)   # Deactivate negative indexing.
@cython.cdivision(True)     # Disable checking for dividing by zero
cpdef likelihood_parts_vector(double [::1] freqs,
                     double[::1] fp,
                     double[::1] fc,
                     double[::1] dtc,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ) :
    cdef size_t i, j
    cdef double complex hd, r0, r0n
    cdef double app, acc, apc, fpj, fcj, tw
    cdef int N = freqs.shape[0]
    cdef int num_samples = fp.shape[0]

    cdef numpy.ndarray[numpy.complex128_t, ndim=1] hdv = numpy.empty(num_samples, dtype=numpy.complex128)
    cdef numpy.ndarray[numpy.float64_t, ndim=1] hhv = numpy.empty(num_samples, dtype=numpy.float64)
    cdef double complex[::1] hpr = numpy.empty(N, dtype=numpy.complex128)
    cdef double complex[::1] hcr = numpy.empty(N, dtype=numpy.complex128)
    cdef double [::1] sphase = numpy.empty(N, dtype=numpy.float64)
    cdef double [::1] cphase = numpy.empty(N, dtype=numpy.float64)

    for i in range(N):
        hpr[i] = hp[i] / h00[i]
        hcr[i] = hc[i] / h00[i]
    hh_coefficients(hpr, hcr, b0, b1, N, &app, &acc, &apc)

    for j in range(num_samples):
        fpj = fp[j]
        fcj = fc[j]
        tw = MINUS_TWO_PI * dtc[j]
        for i in range(N):
            sphase[i] = sin(tw * freqs[i])
            cphase[i] = cos(tw * freqs[i])

        hd = 0
        for i in range(N):
            r0n = ((cphase[i] + 1.0j * sphase[i])
                   * (fpj * hpr[i] + fcj * hcr[i]))

            if i > 0:
                hd += a0[i-1] * r0 + a1[i-1] * (r0n - r0)

            r0 = r0n
        hdv[j] = conj(hd)
        hhv[j] = fpj * fpj * app + fcj * fcj * acc + fpj * fcj * apc
    return hdv, hhv

# Standard likelihood but simultaneously handling multiple time points
#
# fp and fc are scalars here, so samples differ only by a time shift and
# <h|h> is one value for the bank.
@cython.boundscheck(False)  # Deactivate bounds checking
@cython.wraparound(False)   # Deactivate negative indexing.
@cython.cdivision(True)     # Disable checking for dividing by zero
cpdef likelihood_parts_vectort(double [::1] freqs,
                     double fp,
                     double fc,
                     double[::1] dtc,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ) :
    cdef size_t i, j
    cdef double complex hd, r0, r0n
    cdef double hh=0, x0=0, x0n, tw
    cdef int N = freqs.shape[0]
    cdef int num_samples = dtc.shape[0]

    cdef numpy.ndarray[numpy.complex128_t, ndim=1] hdv = numpy.empty(num_samples, dtype=numpy.complex128)
    cdef numpy.ndarray[numpy.float64_t, ndim=1] hhv = numpy.empty(num_samples, dtype=numpy.float64)
    cdef double complex[::1] hr = numpy.empty(N, dtype=numpy.complex128)
    cdef double [::1] sphase = numpy.empty(N, dtype=numpy.float64)
    cdef double [::1] cphase = numpy.empty(N, dtype=numpy.float64)

    for i in range(N):
        hr[i] = (fp * hp[i] + fc * hc[i]) / h00[i]

        x0n = norm(hr[i])
        if i > 0:
            hh += b0[i-1] * x0 + b1[i-1] * (x0n - x0)

        x0 = x0n

    for j in range(num_samples):
        tw = MINUS_TWO_PI * dtc[j]
        for i in range(N):
            sphase[i] = sin(tw * freqs[i])
            cphase[i] = cos(tw * freqs[i])

        hd = 0
        for i in range(N):
            r0n = (cphase[i] + 1.0j * sphase[i]) * hr[i]

            if i > 0:
                hd += a0[i-1] * r0 + a1[i-1] * (r0n - r0)

            r0 = r0n
        hdv[j] = conj(hd)
        hhv[j] = hh
    return hdv, hhv

# Like above, but if only polarization is marginalized
#
# dtc is a scalar here, so the phase is folded into the per bin ratios once
# and no transcendental is left in the sample loop. A unit modulus factor
# common to both polarizations cancels from the quadratic form.
@cython.boundscheck(False)  # Deactivate bounds checking
@cython.wraparound(False)   # Deactivate negative indexing.
@cython.cdivision(True)     # Disable checking for dividing by zero
cpdef likelihood_parts_vectorp(double [::1] freqs,
                     double[::1] fp,
                     double[::1] fc,
                     double dtc,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ) :
    cdef size_t i, j
    cdef double complex hd, r0, r0n, tw
    cdef double app, acc, apc, fpj, fcj
    cdef int N = freqs.shape[0]
    cdef int num_samples = fp.shape[0]

    cdef numpy.ndarray[numpy.complex128_t, ndim=1] hdv = numpy.empty(num_samples, dtype=numpy.complex128)
    cdef numpy.ndarray[numpy.float64_t, ndim=1] hhv = numpy.empty(num_samples, dtype=numpy.float64)
    cdef double complex[::1] hpr = numpy.empty(N, dtype=numpy.complex128)
    cdef double complex[::1] hcr = numpy.empty(N, dtype=numpy.complex128)

    for i in range(N):
        tw = exp(MINUS_TWO_PI_J * dtc * freqs[i]) / h00[i]
        hpr[i] = tw * hp[i]
        hcr[i] = tw * hc[i]
    hh_coefficients(hpr, hcr, b0, b1, N, &app, &acc, &apc)

    for j in range(num_samples):
        fpj = fp[j]
        fcj = fc[j]

        hd = 0
        for i in range(N):
            r0n = fpj * hpr[i] + fcj * hcr[i]

            if i > 0:
                hd += a0[i-1] * r0 + a1[i-1] * (r0n - r0)

            r0 = r0n
        hdv[j] = conj(hd)
        hhv[j] = fpj * fpj * app + fcj * fcj * acc + fpj * fcj * apc
    return hdv, hhv

# Standard likelihood but simultaneously handling multiple sky or time points
@cython.boundscheck(False)  # Deactivate bounds checking
@cython.wraparound(False)   # Deactivate negative indexing.
@cython.cdivision(True)     # Disable checking for dividing by zero
cpdef snr_predictor(double [::1] freqs,
                     double tstart,
                     double delta_t,
                     int num_samples,
                     double complex[::1] hp,
                     double complex[::1] hc,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ):
    cdef size_t i
    cdef double complex hd, r0, r0n, r1, x0, x0n, x1
    cdef double hh

    cdef double complex chd, cr0, cr0n, cr1, cx0, cx0n, cx1
    cdef double chh

    N = freqs.shape[0]

    cdef numpy.ndarray[numpy.float64_t, ndim=1] snr = numpy.empty(num_samples, dtype=numpy.float64)
    cdef numpy.ndarray[numpy.complex128_t, ndim=1] twiddle = numpy.empty(N, dtype=numpy.complex128)
    cdef numpy.ndarray[numpy.complex128_t, ndim=1] rotate = numpy.empty(N, dtype=numpy.complex128)

    hh = 0
    chh = 0
    for i in range(N):
        twiddle[i] = exp(MINUS_TWO_PI_J * tstart * freqs[i]) / h00[i]
        rotate[i] =  exp(MINUS_TWO_PI_J * delta_t * freqs[i])

        r0n =  hp[i] / h00[i]
        cr0n = hc[i] / h00[i]

        x0n = norm(r0n)
        cx0n = norm(cr0n)
        x1 = x0n - x0
        cx1 = cx0n - cx0
        if i > 0:
            hh += real(b0[i-1] * x0 + b1[i-1] * x1)
            chh += real(b0[i-1] * cx0 + b1[i-1] * cx1)

        x0 = x0n
        cx0 = cx0n

    for j in range(num_samples):
        hd = 0
        chd = 0

        # Calculate the average SNR for the hp / hc waveforms
        for i in range(N):
            r0n =  twiddle[i] * hp[i]
            cr0n = twiddle[i] * hc[i]

            r1 = r0n - r0
            cr1 = cr0n - cr0

            if i > 0:
                hd += a0[i-1] * r0 + a1[i-1] * r1
                chd += a0[i-1] * cr0 + a1[i-1] * cr1

            r0 = r0n
            cr0 = cr0n

            # Time shift the twiddle factors to the next time samples
            twiddle[i] *= rotate[i]

        snr[j] = (norm(hd) / hh / 2.0 + norm(chd) / chh / 2.0) ** 0.5
    return snr


# calculate a rough SNR for use in predicting sky location consistency
@cython.boundscheck(False)  # Deactivate bounds checking
@cython.wraparound(False)   # Deactivate negative indexing.
@cython.cdivision(True)     # Disable checking for dividing by zero
cpdef snr_predictor_dom(double [::1] freqs,
                     double tstart,
                     double delta_t,
                     int num_samples,
                     double complex[::1] hp,
                     double complex[::1] h00,
                     double complex[::1] a0,
                     double complex[::1] a1,
                     double [::1] b0,
                     double [::1] b1,
                     ):
    cdef size_t i
    cdef double complex hd, r0, r0n, r1, x0, x0n, x1
    cdef double hh

    N = freqs.shape[0]

    cdef numpy.ndarray[numpy.complex128_t, ndim=1] sh = numpy.empty(num_samples, dtype=numpy.complex128)
    cdef numpy.ndarray[numpy.complex128_t, ndim=1] twiddle = numpy.empty(N, dtype=numpy.complex128)
    cdef numpy.ndarray[numpy.complex128_t, ndim=1] rotate = numpy.empty(N, dtype=numpy.complex128)

    hh = 0
    for i in range(N):
        twiddle[i] = exp(MINUS_TWO_PI_J * tstart * freqs[i]) / h00[i]
        rotate[i] =  exp(MINUS_TWO_PI_J * delta_t * freqs[i])

        r0n =  hp[i] / h00[i]

        x0n = norm(r0n)
        x1 = x0n - x0
        if i > 0:
            hh += real(b0[i-1] * x0 + b1[i-1] * x1)

        x0 = x0n

    for j in range(num_samples):
        hd = 0
        for i in range(N):
            r0n =  twiddle[i] * hp[i]
            r1 = r0n - r0

            if i > 0:
                hd += a0[i-1] * r0 + a1[i-1] * r1

            r0 = r0n
            # Time shift the twiddle factors to the next time samples
            twiddle[i] *= rotate[i]

        sh[j] = conj(hd)
    return sh, hh


@cython.boundscheck(False)
@cython.wraparound(False)
@cython.cdivision(True)
def summary_time_grid_c(
    double[::1] freqs,
    double complex[:, ::1] weighted_d_conj_h0,
    long[::1] bin_edges,
    double[::1] f_mid,
    double t_min,
    double dt_g,
    int n_t,
):
    """Compute time-grid relative-binning summary arrays (a0, a1).

    Parameters
    ----------
    freqs : 1D float64 array, length N_f (active positive frequencies)
    weighted_d_conj_h0 : 2D complex128 array, shape (N_c, N_f)
        4 * conj(d(f)) * h_{0,c}(f) * df / S_n(f)
    bin_edges : 1D int64 array, length B + 1
        Indices into freqs defining each bin [bin_edges[b], bin_edges[b + 1]).
    f_mid : 1D float64 array, length B
        Bin center frequencies.
    t_min : float
        Start time of uniform coarse time grid.
    dt_g : float
        Time grid step (seconds).
    n_t : int
        Number of uniform time grid points.

    Returns
    -------
    a0, a1 : 3D complex128 arrays, shape (N_c, B, n_t)
    """
    cdef int n_c = weighted_d_conj_h0.shape[0]
    cdef int n_bins = bin_edges.shape[0] - 1
    cdef int n_t4 = (n_t // 4) * 4
    cdef int b, i, i0, i1, g, c
    cdef double f_val, df_mid, ph0, ph_step
    cdef double er, ei, sr, si, sr4, si4
    cdef double wr, wi
    cdef double y0r, y0i, y1r, y1i, y2r, y2i, y3r, y3i, nxt

    a0 = numpy.zeros((n_c, n_bins, n_t), dtype=numpy.complex128)
    a1 = numpy.zeros((n_c, n_bins, n_t), dtype=numpy.complex128)
    cdef double complex[:, :, ::1] a0_v = a0
    cdef double complex[:, :, ::1] a1_v = a1
    cdef double[::1] row0r = numpy.empty(n_t, dtype=numpy.float64)
    cdef double[::1] row0i = numpy.empty(n_t, dtype=numpy.float64)
    cdef double[::1] row1r = numpy.empty(n_t, dtype=numpy.float64)
    cdef double[::1] row1i = numpy.empty(n_t, dtype=numpy.float64)

    for c in range(n_c):
        for b in range(n_bins):
            i0 = bin_edges[b]
            i1 = bin_edges[b + 1]
            if i1 <= i0:
                continue
            for g in range(n_t):
                row0r[g] = 0.0
                row0i[g] = 0.0
                row1r[g] = 0.0
                row1i[g] = 0.0
            for i in range(i0, i1):
                f_val = freqs[i]
                df_mid = f_val - f_mid[b]
                wr = real(weighted_d_conj_h0[c, i])
                wi = imag(weighted_d_conj_h0[c, i])
                if wr == 0.0 and wi == 0.0:
                    continue
                ph0 = MINUS_TWO_PI * f_val * t_min
                ph_step = MINUS_TWO_PI * f_val * dt_g
                er = cos(ph0)
                ei = sin(ph0)
                sr = cos(ph_step)
                si = sin(ph_step)
                sr4 = cos(4.0 * ph_step)
                si4 = sin(4.0 * ph_step)
                y0r = wr * er - wi * ei
                y0i = wr * ei + wi * er
                y1r = y0r * sr - y0i * si
                y1i = y0r * si + y0i * sr
                y2r = y1r * sr - y1i * si
                y2i = y1r * si + y1i * sr
                y3r = y2r * sr - y2i * si
                y3i = y2r * si + y2i * sr
                for g in range(0, n_t4, 4):
                    row0r[g] += y0r
                    row0i[g] += y0i
                    row1r[g] += y0r * df_mid
                    row1i[g] += y0i * df_mid
                    row0r[g + 1] += y1r
                    row0i[g + 1] += y1i
                    row1r[g + 1] += y1r * df_mid
                    row1i[g + 1] += y1i * df_mid
                    row0r[g + 2] += y2r
                    row0i[g + 2] += y2i
                    row1r[g + 2] += y2r * df_mid
                    row1i[g + 2] += y2i * df_mid
                    row0r[g + 3] += y3r
                    row0i[g + 3] += y3i
                    row1r[g + 3] += y3r * df_mid
                    row1i[g + 3] += y3i * df_mid
                    nxt = y0r * sr4 - y0i * si4
                    y0i = y0r * si4 + y0i * sr4
                    y0r = nxt
                    nxt = y1r * sr4 - y1i * si4
                    y1i = y1r * si4 + y1i * sr4
                    y1r = nxt
                    nxt = y2r * sr4 - y2i * si4
                    y2i = y2r * si4 + y2i * sr4
                    y2r = nxt
                    nxt = y3r * sr4 - y3i * si4
                    y3i = y3r * si4 + y3i * sr4
                    y3r = nxt
                for g in range(n_t4, n_t):
                    row0r[g] += y0r
                    row0i[g] += y0i
                    row1r[g] += y0r * df_mid
                    row1i[g] += y0i * df_mid
                    nxt = y0r * sr - y0i * si
                    y0i = y0r * si + y0i * sr
                    y0r = nxt
            for g in range(n_t):
                a0_v[c, b, g] = row0r[g] + 1j * row0i[g]
                a1_v[c, b, g] = row1r[g] + 1j * row1i[g]

    return a0, a1


@cython.boundscheck(False)
@cython.wraparound(False)
def mode_overlap_matrix_c(
    double complex[:, ::1] r0,
    double complex[:, ::1] r1,
    long[::1] carrier_of_mode,
    double complex[:, :, ::1] b0,
    double complex[:, :, ::1] b1,
    double complex[:, :, ::1] b2,
):
    """Compute Hermitian mode-overlap matrix M[k, kp] = <h_k | h_kp>."""
    cdef int n_k = r0.shape[0]
    cdef int n_bins = r0.shape[1]
    cdef int k, kp, b, c, cp
    cdef double complex acc, r0k, r1k, r0kp_c, r1kp_c, term0, term1, term2

    m_mat = numpy.empty((n_k, n_k), dtype=numpy.complex128)
    cdef double complex[:, ::1] m_v = m_mat

    for k in range(n_k):
        c = carrier_of_mode[k]
        for kp in range(k, n_k):
            cp = carrier_of_mode[kp]
            acc = 0.0
            for b in range(n_bins):
                r0k = r0[k, b]
                r1k = r1[k, b]
                r0kp_c = conj(r0[kp, b])
                r1kp_c = conj(r1[kp, b])
                term0 = b0[c, cp, b] * (r0k * r0kp_c)
                term1 = b1[c, cp, b] * (r0k * r1kp_c + r1k * r0kp_c)
                term2 = b2[c, cp, b] * (r1k * r1kp_c)
                acc += term0 + term1 + term2
            m_v[k, kp] = acc
            if kp != k:
                m_v[kp, k] = conj(acc)

    return m_mat


@cython.boundscheck(False)
@cython.wraparound(False)
def data_mode_overlaps_single_c(
    double complex[:, ::1] r0,
    double complex[:, ::1] r1,
    long[::1] carrier_of_mode,
    double complex[:, :, ::1] a0,
    double complex[:, :, ::1] a1,
    int g_idx,
):
    """Evaluate single-time data-mode overlaps z[k] = <d | h_k(t_g)>."""
    cdef int n_k = r0.shape[0]
    cdef int n_bins = r0.shape[1]
    cdef int k, b, c
    cdef double complex acc

    z = numpy.empty(n_k, dtype=numpy.complex128)
    cdef double complex[::1] z_v = z
    for k in range(n_k):
        c = carrier_of_mode[k]
        acc = 0.0
        for b in range(n_bins):
            acc += r0[k, b] * a0[c, b, g_idx] + r1[k, b] * a1[c, b, g_idx]
        z_v[k] = acc
    return z


@cython.boundscheck(False)
@cython.wraparound(False)
@cython.cdivision(True)
def data_mode_overlaps_shifted_c(
    double complex[:, ::1] r_edges,
    double[::1] f_edges,
    double[::1] df_bins,
    long[::1] carrier_of_mode,
    double complex[:, :, ::1] a0,
    double complex[:, :, ::1] a1,
    int g_idx,
    double dt_res,
):
    """Evaluate single-time overlaps z[k] = <d | h_k(t_g + dt_res)> in one pass."""
    cdef int n_k = r_edges.shape[0]
    cdef int n_bins = df_bins.shape[0]
    cdef int n_c = a0.shape[0]
    cdef int k, b, c
    cdef double ph
    cdef double inv_df
    cdef double complex acc, rl, rr, r0_t, r1_t

    cdef double complex[::1] e_edge = numpy.empty(n_bins + 1, dtype=numpy.complex128)
    for b in range(n_bins + 1):
        ph = MINUS_TWO_PI * f_edges[b] * dt_res
        e_edge[b] = cos(ph) + 1j * sin(ph)

    cdef double complex[:, ::1] a0_g = numpy.empty((n_c, n_bins), dtype=numpy.complex128)
    cdef double complex[:, ::1] a1_g = numpy.empty((n_c, n_bins), dtype=numpy.complex128)
    for c in range(n_c):
        for b in range(n_bins):
            a0_g[c, b] = a0[c, b, g_idx]
            a1_g[c, b] = a1[c, b, g_idx]

    z = numpy.empty(n_k, dtype=numpy.complex128)
    cdef double complex[::1] z_v = z
    for k in range(n_k):
        c = carrier_of_mode[k]
        acc = 0.0
        rl = r_edges[k, 0] * e_edge[0]
        for b in range(n_bins):
            rr = r_edges[k, b + 1] * e_edge[b + 1]
            inv_df = 1.0 / df_bins[b]
            r0_t = 0.5 * (rl + rr)
            r1_t = (rr - rl) * inv_df
            acc += r0_t * a0_g[c, b] + r1_t * a1_g[c, b]
            rl = rr
        z_v[k] = acc
    return z


@cython.boundscheck(False)
@cython.wraparound(False)
def twist_coprec_c(
    double complex[:, ::1] h_cp_all,
    double[:, ::1] al4,
    double[:, ::1] be4,
    double[:, ::1] ga4,
    double off_angle,
    long[::1] cp_ell,
    long[::1] cp_mp,
    int split_coprec,
):
    """Twist co-precessing modes (M_cp, N_f) into J-frame (h_pos, h_neg_conj)."""
    cdef int m_cp = h_cp_all.shape[0]
    cdef int n_f = h_cp_all.shape[1]
    cdef int n_out = 0
    cdef int k, j, ell, mp, emm, mp_idx, kk, kmin, kmax, row, j_idx, idx_t, t_idx
    cdef int[5] mp_to_idx
    cdef int[9] fact_arr
    cdef double cb, sb, h_b, al_s, d_neg, d_pos, term_d, pref
    cdef double ph
    cdef double complex e1, e1_c, e_gam, h_sp, h_sn, term_p, term_n
    cdef double[4][9] cb_pows, sb_pows
    cdef double complex[4][9] exp_m_v
    cdef double complex[4] exp_gam_v
    cdef int[4] active_mp
    # Precomputed Wigner polynomial terms for up to 45 (k, emm) pairs, max 5 terms each
    cdef double[45][5] wc_n, wc_p
    cdef int[45][5] wcb_n, wsb_n, wcb_p, wsb_p
    cdef int[45] wlen_n, wlen_p
    cdef int[45] pair_k, pair_ell, pair_emm, pair_mpidx, pair_jidx

    fact_arr[0] = 1
    for k in range(1, 9):
        fact_arr[k] = fact_arr[k - 1] * k

    for k in range(5):
        mp_to_idx[k] = -1
    for k in range(4):
        active_mp[k] = 0
    for k in range(m_cp):
        mp = cp_mp[k]
        if mp >= 1 and mp <= 4:
            mp_to_idx[mp] = mp - 1
            active_mp[mp - 1] = 1
        n_out += 2 * cp_ell[k] + 1

    if not split_coprec:
        n_out = 21  # l=2,3,4 total modes

    cdef int[5] ell_base
    ell_base[2] = 0
    ell_base[3] = 5
    ell_base[4] = 12

    # Precompute all Wigner-d polynomial coefficients once outside the frequency loop
    cdef int n_pairs = 0
    for k in range(m_cp):
        ell = cp_ell[k]
        mp = cp_mp[k]
        mp_idx = mp_to_idx[mp]
        for emm in range(-ell, ell + 1):
            pair_k[n_pairs] = k
            pair_ell[n_pairs] = ell
            pair_emm[n_pairs] = emm
            pair_mpidx[n_pairs] = mp_idx
            pair_jidx[n_pairs] = n_pairs if split_coprec else (ell_base[ell] + ell + emm)
            pref = (
                float(fact_arr[ell + emm])
                * float(fact_arr[ell - emm])
                * float(fact_arr[ell - mp])
                * float(fact_arr[ell + mp])
            ) ** 0.5

            # d(ell, emm, -mp)
            kmin = (emm + mp) if (emm + mp > 0) else 0
            kmax = (ell + emm) if (ell + emm < ell + mp) else (ell + mp)
            t_idx = 0
            for kk in range(kmin, kmax + 1):
                term_d = pref / (
                    float(fact_arr[ell + emm - kk])
                    * float(fact_arr[kk])
                    * float(fact_arr[-mp - emm + kk])
                    * float(fact_arr[ell + mp - kk])
                )
                if (kk - emm - mp) & 1:
                    term_d = -term_d
                wc_n[n_pairs][t_idx] = term_d
                wcb_n[n_pairs][t_idx] = 2 * ell + emm + mp - 2 * kk
                wsb_n[n_pairs][t_idx] = -mp - emm + 2 * kk
                t_idx += 1
            wlen_n[n_pairs] = t_idx

            # d(ell, emm, +mp)
            kmin = (emm - mp) if (emm - mp > 0) else 0
            kmax = (ell + emm) if (ell + emm < ell - mp) else (ell - mp)
            t_idx = 0
            for kk in range(kmin, kmax + 1):
                term_d = pref / (
                    float(fact_arr[ell + emm - kk])
                    * float(fact_arr[kk])
                    * float(fact_arr[mp - emm + kk])
                    * float(fact_arr[ell - mp - kk])
                )
                if (kk - emm + mp) & 1:
                    term_d = -term_d
                wc_p[n_pairs][t_idx] = term_d
                wcb_p[n_pairs][t_idx] = 2 * ell + emm - mp - 2 * kk
                wsb_p[n_pairs][t_idx] = mp - emm + 2 * kk
                t_idx += 1
            wlen_p[n_pairs] = t_idx

            n_pairs += 1

    h_pos = numpy.zeros((n_out, n_f), dtype=numpy.complex128)
    h_neg_conj = numpy.zeros((n_out, n_f), dtype=numpy.complex128)
    cdef double complex[:, ::1] hp_v = h_pos
    cdef double complex[:, ::1] hn_v = h_neg_conj

    cdef double complex[5] h_sp_v, h_sn_v

    for j in range(n_f):
        for mp_idx in range(4):
            if active_mp[mp_idx] == 0:
                continue
            mp = mp_idx + 1
            h_b = 0.5 * be4[mp_idx, j]
            cb = cos(h_b)
            sb = sin(h_b)
            cb_pows[mp_idx][0] = 1.0
            sb_pows[mp_idx][0] = 1.0
            for idx_t in range(1, 9):
                cb_pows[mp_idx][idx_t] = cb_pows[mp_idx][idx_t - 1] * cb
                sb_pows[mp_idx][idx_t] = sb_pows[mp_idx][idx_t - 1] * sb

            al_s = al4[mp_idx, j] - off_angle
            e1 = cos(al_s) - 1j * sin(al_s)
            e1_c = conj(e1)
            exp_m_v[mp_idx][4] = 1.0 + 0.0j
            for emm in range(1, 5):
                exp_m_v[mp_idx][4 + emm] = exp_m_v[mp_idx][4 + emm - 1] * e1
                exp_m_v[mp_idx][4 - emm] = exp_m_v[mp_idx][4 - emm + 1] * e1_c
            ph = mp * ga4[mp_idx, j]
            exp_gam_v[mp_idx] = cos(ph) + 1j * sin(ph)

        for k in range(m_cp):
            ell = cp_ell[k]
            mp = cp_mp[k]
            mp_idx = mp_to_idx[mp]
            e_gam = h_cp_all[k, j] * exp_gam_v[mp_idx]
            h_sp_v[k] = (-e_gam) if (mp & 1) else e_gam
            h_sn_v[k] = (-e_gam) if ((ell + mp) & 1) else e_gam

        for row in range(n_pairs):
            k = pair_k[row]
            emm = pair_emm[row]
            mp_idx = pair_mpidx[row]
            j_idx = pair_jidx[row]

            d_neg = 0.0
            for t_idx in range(wlen_n[row]):
                d_neg += (
                    wc_n[row][t_idx]
                    * cb_pows[mp_idx][wcb_n[row][t_idx]]
                    * sb_pows[mp_idx][wsb_n[row][t_idx]]
                )
            d_pos = 0.0
            for t_idx in range(wlen_p[row]):
                d_pos += (
                    wc_p[row][t_idx]
                    * cb_pows[mp_idx][wcb_p[row][t_idx]]
                    * sb_pows[mp_idx][wsb_p[row][t_idx]]
                )

            term_p = h_sp_v[k] * d_neg * exp_m_v[mp_idx][4 + emm]
            term_n = h_sn_v[k] * d_pos * exp_m_v[mp_idx][4 - emm]
            if split_coprec:
                hp_v[j_idx, j] = term_p
                hn_v[j_idx, j] = term_n
            else:
                hp_v[j_idx, j] += term_p
                hn_v[j_idx, j] += term_n

    return h_pos, h_neg_conj


@cython.boundscheck(False)
@cython.wraparound(False)
def q_prep_fused_c(
    double complex[::1] y_pos,
    double complex[::1] y_neg_c,
    double complex[:, ::1] r0_base,
    double complex[:, ::1] r1_base,
    long[::1] c_half,
    long[::1] rows_p,
    long[::1] rows_n,
    double complex[:, :, :, ::1] b0_stack,
    double complex[:, :, :, ::1] b1_stack,
    double complex[:, :, :, ::1] b2_stack,
    double[::1] wp2_abs,
    double complex[::1] wp2,
    long[::1] c_m_lo,
    long[::1] c_m_hi,
    double complex[:, :, ::1] vp0,
    double complex[:, :, ::1] vp1,
    double complex[:, :, ::1] vn0,
    double complex[:, :, ::1] vn1,
    double complex[:, ::1] b_row,
    double complex[:, :, ::1] p_both,
    double complex[:, :, ::1] vh_both,
):
    """Fuse (vp, vn) packing, detector-weighted B-sum, and batched GEMM operand prep."""
    cdef int n_act = y_pos.shape[0]
    cdef int n_ifo = b0_stack.shape[0]
    cdef int n_c = vp0.shape[0]
    cdef int n_bins = vp0.shape[2]
    cdef int k, d, c, c1, c2, m, b, m_lo, m_hi, rp, rn
    cdef double w_abs
    cdef double complex yp_k, yn_k, w_p2, w_p2_c
    cdef double complex b0p, b1p, b2p, b0x, b1x, b2x, b0y, b1y, b2y
    cdef double complex v0p, v1p, v0n, v1n

    # Zero active slices of vp0..vn1 and p_both
    for c in range(n_c):
        m_lo = c_m_lo[c]
        m_hi = c_m_hi[c]
        for m in range(m_lo, m_hi + 1):
            for b in range(n_bins):
                vp0[c, m, b] = 0.0
                vp1[c, m, b] = 0.0
                vn0[c, m, b] = 0.0
                vn1[c, m, b] = 0.0

    for k in range(n_act):
        c = c_half[k]
        rp = rows_p[k]
        rn = rows_n[k]
        yp_k = y_pos[k]
        yn_k = y_neg_c[k]
        for b in range(n_bins):
            vp0[c, rp, b] += yp_k * r0_base[k, b]
            vp1[c, rp, b] += yp_k * r1_base[k, b]
            vn0[c, rn, b] += yn_k * r0_base[n_act + k, b]
            vn1[c, rn, b] += yn_k * r1_base[n_act + k, b]

    for c2 in range(n_c):
        m_lo = c_m_lo[c2]
        m_hi = c_m_hi[c2]
        for m in range(m_lo, m_hi + 1):
            for b in range(n_bins):
                vh_both[c2, b, m] = conj(vp0[c2, m, b])
                vh_both[c2, n_bins + b, m] = conj(vp1[c2, m, b])
                vh_both[n_c + c2, b, m] = conj(vn0[c2, m, b])
                vh_both[n_c + c2, n_bins + b, m] = conj(vn1[c2, m, b])

        for m in range(9):
            for b in range(2 * n_bins):
                p_both[c2, m, b] = 0.0
                p_both[n_c + c2, m, b] = 0.0

        for c1 in range(n_c):
            m_lo = c_m_lo[c1]
            m_hi = c_m_hi[c1]
            if m_lo > m_hi:
                continue
            # Build L1-resident detector-weighted B rows for (c1, c2)
            for b in range(n_bins):
                b_row[0, b] = 0.0
                b_row[1, b] = 0.0
                b_row[2, b] = 0.0
                b_row[3, b] = 0.0
                b_row[4, b] = 0.0
                b_row[5, b] = 0.0
                b_row[6, b] = 0.0
                b_row[7, b] = 0.0
                b_row[8, b] = 0.0
            for d in range(n_ifo):
                w_abs = wp2_abs[d]
                w_p2 = wp2[d]
                w_p2_c = conj(w_p2)
                for b in range(n_bins):
                    b_row[0, b] += w_abs * b0_stack[d, c1, c2, b]
                    b_row[1, b] += w_abs * b1_stack[d, c1, c2, b]
                    b_row[2, b] += w_abs * b2_stack[d, c1, c2, b]
                    b_row[3, b] += w_p2 * b0_stack[d, c1, c2, b]
                    b_row[4, b] += w_p2 * b1_stack[d, c1, c2, b]
                    b_row[5, b] += w_p2 * b2_stack[d, c1, c2, b]
                    b_row[6, b] += w_p2_c * conj(b0_stack[d, c2, c1, b])
                    b_row[7, b] += w_p2_c * conj(b1_stack[d, c2, c1, b])
                    b_row[8, b] += w_p2_c * conj(b2_stack[d, c2, c1, b])

            for m in range(m_lo, m_hi + 1):
                for b in range(n_bins):
                    v0p = vp0[c1, m, b]
                    v1p = vp1[c1, m, b]
                    v0n = vn0[c1, m, b]
                    v1n = vn1[c1, m, b]
                    p_both[c2, m, b] += (
                        b_row[0, b] * v0p + b_row[1, b] * v1p
                        + b_row[6, b] * v0n + b_row[7, b] * v1n
                    )
                    p_both[c2, m, n_bins + b] += (
                        b_row[1, b] * v0p + b_row[2, b] * v1p
                        + b_row[7, b] * v0n + b_row[8, b] * v1n
                    )
                    p_both[n_c + c2, m, b] += (
                        b_row[0, b] * v0n + b_row[1, b] * v1n
                        + b_row[3, b] * v0p + b_row[4, b] * v1p
                    )
                    p_both[n_c + c2, m, n_bins + b] += (
                        b_row[1, b] * v0n + b_row[2, b] * v1n
                        + b_row[4, b] * v0p + b_row[5, b] * v1p
                    )


@cython.boundscheck(False)
@cython.wraparound(False)
def q_prep_batched_c(
    double complex[:, :, ::1] vp0,
    double complex[:, :, ::1] vp1,
    double complex[:, :, ::1] vn0,
    double complex[:, :, ::1] vn1,
    double complex[:, :, ::1] b0_pp,
    double complex[:, :, ::1] b1_pp,
    double complex[:, :, ::1] b2_pp,
    double complex[:, :, ::1] b0_pn,
    double complex[:, :, ::1] b1_pn,
    double complex[:, :, ::1] b2_pn,
    long[::1] c_m_lo,
    long[::1] c_m_hi,
):
    """Prepare batched GEMM operands (P_both, V_H_both) of shape (2*n_c, 9, 2*B) and (2*n_c, 2*B, 9)."""
    cdef int n_c = vp0.shape[0]
    cdef int n_bins = vp0.shape[2]
    cdef int c1, c2, m, b, m_lo, m_hi
    cdef double complex b0p, b1p, b2p, b0x, b1x, b2x, b0y, b1y, b2y
    cdef double complex v0p, v1p, v0n, v1n

    p_both = numpy.zeros((2 * n_c, 9, 2 * n_bins), dtype=numpy.complex128)
    vh_both = numpy.zeros((2 * n_c, 2 * n_bins, 9), dtype=numpy.complex128)
    cdef double complex[:, :, ::1] p_v = p_both
    cdef double complex[:, :, ::1] vh_v = vh_both

    for c2 in range(n_c):
        m_lo = c_m_lo[c2]
        m_hi = c_m_hi[c2]
        for m in range(m_lo, m_hi + 1):
            for b in range(n_bins):
                vh_v[c2, b, m] = conj(vp0[c2, m, b])
                vh_v[c2, n_bins + b, m] = conj(vp1[c2, m, b])
                vh_v[n_c + c2, b, m] = conj(vn0[c2, m, b])
                vh_v[n_c + c2, n_bins + b, m] = conj(vn1[c2, m, b])

        for c1 in range(n_c):
            m_lo = c_m_lo[c1]
            m_hi = c_m_hi[c1]
            for m in range(m_lo, m_hi + 1):
                for b in range(n_bins):
                    b0p = b0_pp[c1, c2, b]
                    b1p = b1_pp[c1, c2, b]
                    b2p = b2_pp[c1, c2, b]
                    b0x = b0_pn[c1, c2, b]
                    b1x = b1_pn[c1, c2, b]
                    b2x = b2_pn[c1, c2, b]
                    b0y = conj(b0_pn[c2, c1, b])
                    b1y = conj(b1_pn[c2, c1, b])
                    b2y = conj(b2_pn[c2, c1, b])

                    v0p = vp0[c1, m, b]
                    v1p = vp1[c1, m, b]
                    v0n = vn0[c1, m, b]
                    v1n = vn1[c1, m, b]

                    p_v[c2, m, b] += b0p * v0p + b1p * v1p + b0y * v0n + b1y * v1n
                    p_v[c2, m, n_bins + b] += b1p * v0p + b2p * v1p + b1y * v0n + b2y * v1n
                    p_v[n_c + c2, m, b] += b0p * v0n + b1p * v1n + b0x * v0p + b1x * v1p
                    p_v[n_c + c2, m, n_bins + b] += b1p * v0n + b2p * v1n + b1x * v0p + b2x * v1p

    return p_both, vh_both



