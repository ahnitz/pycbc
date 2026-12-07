""" Optimized inner loop functions for the relative likelihood model
"""
cdef extern from "complex.h" nogil:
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
cimport libc.math as cmath
from scipy.special import roots_legendre as _roots_legendre
from scipy.special.cython_special cimport i0e as cs_i0e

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


cdef struct _DPar:
    double dref, d0, d1, ts, pl0, pla, lnd0, idln
    double *tab
    int ntab
    bint is_pl
cdef inline void _lag6_w(double u, double *lv) noexcept nogil:
    cdef double d0 = u, d1 = u - 1.0, d2 = u - 2.0, d3 = u - 3.0, d4 = u - 4.0, d5 = u - 5.0
    lv[0], lv[1], lv[2], lv[3], lv[4], lv[5] = -(d1 * d2 * d3 * d4 * d5) / 120.0, (d0 * d2 * d3 * d4 * d5) / 24.0, -(d0 * d1 * d3 * d4 * d5) / 12.0, (d0 * d1 * d2 * d4 * d5) / 12.0, -(d0 * d1 * d2 * d3 * d5) / 24.0, (d0 * d1 * d2 * d3 * d4) / 120.0
@cython.boundscheck(False)
@cython.wraparound(False)
@cython.cdivision(True)
def summary_time_grid_c(double[::1] freqs, double complex[:, ::1] wd_h0, long[::1] bin_edges, double[::1] f_mid, double t_min, double dt_g, int n_t):
    """Compute time-grid relative-binning summary arrays (a0, a1)."""
    cdef int n_c = wd_h0.shape[0], n_bins = bin_edges.shape[0] - 1, n_f = freqs.shape[0], stride = 1 if n_t < 48 else (16 if (n_t // 12) >= 16 else (n_t // 12)), n_ct = ((n_t - 1) // stride + 6) if stride > 1 else n_t, b, i, i1, s0, s1, m, g, q, r, c, scnt, any_nz
    cdef double df0 = (freqs[1] - freqs[0]) if n_f > 1 else 0.0, dt_c = dt_g * stride, t_c0 = t_min - 2.0 * dt_c, w_max = (0.10 / (M_PI * dt_c)) if stride > 1 else 1e300, f_sub, fv, fp, dfm, ph, wr, wi, w1r, w1i, nxt, cr, ci, dr, di, a0r, a0i, a1r, a1i
    a0 = numpy.zeros((n_c, n_bins, n_t), dtype=numpy.complex128); a1 = numpy.zeros((n_c, n_bins, n_t), dtype=numpy.complex128)
    cdef double complex[:, :, ::1] a0v = a0, a1v = a1
    cdef double[::1] er = numpy.empty(n_ct), ei = numpy.empty(n_ct), rr = numpy.empty(n_ct), ri = numpy.empty(n_ct)
    cdef double[:, ::1] c0r = numpy.empty((n_c, n_ct)), c0i = numpy.empty((n_c, n_ct)), c1r = numpy.empty((n_c, n_ct)), c1i = numpy.empty((n_c, n_ct)), lw = numpy.zeros((stride, 6))
    with nogil:
        if stride > 1:
            for r in range(stride): _lag6_w(2.0 + (<double>r) / (<double>stride), &lw[r, 0])
        for m in range(n_ct): ph = MINUS_TWO_PI * df0 * ((t_c0 + m * dt_c) if stride > 1 else (t_min + m * dt_g)); rr[m], ri[m] = cmath.cos(ph), cmath.sin(ph)
        for b in range(n_bins):
            s0, i1 = bin_edges[b], bin_edges[b + 1]
            while s0 < i1:
                s1 = s0 + 1
                if stride > 1:
                    while s1 < i1 and (freqs[s1] - freqs[s0]) <= w_max: s1 += 1
                    f_sub = 0.5 * (freqs[s0] + freqs[s1 - 1])
                else: s1, f_sub = i1, 0.0
                for c in range(n_c):
                    for m in range(n_ct): c0r[c, m] = c0i[c, m] = c1r[c, m] = c1i[c, m] = 0.0
                scnt, fp = 4096, -1e300
                for i in range(s0, s1):
                    fv, any_nz = freqs[i], 0
                    for c in range(n_c):
                        if real(wd_h0[c, i]) != 0.0 or imag(wd_h0[c, i]) != 0.0: any_nz = 1; break
                    if scnt >= 2048 or df0 <= 0.0 or cmath.fabs((fv - fp) - df0) > 1e-11:
                        if any_nz:
                            for m in range(n_ct): ph = MINUS_TWO_PI * (fv - f_sub) * ((t_c0 + m * dt_c) if stride > 1 else (t_min + m * dt_g)); er[m], ei[m] = cmath.cos(ph), cmath.sin(ph)
                        scnt = 0 if any_nz else 4096
                    else:
                        for m in range(n_ct): nxt = er[m] * rr[m] - ei[m] * ri[m]; ei[m] = er[m] * ri[m] + ei[m] * rr[m]; er[m] = nxt; scnt += 1
                    fp, dfm = fv, fv - f_mid[b]
                    if not any_nz: continue
                    for c in range(n_c):
                        wr, wi = real(wd_h0[c, i]), imag(wd_h0[c, i]); w1r, w1i = wr * dfm, wi * dfm
                        if wr == 0.0 and wi == 0.0: continue
                        for m in range(n_ct): c0r[c, m] += wr * er[m] - wi * ei[m]; c0i[c, m] += wr * ei[m] + wi * er[m]; c1r[c, m] += w1r * er[m] - w1i * ei[m]; c1i[c, m] += w1r * ei[m] + w1i * er[m]
                if stride == 1:
                    for c in range(n_c):
                        for m in range(n_t): a0v[c, b, m], a1v[c, b, m] = c0r[c, m] + 1j * c0i[c, m], c1r[c, m] + 1j * c1i[c, m]
                else:
                    ph = MINUS_TWO_PI * f_sub * t_min; cr, ci = cmath.cos(ph), cmath.sin(ph); ph = MINUS_TWO_PI * f_sub * dt_g; dr, di = cmath.cos(ph), cmath.sin(ph)
                    for g in range(n_t):
                        q, r = g // stride, g - (g // stride) * stride
                        for c in range(n_c):
                            a0r = a0i = a1r = a1i = 0.0
                            for m in range(6): a0r += c0r[c, q + m] * lw[r, m]; a0i += c0i[c, q + m] * lw[r, m]; a1r += c1r[c, q + m] * lw[r, m]; a1i += c1i[c, q + m] * lw[r, m]
                            a0v[c, b, g] += (a0r * cr - a0i * ci) + 1j * (a0r * ci + a0i * cr); a1v[c, b, g] += (a1r * cr - a1i * ci) + 1j * (a1r * ci + a1i * cr)
                        nxt = cr * dr - ci * di; ci = cr * di + ci * dr; cr = nxt
                s0 = s1
    return a0, a1
@cython.boundscheck(False)
@cython.wraparound(False)
def harmonics_q_c(double complex[:, :, ::1] mpp, double complex[:, :, ::1] mpn, double complex[:, :, ::1] mnn, double complex[:, ::1] y_p, double complex[:, ::1] y_n, long[::1] rows_p, long[::1] rows_n, int max_qm, bint al):
    """Evaluate quadratic harmonic arrays (q0, qpn, qnp) directly."""
    cdef int m_pts = y_p.shape[0], nu = y_p.shape[1], nq = 2 * max_qm + 1, m, k1, k2, r1, r2, n_ord, n_neg
    cdef double complex yp1, yn1, vpn
    q0 = numpy.zeros((m_pts, nq), dtype=numpy.complex128); qpn = numpy.zeros((m_pts, nq), dtype=numpy.complex128); qnp = numpy.zeros((m_pts, nq), dtype=numpy.complex128)
    cdef double complex[:, ::1] q0v = q0, qpnv = qpn, qnpv = qnp
    with nogil:
        for m in range(m_pts):
            for k1 in range(nu):
                yp1, yn1, r1 = y_p[m, k1], y_n[m, k1], rows_p[k1]
                for k2 in range(nu):
                    r2 = rows_p[k2]; n_ord = r2 - r1; n_neg = n_ord if al else (rows_n[k2] - rows_n[k1])
                    if -max_qm <= n_ord <= max_qm: q0v[m, n_ord + max_qm] += yp1 * mpp[m, k1, k2] * conj(y_p[m, k2])
                    if -max_qm <= n_neg <= max_qm: q0v[m, n_neg + max_qm] += yn1 * mnn[m, k1, k2] * conj(y_n[m, k2])
                    n_ord = n_ord if al else (rows_n[k2] - r1)
                    if -max_qm <= n_ord <= max_qm: vpn = yp1 * mpn[m, k1, k2] * conj(y_n[m, k2]); qpnv[m, n_ord + max_qm] += vpn; qnpv[m, max_qm - n_ord] += conj(vpn)
    return q0, qpn, qnp
@cython.boundscheck(False)
@cython.wraparound(False)
def eval_z_small_c(float complex[:, ::1] wa_c, float complex[:, ::1] rc, long[::1] b_starts, double[::1] f_hets, long[:, ::1] st_cols, double[::1] u_frac, double dt_g):
    """Direct 6-pt de-heterodyned evaluation for small point batches (<= 8)."""
    cdef int n_pts = st_cols.shape[0], n_b = b_starts.shape[0] - 1, n_k = rc.shape[1], j, b, i, k, m, col
    cdef double ph, theta, lv[6]
    cdef double complex ce_step, wc, cs[6]
    out = numpy.zeros((n_pts, n_k), dtype=numpy.complex128)
    cdef double complex[:, ::1] ov = out
    with nogil:
        for j in range(n_pts):
            _lag6_w(u_frac[j], lv)
            for b in range(n_b):
                theta = 2.0 * M_PI * f_hets[b] * dt_g; ce_step = cmath.cos(theta) + 1j * cmath.sin(theta); ph = -theta * u_frac[j]; cs[0] = cmath.cos(ph) + 1j * cmath.sin(ph)
                for m in range(1, 6): cs[m] = cs[m - 1] * ce_step
                for m in range(6):
                    col = st_cols[j, m]
                    for i in range(b_starts[b], b_starts[b + 1]):
                        wc = (lv[m] * cs[m]) * <double complex>wa_c[col, i]
                        for k in range(n_k): ov[j, k] += wc * <double complex>rc[i, k]
    return out
@cython.boundscheck(False)
@cython.wraparound(False)
def z_lagrange6_c(float complex[:, :, ::1] z_bands, long[:, ::1] st_cols, double[::1] u_frac, double dt_g, double[::1] f_hets):
    """6-pt de-heterodyned multi-band Lagrange interpolation -> (n_pts, n_k)."""
    cdef int n_b = z_bands.shape[0], n_pts = st_cols.shape[0], n_k = z_bands.shape[2], j, b, k, m, col
    cdef double theta, ph, lv[6]
    cdef double complex e0, ce_step, w
    cdef double complex[:, ::1] ce_k = numpy.empty((n_b, 6), dtype=numpy.complex128)
    for b in range(n_b):
        theta = 2.0 * M_PI * f_hets[b] * dt_g; ce_step = cmath.cos(theta) + 1j * cmath.sin(theta); ce_k[b, 0] = 1.0
        for m in range(1, 6): ce_k[b, m] = ce_k[b, m - 1] * ce_step
    out = numpy.zeros((n_pts, n_k), dtype=numpy.complex128)
    cdef double complex[:, ::1] out_v = out
    with nogil:
        for j in range(n_pts):
            _lag6_w(u_frac[j], lv)
            for b in range(n_b):
                ph = -2.0 * M_PI * f_hets[b] * dt_g * u_frac[j]; e0 = cmath.cos(ph) + 1j * cmath.sin(ph)
                for m in range(6):
                    col, w = st_cols[j, m], lv[m] * (e0 * ce_k[b, m])
                    for k in range(n_k): out_v[j, k] += w * <double complex>z_bands[b, col, k]
    return out
_X12_A, _W12_A = _roots_legendre(12); _X8_A, _W8_A = _roots_legendre(8); _X4_A, _W4_A = _roots_legendre(4); _HX4_A, _HW4_A = numpy.polynomial.hermite_e.hermegauss(4); _PSI16_A = (2.0 * numpy.pi / 16.0) * numpy.arange(16, dtype=numpy.float64); _PHI32_A = ((2.0 * numpy.pi / 32.0) * numpy.arange(16, dtype=numpy.float64))[:, None] * numpy.arange(9, dtype=numpy.float64)[None, :]
cdef double[::1] _GL12_X = numpy.ascontiguousarray(_X12_A, float), _GL12_LW = numpy.ascontiguousarray(numpy.log(_W12_A), float), _GL8_X = numpy.ascontiguousarray(_X8_A, float), _GL8_LW = numpy.ascontiguousarray(numpy.log(_W8_A), float), _GL4_X = numpy.ascontiguousarray(_X4_A, float), _GL4_LW = numpy.ascontiguousarray(numpy.log(_W4_A), float), _GH4_X = numpy.ascontiguousarray(_HX4_A, float), _GH4_W = numpy.ascontiguousarray(_HW4_A, float)
cdef double complex[::1] _PSI16_S1 = numpy.ascontiguousarray(numpy.cos(_PSI16_A) - 1j * numpy.sin(_PSI16_A), complex), _PSI16_S2 = numpy.ascontiguousarray(numpy.asarray(_PSI16_S1) ** 2, complex)
cdef double[:, ::1] _PHI32_C = numpy.ascontiguousarray(numpy.cos(_PHI32_A), float), _PHI32_S = numpy.ascontiguousarray(numpy.sin(_PHI32_A), float)
cdef inline double _logpdf_d_c(double d, _DPar *dp) noexcept nogil:
    if dp.is_pl: return dp.pl0 + dp.pla * cmath.log(d)
    cdef double pos = (cmath.log(d) - dp.lnd0) * dp.idln
    cdef int idx = 0 if <int>cmath.floor(pos) < 0 else (dp.ntab - 2 if <int>cmath.floor(pos) > dp.ntab - 2 else <int>cmath.floor(pos))
    return dp.tab[idx] + (pos - idx) * (dp.tab[idx + 1] - dp.tab[idx])
cdef inline double _lse_c(double *v, int n, double mv) noexcept nogil:
    cdef double acc = 0.0
    cdef int i
    for i in range(n): acc += cmath.exp(v[i] - mv)
    return mv + cmath.log(acc)
cdef inline double _logaddexp_c(double a, double b) noexcept nogil:
    if a < -1e290 or b < -1e290: return b if a < -1e290 else a
    return (a + cmath.log1p(cmath.exp(b - a))) if a >= b else (b + cmath.log1p(cmath.exp(a - b)))
cdef double _gl_seg_c(double sh, double hh, double da, double db, int n_gl, double[::1] gx, double[::1] glw, bint phase, bint u_mode, _DPar *dp) noexcept nogil:
    cdef int k
    cdef double vals[16], m = 0.5 * (da + db) if u_mode else 0.5 * (cmath.log(da) + cmath.log(db)), h = 0.5 * (db - da) if u_mode else 0.5 * (cmath.log(db) - cmath.log(da)), lh = cmath.log(h), arg, dn, lwn, u, x, lmax = -1e300
    for k in range(n_gl):
        arg = m + h * gx[k]; dn = (1.0 / arg) if u_mode else cmath.exp(arg); u = arg if u_mode else (1.0 / dn); lwn = lh + glw[k] + (dp.pl0 + ((2.0 + dp.pla) if u_mode else (1.0 + dp.pla)) * cmath.log(dn) if dp.is_pl else (2.0 * cmath.log(dn) if u_mode else cmath.log(dn)) + _logpdf_d_c(dn, dp))
        vals[k] = (((x := cmath.fabs(sh) * u) + cmath.log(cs_i0e(x)) - 0.5 * hh * u * u) if phase else (sh * u - 0.5 * hh * u * u)) + lwn; lmax = vals[k] if vals[k] > lmax else lmax
    return _lse_c(vals, n_gl, lmax)
cdef double _dist_gl_scalar_c(double sh_raw, double hh_raw, bint phase, _DPar *dp) noexcept nogil:
    cdef double sh_f = sh_raw * dp.dref, hh_f = hh_raw * dp.dref * dp.dref, umin, umax, sig, amp, uc, ulo, uhi, b, du, d_hi, d_lo, dm, res, rho, p_exp, acc, t, w
    if hh_f <= 0.0: return 0.0
    umin, umax, sig, amp = 1.0 / dp.d1, 1.0 / dp.d0, 1.0 / cmath.sqrt(hh_f), cmath.fabs(sh_f) if phase else sh_f; uc = cmath.fmin(umax, cmath.fmax(umin, amp / hh_f)); ulo, uhi, rho = cmath.fmax(umin, uc - 5.2 * sig), cmath.fmin(umax, uc + 5.2 * sig), amp * sig
    cdef int k
    cdef bint need_tail
    if not phase and sh_f < 0.0: b = hh_f * umin - sh_f; du = (-b + cmath.sqrt(b * b + 50.0 * hh_f)) / hh_f; ulo, uhi = umin, cmath.fmin(umax, umin + cmath.fmin(du, 5.2 * sig))
    if dp.is_pl and rho >= 12.0 and (phase or sh_f > 0.0) and ulo > umin * (1.0 + 1e-12) and uhi < umax * (1.0 - 1e-12) and rho >= dp.ts:
        p_exp, acc = 2.0 + dp.pla, 0.0
        for k in range(4): t = 1.0 + _GH4_X[k] / rho; w = (1.0 / (t * t * t * t)) if p_exp == 4.0 else cmath.pow(t, -p_exp); w *= cs_i0e(rho * (rho + _GH4_X[k])) if phase else 1.0; acc += _GH4_W[k] * w
        return dp.pl0 + 0.5 * rho * rho + cmath.log((acc * sig / (uc * uc * uc * uc)) if p_exp == 4.0 else (acc * sig * cmath.pow(uc, -p_exp)))
    d_hi, d_lo = 1.0 / uhi, 1.0 / ulo; need_tail = (rho < dp.ts) or ((rho < 12.0) and ((ulo <= umin * (1.0 + 1e-12)) or (uhi >= umax * (1.0 - 1e-12))))
    if (uhi / ulo) <= 2.5: res = _gl_seg_c(amp, hh_f, ulo, uhi, 12, _GL12_X, _GL12_LW, phase, 1, dp)
    else: dm = cmath.sqrt(d_hi * d_lo); res = _logaddexp_c(_gl_seg_c(amp, hh_f, d_hi, dm, 12, _GL12_X, _GL12_LW, phase, 0, dp), _gl_seg_c(amp, hh_f, dm, d_lo, 12, _GL12_X, _GL12_LW, phase, 0, dp))
    if need_tail and d_hi > dp.d0 * (1.0 + 1e-12): res = _logaddexp_c(res, _gl_seg_c(amp, hh_f, dp.d0, d_hi, 8, _GL8_X, _GL8_LW, phase, 0, dp))
    if need_tail and d_lo < dp.d1 * (1.0 - 1e-12): res = _logaddexp_c(res, _gl_seg_c(amp, hh_f, d_lo, dp.d1, 8, _GL8_X, _GL8_LW, phase, 0, dp))
    return res
cdef inline double _ell_approx_c(double sh, double hh, _DPar *dp, bint log_prior) noexcept nogil:
    cdef double su = sh * dp.dref, hu = hh * dp.dref * dp.dref, uc = cmath.fmin(1.0 / dp.d0, cmath.fmax(1.0 / dp.d1, su / cmath.fmax(hu, 1e-300))), val = su * uc - 0.5 * hu * uc * uc
    return (val - cmath.log(uc)) if log_prior else (val if su > 0.0 else 0.0)
cdef inline void _eval_sh_hh_c(double phi, double *cm_r, double *cm_i, double *qc_r, double *qc_i, int mc, double *sh_out, double *hh_out) noexcept nogil:
    cdef int m, m_max = 4 if mc < 4 else mc
    cdef double c1 = cmath.cos(phi), s1 = cmath.sin(phi), cm = c1, sm = s1, nxt, sh = cm_r[0], hh = qc_r[0]
    for m in range(1, m_max + 1):
        if m <= 4: sh += cm_r[m] * cm + cm_i[m] * sm
        if m <= mc: hh += qc_r[m] * cm - qc_i[m] * sm
        nxt = cm * c1 - sm * s1; sm = sm * c1 + cm * s1; cm = nxt
    sh_out[0], hh_out[0] = sh, cmath.fmax(hh, 0.0)
cdef void _rot_psi_s1_c(double complex[:, ::1] cp, double complex[:, ::1] cn, double complex[:, ::1] q0, double complex[:, ::1] qpn, double complex[:, ::1] qnp, int j, int mc, bint no_qm, double complex s1, double complex s2, double *cm_r, double *cm_i, double *qc_r, double *qc_i) noexcept nogil:
    cdef double complex cs1 = conj(s1), cs2 = conj(s2), v, qp, qn, qc
    cdef int m, n
    v = s1 * cp[j, 0] + cs1 * cn[j, 0]; cm_r[0], cm_i[0] = real(v), 0.0; v = q0[j, mc] + s2 * qpn[j, mc] + cs2 * qnp[j, mc]; qc_r[0], qc_i[0] = real(v), 0.0
    for m in range(1, 5): v = s1 * cp[j, m] + cs1 * cn[j, m]; cm_r[m], cm_i[m] = real(v), imag(v)
    if not no_qm:
        for n in range(1, mc + 1): qp = q0[j, mc + n] + s2 * qpn[j, mc + n] + cs2 * qnp[j, mc + n]; qn = q0[j, mc - n] + s2 * qpn[j, mc - n] + cs2 * qnp[j, mc - n]; qc = qn + conj(qp); qc_r[n], qc_i[n] = real(qc), imag(qc)
cdef inline double _refine_phi_c(double phi0, double *cm_r, double *cm_i, double *qc_r, double *qc_i, int mc, _DPar *dp, double *sig_out, double *val_out) noexcept nogil:
    cdef int it, m, m_max = 4 if mc < 4 else mc
    cdef double phi = phi0, c1, s1, cm, sm, nxt, sh, sh1, sh2, hh, hh1, hh2, u, e0, g1, g2 = -10.0
    for it in range(3):
        c1, s1, sh, sh1, sh2, hh, hh1, hh2 = cmath.cos(phi), cmath.sin(phi), cm_r[0], 0.0, 0.0, qc_r[0], 0.0, 0.0; cm, sm = c1, s1
        for m in range(1, m_max + 1):
            if m <= 4: e0 = cm_r[m] * cm + cm_i[m] * sm; sh += e0; sh1 += m * (-cm_r[m] * sm + cm_i[m] * cm); sh2 -= (m * m) * e0
            if m <= mc: e0 = qc_r[m] * cm - qc_i[m] * sm; hh += e0; hh1 += m * (-qc_r[m] * sm - qc_i[m] * cm); hh2 -= (m * m) * e0
            nxt = cm * c1 - sm * s1; sm = sm * c1 + cm * s1; cm = nxt
        hh = cmath.fmax(hh, 1e-300); u = cmath.fmin(1.0 / dp.d0, cmath.fmax(1.0 / dp.d1, (sh * dp.dref) / (hh * dp.dref * dp.dref))); g1 = u * dp.dref * sh1 - 0.5 * u * u * dp.dref * dp.dref * hh1; nxt = sh1 - u * dp.dref * hh1; g2 = u * dp.dref * sh2 - 0.5 * u * u * dp.dref * dp.dref * hh2 + (nxt * nxt) / hh
        if it == 2 or cmath.fabs(g1) < 1e-6: break
        phi += cmath.fmin(0.20, cmath.fmax(-0.20, (-g1 / g2) if g2 < -1e-6 else (0.05 if g1 > 0.0 else -0.05)))
    sig_out[0], val_out[0] = (1.0 / cmath.sqrt(cmath.fmax(-g2, 1.0)) if g2 < -1e-6 else 0.5), _ell_approx_c(sh, hh, dp, 1)
    return cmath.fmod(phi + 20.0 * M_PI, 2.0 * M_PI)
cdef inline double _scan_max_phi_c(double *cm_r, double *cm_i, double *qc_r, double *qc_i, int mc, _DPar *dp, bint log_prior, int refine_mode, double *ell_phi, double *xc_out, double *sig_out) noexcept nogil:
    cdef int k, m, kp = 0
    cdef double dp32 = 2.0 * M_PI / 32.0, se, so, he, ho, e0, e1, mp = -1e300, sig_t = 0.2, v_r = -1e300, xc_r = 0.0, s2_t = 0.2, v2_r = -1e300, x2_r = 0.0
    for k in range(16):
        se, so, he, ho = cm_r[0] + cm_r[2] * _PHI32_C[k, 2] + cm_i[2] * _PHI32_S[k, 2] + cm_r[4] * _PHI32_C[k, 4] + cm_i[4] * _PHI32_S[k, 4], cm_r[1] * _PHI32_C[k, 1] + cm_i[1] * _PHI32_S[k, 1] + cm_r[3] * _PHI32_C[k, 3] + cm_i[3] * _PHI32_S[k, 3], qc_r[0], 0.0
        for m in range(1, mc + 1):
            if (m & 1) == 0: he += qc_r[m] * _PHI32_C[k, m] - qc_i[m] * _PHI32_S[k, m]
            else: ho += qc_r[m] * _PHI32_C[k, m] - qc_i[m] * _PHI32_S[k, m]
        e0, e1 = _ell_approx_c(se + so, cmath.fmax(he + ho, 0.0), dp, log_prior), _ell_approx_c(se - so, cmath.fmax(he - ho, 0.0), dp, log_prior)
        if e0 > mp: mp, kp = e0, k
        if e1 > mp: mp, kp = e1, k + 16
        if ell_phi != NULL and (k & 1) == 0: ell_phi[k >> 1], ell_phi[(k >> 1) + 8] = e0, e1
    if refine_mode >= 1:
        xc_r = _refine_phi_c(kp * dp32, cm_r, cm_i, qc_r, qc_i, mc, dp, &sig_t, &v_r); x2_r = _refine_phi_c(((kp + 16) & 31) * dp32, cm_r, cm_i, qc_r, qc_i, mc, dp, &s2_t, &v2_r)
        if v2_r > v_r: xc_r, sig_t, v_r = x2_r, s2_t, v2_r
    if xc_out != NULL: xc_out[0], sig_out[0] = xc_r, sig_t
    return cmath.fmax(mp, v_r)
cdef int _tile_gl_nodes(int n_pk, double xc0, double w0, double xc1, double w1, double period, double *out_x, double *out_lw) noexcept nogil:
    cdef int k, cnt = 0, m, n_seg, ing[4]
    cdef double d12, sc, shift, t1, mid, half, lhalf, ia[4], ib[4]
    if n_pk == 0:
        for k in range(8): out_x[k], out_lw[k] = (k + 0.5) * (period / 8.0), -cmath.log(8.0)
        return 8
    if n_pk == 2:
        d12 = cmath.fmin(cmath.fabs(xc1 - xc0), period - cmath.fabs(xc1 - xc0))
        if d12 < 0.05: n_pk = 1
        elif (w0 + w1) >= 0.98 * d12: sc = 0.98 * d12 / (w0 + w1); w0 *= sc; w1 *= sc
    shift = cmath.fmod(xc0 - w0 + 2.0 * period, period); ia[0], ib[0], ing[0], ia[1], ing[1] = 0.0, 2.0 * w0, 8, 2.0 * w0, 4
    if n_pk == 1: ib[1], n_seg = period, 2
    else: t1 = cmath.fmin(period - w1 - 1e-9, cmath.fmax(2.0 * w0 + w1 + 1e-9, cmath.fmod(xc1 - shift + 2.0 * period, period))); ib[1], ia[2], ib[2], ing[2], ia[3], ib[3], ing[3], n_seg = t1 - w1, t1 - w1, t1 + w1, 8, t1 + w1, period, 4, 4
    for m in range(n_seg):
        if ib[m] - ia[m] <= 1e-12: continue
        mid, half = 0.5 * (ia[m] + ib[m]), 0.5 * (ib[m] - ia[m]); lhalf = cmath.log(half / period)
        for k in range(ing[m]): out_x[cnt] = cmath.fmod(shift + mid + half * (_GL8_X[k] if ing[m] == 8 else _GL4_X[k]) + 2.0 * period, period); out_lw[cnt] = lhalf + (_GL8_LW[k] if ing[m] == 8 else _GL4_LW[k]); cnt += 1
    return cnt
cdef int _periodic_gl_nodes_c(bint _u, double *ell_scan, double y_max, double *cm_r, double *cm_i, double *qc_r, double *qc_i, int mc, _DPar *dp_p, double *out_x, double *out_lw) noexcept nogil:
    cdef int i, nc, m, n_pk = 0, i0 = -1, i1 = -1, kp = 0, c_idx[2]
    cdef double period = 2.0 * M_PI, dp = period / 16.0, y_min = 1e300, v0 = -1e300, v1 = -1e300, p_thr, xc, sig, val, bx0 = 0.0, bv0 = -1e300, bw0 = 0.1, bx1 = 0.0, bv1 = -1e300, bw1 = 0.1, w_est, yl, ym, yr, d1, d2, delta
    for i in range(16): y_min = ell_scan[i] if ell_scan[i] < y_min else y_min; kp = i if ell_scan[i] > ell_scan[kp] else kp
    if (y_max - y_min) < 5.0: return _tile_gl_nodes(0, 0.0, 0.0, 0.0, 0.0, period, out_x, out_lw)
    for i in range(16):
        if ell_scan[i] >= ell_scan[(i + 15) % 16] and ell_scan[i] >= ell_scan[(i + 1) % 16]:
            if ell_scan[i] > v0: v1, i1, v0, i0 = v0, i0, ell_scan[i], i
            elif ell_scan[i] > v1: v1, i1 = ell_scan[i], i
    if i0 < 0: i0 = kp
    p_thr = cmath.fmax(18.0, 0.12 * cmath.fmax(y_max, 0.0)); c_idx[0], c_idx[1], nc = i0, i1, (2 if i1 >= 0 and ell_scan[i1] >= y_max - p_thr else 1)
    for m in range(nc):
        i = c_idx[m]; yl, ym, yr = ell_scan[(i + 15) % 16], ell_scan[i], ell_scan[(i + 1) % 16]; d2, d1 = yl - 2.0 * ym + yr, 0.5 * (yr - yl); delta = cmath.fmin(0.5, cmath.fmax(-0.5, -d1 / d2)) if d2 < -1e-9 else 0.0
        xc = _refine_phi_c(cmath.fmod((i + delta) * dp + 2.0 * period, period), cm_r, cm_i, qc_r, qc_i, mc, dp_p, &sig, &val); w_est = cmath.fmin(0.42 * period, cmath.fmax(0.02, 4.5 * sig))
        if n_pk == 0: bx0, bv0, bw0, n_pk = xc, val, w_est, 1
        elif val >= bv0 - 16.0: bx1, bv1, bw1, n_pk = xc, val, w_est, 2
    if n_pk == 2 and bv1 > bv0: bx0, bx1, bv0, bv1, bw0, bw1 = bx1, bx0, bv1, bv0, bw1, bw0
    return _tile_gl_nodes(n_pk, bx0, bw0, bx1, bw1, period, out_x, out_lw)
cdef inline double _eval_psi_max_c(double psi, double complex[:, ::1] cp, double complex[:, ::1] cn, double complex[:, ::1] q0, double complex[:, ::1] qpn, double complex[:, ::1] qnp, int j, int mc, bint use_i0e, _DPar *dp, double *ell_phi) noexcept nogil:
    cdef double cm_r[5], cm_i[5], qc_r[9], qc_i[9]
    cdef double complex s1 = cmath.cos(2.0 * psi) - 1j * cmath.sin(2.0 * psi)
    _rot_psi_s1_c(cp, cn, q0, qpn, qnp, j, mc, use_i0e, s1, s1 * s1, cm_r, cm_i, qc_r, qc_i)
    return _ell_approx_c(cmath.hypot(cm_r[2], cm_i[2]), cmath.fmax(qc_r[0], 0.0), dp, 1) if use_i0e else _scan_max_phi_c(cm_r, cm_i, qc_r, qc_i, mc, dp, 1, 1, ell_phi, NULL, NULL)
cdef inline void _psi_mix_eval_c(double psi, double w_u, double w_b, double *fb, double *pb, int n_g, double *wg, double *mug, double *sigg, double *cdf_out, double *pdf_out) noexcept nogil:
    cdef double dp = M_PI / 16.0, c = w_u * (psi / M_PI), p = w_u / M_PI, r, z0, s0, cut, x, xr, gval
    cdef int k = <int>(psi / dp), m
    k = 0 if k < 0 else (15 if k > 15 else k); c += w_b * (fb[k] + pb[k] * (psi - k * dp) / dp); p += w_b * pb[k] / dp
    for m in range(n_g):
        r = 1.4142135623730951 * sigg[m]; z0 = cmath.erf(0.5 * M_PI / r); s0 = -mug[m] if mug[m] <= 0.5 * M_PI else M_PI - mug[m]; cut = (mug[m] + 0.5 * M_PI) if mug[m] <= 0.5 * M_PI else (mug[m] - 0.5 * M_PI)
        x = cmath.fmod(psi - mug[m] + 2.5 * M_PI, M_PI) - 0.5 * M_PI; xr = x / sigg[m]; gval = (cmath.erf(x / r) - cmath.erf(s0 / r)) / (2.0 * z0) + (1.0 if psi > cut else 0.0); c += wg[m] * gval; p += wg[m] * cmath.exp(-0.5 * xr * xr) / (2.5066282746310002 * sigg[m] * z0)
    if cdf_out != NULL: cdf_out[0] = c
    if pdf_out != NULL: pdf_out[0] = p
@cython.boundscheck(False)
@cython.wraparound(False)
def sample_psi_marg_phi_dist_c(double complex[:, ::1] cp, double complex[:, ::1] cn, double complex[:, ::1] q0, double complex[:, ::1] qpn, double complex[:, ::1] qnp, double[::1] u_psi, double[::1] lw_base, double dref, double dmin, double dmax, double tail_snr, bint phase, bint is_pl, double pl_ln0, double pl_alpha, double[::1] lp_tab, double ln_d0, double inv_dln, bint screen_only=0):
    """5D RQMC conditional psi_J sampler + 1D (phi_0, d_L) quadrature."""
    cdef int n_cells = cp.shape[0], mc = (q0.shape[1] - 1) // 2, n_tab = lp_tab.shape[0], j, i, k, ip, it, nph_nodes, n_ph_acc, use_i0e, i0, i1, kp, nc, n_g, c_idx[2]
    cdef _DPar dp = _DPar(dref=dref, d0=dmin, d1=dmax, ts=tail_snr, pl0=pl_ln0, pla=pl_alpha, lnd0=ln_d0, idln=inv_dln, tab=&lp_tab[0], ntab=n_tab, is_pl=is_pl)
    out = numpy.full(n_cells, -numpy.inf, dtype=numpy.float64); psi_arr = numpy.zeros(n_cells if not screen_only else 1, float); lq_arr = numpy.zeros(n_cells if not screen_only else 1, float)
    if n_cells == 0: return out if screen_only else (out, psi_arr, lq_arr)
    cdef double[::1] out_v = out, cmax_v = numpy.empty(n_cells, float), psi_v = psi_arr, lq_v = lq_arr
    cdef int[::1] flag_v = numpy.empty(n_cells, numpy.int32)
    cdef double dpsi = M_PI / 16.0, g_max = -1e300, g_thr, sh_v, hh_v, ev, lbest, y_min, v1, phi_max, m_phi, umin = 1.0 / dmax, umax = 1.0 / dmin, log_dmax = cmath.log(dmax) + 2.0, su, hu, uc, lub, yl, ym, yr, d1, d2, delta, h1, xc1, sg1, psi_j, b_sum, w_u, w_b, bv0, ws, ut, lo, hi, mid, cmid, pmid, cm_r[5], cm_i[5], qc_r[9], qc_i[9], ell_psi[16], ell_phi[16], phi_x[32], phi_lw[32], phi_vals[32], pb[16], fb[17], wg[2], mug[2], sigg[2], wgr[2]
    cdef double complex s1
    with nogil:
        for j in range(n_cells):
            use_i0e = phase
            if not use_i0e and cp[j, 0] == 0.0 and cp[j, 1] == 0.0 and cp[j, 3] == 0.0 and cp[j, 4] == 0.0 and cn[j, 0] == 0.0 and cn[j, 1] == 0.0 and cn[j, 3] == 0.0 and cn[j, 4] == 0.0:
                use_i0e = 1
                for k in range(1, mc + 1):
                    if q0[j, mc + k] != 0.0 or q0[j, mc - k] != 0.0 or qpn[j, mc + k] != 0.0 or qpn[j, mc - k] != 0.0 or qnp[j, mc + k] != 0.0 or qnp[j, mc - k] != 0.0: use_i0e = 0; break
            lbest, y_min, kp = -1e300, 1e300, 0
            for i in range(16):
                _rot_psi_s1_c(cp, cn, q0, qpn, qnp, j, mc, use_i0e, _PSI16_S1[i], _PSI16_S2[i], cm_r, cm_i, qc_r, qc_i); ev = _ell_approx_c(cmath.hypot(cm_r[2], cm_i[2]), cmath.fmax(qc_r[0], 0.0), &dp, 1) if use_i0e else _scan_max_phi_c(cm_r, cm_i, qc_r, qc_i, mc, &dp, 1, 1, ell_phi, NULL, NULL)
                ell_psi[i] = ev; lbest, kp = (ev, i) if ev > lbest else (lbest, kp); y_min = ev if ev < y_min else y_min
            if screen_only:
                yl, ym, yr = ell_psi[(kp + 15) % 16], ell_psi[kp], ell_psi[(kp + 1) % 16]; d2, d1 = yl - 2.0 * ym + yr, 0.5 * (yr - yl); delta = cmath.fmin(0.5, cmath.fmax(-0.5, -d1 / d2)) if d2 < -1e-9 else 0.0; ev = _eval_psi_max_c((kp + delta) * dpsi, cp, cn, q0, qpn, qnp, j, mc, use_i0e, &dp, ell_phi); out_v[j] = ev if ev > lbest else lbest; continue
            b_sum, fb[0] = 0.0, 0.0
            for i in range(16): pb[i] = cmath.exp(0.5 * (ell_psi[i] + ell_psi[(i + 1) % 16]) - lbest); b_sum += pb[i]
            for i in range(16): pb[i] /= b_sum; fb[i + 1] = fb[i] + pb[i]
            fb[16] = 1.0
            n_g, w_u, w_b = 0, 0.05, 0.95
            if (lbest - y_min) >= 4.0:
                i0, i1, v1 = kp, -1, -1e300
                if use_i0e: i1, v1 = (i0 + 8) % 16, ell_psi[(i0 + 8) % 16]
                else:
                    for i in range(16):
                        if 2 <= ((i - i0 + 16) % 16) <= 14 and ell_psi[i] >= ell_psi[(i + 15) % 16] and ell_psi[i] >= ell_psi[(i + 1) % 16] and ell_psi[i] > v1: v1, i1 = ell_psi[i], i
                c_idx[0], c_idx[1], nc, bv0 = i0, i1, (2 if i1 >= 0 and v1 >= lbest - cmath.fmax(14.0, 0.08 * cmath.fmax(lbest, 0.0)) else 1), -1e300
                for ip in range(nc):
                    i = c_idx[ip]; yl, ym, yr = ell_psi[(i + 15) % 16], ell_psi[i], ell_psi[(i + 1) % 16]; d2, d1 = yl - 2.0 * ym + yr, 0.5 * (yr - yl); delta = cmath.fmin(0.5, cmath.fmax(-0.5, -d1 / d2)) if d2 < -1e-9 else 0.0
                    xc1, sg1 = (i + delta) * dpsi, (1.30 / cmath.sqrt(cmath.fmax(-d2 / (dpsi * dpsi), 1.0)) if d2 < -1e-9 else 0.25)
                    for k in range(2):
                        h1 = (0.35 * dpsi) if k == 0 else cmath.fmin(0.035, cmath.fmax(0.006, 0.7 * sg1))
                        yl = _eval_psi_max_c(xc1 - h1, cp, cn, q0, qpn, qnp, j, mc, use_i0e, &dp, ell_phi); ym = _eval_psi_max_c(xc1, cp, cn, q0, qpn, qnp, j, mc, use_i0e, &dp, ell_phi); yr = _eval_psi_max_c(xc1 + h1, cp, cn, q0, qpn, qnp, j, mc, use_i0e, &dp, ell_phi)
                        d2, d1 = yl - 2.0 * ym + yr, 0.5 * (yr - yl); delta = cmath.fmin(0.8, cmath.fmax(-0.8, -d1 / d2)) if d2 < -1e-9 else 0.0; xc1 += delta * h1; sg1 = 1.30 / cmath.sqrt(cmath.fmax(-d2 / (h1 * h1), 1.0)) if d2 < -1e-9 else sg1
                    mug[ip], sigg[ip], wgr[ip] = cmath.fmod(xc1 + 2.0 * M_PI, M_PI), cmath.fmin(0.45, cmath.fmax(0.005, sg1)), ym + (0.5 * d1 * delta if d2 < -1e-9 else 0.0); bv0 = wgr[ip] if wgr[ip] > bv0 else bv0
                ws, n_g, w_u, w_b = 0.0, nc, 0.015, 0.085
                for ip in range(nc): wg[ip] = cmath.exp(wgr[ip] - bv0) * sigg[ip]; ws += wg[ip]
                for ip in range(nc): wg[ip] = 0.90 * wg[ip] / ws
            ut, lo, hi = cmath.fmin(1.0 - 1e-12, cmath.fmax(1e-12, u_psi[j])), 0.0, M_PI
            for it in range(28):
                mid = 0.5 * (lo + hi); _psi_mix_eval_c(mid, w_u, w_b, fb, pb, n_g, wg, mug, sigg, &cmid, NULL); lo, hi = (lo, mid) if cmid >= ut else (mid, hi)
            psi_j = 0.5 * (lo + hi); _psi_mix_eval_c(psi_j, w_u, w_b, fb, pb, n_g, wg, mug, sigg, NULL, &pmid); psi_v[j], lq_v[j] = psi_j, cmath.log(cmath.fmax(pmid, 1e-300))
            ev = _eval_psi_max_c(psi_j, cp, cn, q0, qpn, qnp, j, mc, use_i0e, &dp, ell_phi); cmax_v[j], flag_v[j] = ev, (1 if use_i0e else 0); g_max = (ev + lw_base[j] - lq_v[j]) if (ev + lw_base[j] - lq_v[j]) > g_max else g_max
        if not screen_only:
            for j in range(n_cells):
                if cmax_v[j] + lw_base[j] - lq_v[j] < g_max - 20.0: continue
                use_i0e, psi_j = flag_v[j], psi_v[j]; s1 = cmath.cos(2.0 * psi_j) - 1j * cmath.sin(2.0 * psi_j); _rot_psi_s1_c(cp, cn, q0, qpn, qnp, j, mc, use_i0e, s1, s1 * s1, cm_r, cm_i, qc_r, qc_i)
                if use_i0e: out_v[j] = _dist_gl_scalar_c(cmath.hypot(cm_r[2], cm_i[2]), cmath.fmax(qc_r[0], 0.0), 1, &dp)
                else:
                    g_thr = cmath.fmax(cmax_v[j] - 18.0, g_max - (lw_base[j] - lq_v[j]) - 20.0); phi_max = _scan_max_phi_c(cm_r, cm_i, qc_r, qc_i, mc, &dp, 1, 1, ell_phi, NULL, NULL); nph_nodes = _periodic_gl_nodes_c(0, ell_phi, phi_max, cm_r, cm_i, qc_r, qc_i, mc, &dp, phi_x, phi_lw); n_ph_acc, m_phi = 0, -1e300
                    for k in range(nph_nodes):
                        _eval_sh_hh_c(phi_x[k], cm_r, cm_i, qc_r, qc_i, mc, &sh_v, &hh_v); su, hu = sh_v * dref, hh_v * dref * dref; uc = cmath.fmin(umax, cmath.fmax(umin, su / cmath.fmax(hu, 1e-300))); lub = su * uc - 0.5 * hu * uc * uc
                        if lub < g_thr - log_dmax or (lub - cmath.log(uc)) < g_thr: continue
                        ev = _dist_gl_scalar_c(sh_v, hh_v, 0, &dp) + phi_lw[k]; phi_vals[n_ph_acc] = ev; n_ph_acc += 1; m_phi = ev if ev > m_phi else m_phi
                    if n_ph_acc > 0 and m_phi > -1e290: out_v[j] = _lse_c(phi_vals, n_ph_acc, m_phi)
    return out if screen_only else (out, psi_arr, lq_arr)
