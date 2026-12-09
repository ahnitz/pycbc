# Copyright (C) 2020  Collin Capano, Alex Nitz
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation; either version 3 of the License, or (at your
# option) any later version.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
# Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.

"""Provides functions and utilities for generating waveforms mode-by-mode."""

import math
from dataclasses import dataclass, replace
from string import Formatter

import lal
import numpy as np

from pycbc import libutils, pnutils
from pycbc.constants import MSUN_SI, PC_SI
from pycbc.types import Array, FrequencySeries, TimeSeries

from . import parameters
from . import waveform as _wf
from .waveform import _check_lal_pars, check_args, props

lalsimulation = libutils.import_optional("lalsimulation")


def _formatdocstr(docstr):
    """Utility for formatting docstrings with parameter information."""
    return docstr.format(
        **{
            _p[1]: getattr(parameters, _p[1])
            .docstr(prefix="    ", include_label=False)
            .lstrip(" ")
            for _p in Formatter().parse(docstr)
            if _p[1] is not None
        }
    )


def _formatdocstrlist(docstr, paramlist, skip_params=None):
    """Utility for formatting docstrings with parameter information."""
    if skip_params is None:
        skip_params = []
    pl = "\n".join(
        [
            _p.docstr(prefix="    ", include_label=False)
            for _p in paramlist
            if _p not in skip_params
        ]
    )
    return docstr.format(params=pl)


def sum_modes(hlms, inclination, phi):
    """
    Applies spherical harmonics and sums modes to produce a plus and cross
    polarization.

    Parameters
    ----------
    hlms : dict
        Dictionary of ``(l, m)`` -> complex ``hlm``. The ``hlm`` may be a
        complex number or array, or complex ``TimeSeries``. All modes in the
        dictionary will be summed.
    inclination : float
        The inclination to use.
    phi : float
        The phase to use.

    Returns
    -------
    complex float or array
        The plus and cross polarization as a complex number. The real part
        gives the plus, the negative imaginary part the cross.

    """
    out = None
    for mode in hlms:
        l, m = mode  # noqa: E741
        hlm = hlms[l, m]
        ylm = lal.SpinWeightedSphericalHarmonic(inclination, phi, -2, l, m)
        if out is None:
            out = ylm * hlm
        else:
            out += ylm * hlm
    return out


def default_modes(approximant):
    """Returns the default modes for the given approximant."""
    # FIXME: this should be replaced to a call to a lalsimulation function,
    # whenever that's added
    if approximant in ["IMRPhenomXPHM", "IMRPhenomXHM"]:
        # according to arXiv:2004.06503
        ma = [(2, 2), (2, 1), (3, 3), (3, 2), (4, 4)]
        # add the -m modes
        ma += [(l, -m) for l, m in ma]  # noqa: E741
    elif approximant in ["IMRPhenomPv3HM", "IMRPhenomHM"]:
        # according to arXiv:1911.06050
        ma = [(2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3)]
        # add the -m modes
        ma += [(l, -m) for l, m in ma]  # noqa: E741
    elif approximant.startswith("NRSur7dq4"):
        # according to arXiv:1905.09300
        ma = [(l, m) for l in [2, 3, 4] for m in range(-l, l + 1)]  # noqa: E741
    elif approximant.startswith("NRHybSur3dq8"):
        # according to arXiv:1812.07865
        ma = [
            (2, 0),
            (2, 1),
            (2, 2),
            (3, 0),
            (3, 1),
            (3, 2),
            (3, 3),
            (4, 2),
            (4, 3),
            (4, 4),
            (5, 5),
        ]
    else:
        raise ValueError(
            "I don't know what the default modes are "
            f"for approximant {approximant}, sorry!"
        )
    return ma


def get_glm(l, m, theta):  # noqa: E741
    r"""
    The maginitude of the :math:`{}_{-2}Y_{\ell m}`.

    The spin-weighted spherical harmonics can be written as
    :math:`{}_{-2}Y_{\ell m}(\theta, \phi) = g_{\ell m}(\theta)e^{i m \phi}`.
    This returns the `g_{\ell m}(\theta)` part. Note that this is real.

    Parameters
    ----------
    l : int
        The :math:`\ell` index of the spherical harmonic.
    m : int
        The :math:`m` index of the spherical harmonic.
    theta : float
        The polar angle (in radians).

    Returns
    -------
    float :
        The amplitude of the harmonic at the given polar angle.

    """
    return lal.SpinWeightedSphericalHarmonic(theta, 0.0, -2, l, m).real


def get_nrsur_modes(**params):
    """
    Generates NRSurrogate waveform mode-by-mode.

    All waveform parameters should be provided as keyword arguments.
    Recognized parameters are listed below. Unrecognized arguments are ignored.

    Parameters
    ----------
    template: object
        An object that has attached properties. This can be used to substitute
        for keyword arguments. A common example would be a row in an xml table.
    approximant : str
        The approximant to generate. Must be one of the ``NRSur*`` models.
    {delta_t}
    {mass1}
    {mass2}
    {spin1x}
    {spin1y}
    {spin1z}
    {spin2x}
    {spin2y}
    {spin2z}
    {f_lower}
    {f_ref}
    {distance}
    {mode_array}

    Returns
    -------
    dict :
        Dictionary of ``(l, m)`` -> ``(h_+, -h_x)`` ``TimeSeries``.

    """
    laldict = _check_lal_pars(params)
    ret = lalsimulation.SimInspiralPrecessingNRSurModes(
        params["delta_t"],
        params["mass1"] * MSUN_SI,
        params["mass2"] * MSUN_SI,
        params["spin1x"],
        params["spin1y"],
        params["spin1z"],
        params["spin2x"],
        params["spin2y"],
        params["spin2z"],
        params["f_lower"],
        params["f_ref"],
        params["distance"] * 1e6 * PC_SI,
        laldict,
        getattr(lalsimulation, params["approximant"]),
    )
    hlms = {}
    while ret:
        hlm = TimeSeries(
            ret.mode.data.data, delta_t=ret.mode.deltaT, epoch=ret.mode.epoch
        )
        hlms[ret.l, ret.m] = (hlm.real(), hlm.imag())
        ret = ret.next
    return hlms


def get_nrhybsur_modes(**params):
    """
    Generates NRHybSur3dq8 waveform mode-by-mode.

    All waveform parameters should be provided as keyword arguments.
    Recognized parameters are listed below. Unrecognized arguments are ignored.

    Parameters
    ----------
    template: object
        An object that has attached properties. This can be used to substitute
        for keyword arguments. A common example would be a row in an xml table.
    approximant : str
        The approximant to generate. Must be one of the ``NRHyb*`` models.
    {delta_t}
    {mass1}
    {mass2}
    {spin1z}
    {spin2z}
    {f_lower}
    {f_ref}
    {distance}
    {mode_array}

    Returns
    -------
    dict :
        Dictionary of ``(l, m)`` -> ``(h_+, -h_x)`` ``TimeSeries``.

    """
    laldict = _check_lal_pars(params)
    ret = lalsimulation.SimIMRNRHybSur3dq8Modes(
        params["delta_t"],
        params["mass1"] * MSUN_SI,
        params["mass2"] * MSUN_SI,
        params["spin1z"],
        params["spin2z"],
        params["f_lower"],
        params["f_ref"],
        params["distance"] * 1e6 * PC_SI,
        laldict,
    )
    hlms = {}
    while ret:
        hlm = TimeSeries(
            ret.mode.data.data, delta_t=ret.mode.deltaT, epoch=ret.mode.epoch
        )
        hlms[ret.l, ret.m] = (hlm.real(), hlm.imag())
        ret = ret.next
    return hlms


get_nrsur_modes.__doc__ = _formatdocstr(get_nrsur_modes.__doc__)
get_nrhybsur_modes.__doc__ = _formatdocstr(get_nrhybsur_modes.__doc__)


def get_lalsimulation_approximant(approximant):
    import lalsimulation as ls

    return {
        "EOBNRv2": ls.EOBNRv2,
        "EOBNRv2HM": ls.EOBNRv2HM,
        "IMRPhenomTPHM": ls.IMRPhenomTPHM,
        "NRSur7dq2": ls.NRSur7dq2,
        "NRSur7dq4": ls.NRSur7dq4,
        "NRHybSur3dq8": ls.NRHybSur3dq8,
        "pSEOBNRv4HM_PA": ls.pSEOBNRv4HM_PA,
        "SEOBNRv4HM_PA": ls.SEOBNRv4HM_PA,
        "SEOBNRv4P": ls.SEOBNRv4P,
        "SEOBNRv4PHM": ls.SEOBNRv4PHM,
        "SpinTaylorT1": ls.SpinTaylorT1,
        "SpinTaylorT4": ls.SpinTaylorT4,
        "SpinTaylorT5": ls.SpinTaylorT5,
        "TaylorT1": ls.TaylorT1,
        "TaylorT2": ls.TaylorT2,
        "TaylorT3": ls.TaylorT3,
        "TaylorT4": ls.TaylorT4,
    }[approximant]


def get_lalsimulation_modes(**params):
    """
    Generates approximant waveform mode-by-mode.

    All waveform parameters should be provided as keyword arguments.
    Recognized parameters are listed below. Unrecognized arguments are ignored.

    Parameters
    ----------
    template: object
        An object that has attached properties. This can be used to substitute
        for keyword arguments. A common example would be a row in an xml table.
    approximant : str
        The approximant to generate. Must be available in ``lalsimulation``.
    {delta_t}
    {mass1}
    {mass2}
    {spin1x}
    {spin1y}
    {spin1z}
    {spin2x}
    {spin2y}
    {spin2z}
    {f_lower}
    {f_ref}
    {distance}
    {mode_array}
    {ell_max}
    {approximant}

    Returns
    -------
    dict :
        Dictionary of ``(l, m)`` -> ``(h_+, -h_x)`` ``TimeSeries``.

    """
    ell_max = 5
    if "ell_max" in params:
        ell_max = params["ell_max"]
    laldict = _check_lal_pars(params)
    ret = lalsimulation.SimInspiralChooseTDModes(
        params["coa_phase"],
        params["delta_t"],
        params["mass1"] * MSUN_SI,
        params["mass2"] * MSUN_SI,
        params["spin1x"],
        params["spin1y"],
        params["spin1z"],
        params["spin2x"],
        params["spin2y"],
        params["spin2z"],
        params["f_lower"],
        params["f_ref"],
        params["distance"] * 1e6 * PC_SI,
        laldict,
        ell_max,
        get_lalsimulation_approximant(params["approximant"]),
    )
    hlms = {}
    while ret:
        hlm = TimeSeries(
            ret.mode.data.data, delta_t=ret.mode.deltaT, epoch=ret.mode.epoch
        )
        hlms[(ret.l, ret.m)] = (hlm.real(), hlm.imag())
        ret = ret.next
    return hlms


def get_imrphenomxh_modes(**params):
    """Generates ``IMRPhenomXHM`` waveforms mode-by-mode."""
    approx = params["approximant"]
    if not approx.startswith("IMRPhenomX"):
        raise ValueError("unsupported approximant")
    mode_array = params.pop("mode_array", None)
    if mode_array is None:
        mode_array = default_modes(approx)
    else:
        # (l, m) only here, see parse_mode_array
        bad = [entry for entry in mode_array if len(entry) != 2]
        if bad:
            raise ValueError(
                f"mode_array entries {bad} are not (l, m); {approx} takes "
                "no harmonic index n"
            )
    if "f_final" not in params:
        # setting to 0 will default to ringdown frequency
        params["f_final"] = 0.0
    hlms = {}
    for l, m in mode_array:  # noqa: E741
        params["mode_array"] = [(l, m)]
        laldict = _check_lal_pars(params)
        hlm = lalsimulation.SimIMRPhenomXHMGenerateFDOneMode(
            float(pnutils.solar_mass_to_kg(params["mass1"])),
            float(pnutils.solar_mass_to_kg(params["mass2"])),
            float(params["spin1z"]),
            float(params["spin2z"]),
            l,
            m,
            pnutils.megaparsecs_to_meters(float(params["distance"])),
            params["f_lower"],
            params["f_final"],
            params["delta_f"],
            params["coa_phase"],
            params["f_ref"],
            laldict,
        )
        hlm = FrequencySeries(hlm.data.data, delta_f=hlm.deltaF, epoch=hlm.epoch)
        # Plus, cross strains without Y_lm.
        # (-1)**(l) factor ALREADY included in FDOneMode
        hplm = 0.5 * hlm  # Plus strain
        hclm = 0.5j * hlm  # Cross strain
        if m > 0:
            hclm *= -1
        hlms[l, m] = (hplm, hclm)
    return hlms


_mode_waveform_td = {
    "EOBNRv2": get_lalsimulation_modes,
    "EOBNRv2HM": get_lalsimulation_modes,
    "IMRPhenomTPHM": get_lalsimulation_modes,
    "NRSur7dq2": get_lalsimulation_modes,
    "NRSur7dq4": get_nrsur_modes,
    "NRHybSur3dq8": get_nrhybsur_modes,
    "pSEOBNRv4HM_PA": get_lalsimulation_modes,
    "SEOBNRv4HM_PA": get_lalsimulation_modes,
    "SEOBNRv4P": get_lalsimulation_modes,
    "SEOBNRv4PHM": get_lalsimulation_modes,
    "SpinTaylorT1": get_lalsimulation_modes,
    "SpinTaylorT4": get_lalsimulation_modes,
    "SpinTaylorT5": get_lalsimulation_modes,
    "TaylorT1": get_lalsimulation_modes,
    "TaylorT2": get_lalsimulation_modes,
    "TaylorT3": get_lalsimulation_modes,
    "TaylorT4": get_lalsimulation_modes,
}
_mode_waveform_fd = {
    "IMRPhenomXHM": get_imrphenomxh_modes,
}
# 'IMRPhenomXPHM':get_imrphenomhm_modes needs to be implemented
# LAL function do not split strain mode by mode


def fd_waveform_mode_approximants():
    """Frequency domain approximants that will return separate modes."""
    return sorted(_mode_waveform_fd.keys())


def td_waveform_mode_approximants():
    """Time domain approximants that will return separate modes."""
    return sorted(_mode_waveform_td.keys())


def get_fd_waveform_modes(template=None, **kwargs):
    r"""
    Generates frequency domain waveforms, but does not sum over the modes.

    The returned values are the frequency-domain equivalents of the real and
    imaginary parts of the complex :math:`\mathfrak{{h}}_{{\ell m}}(t)` time
    series. In other words, the returned values are equivalent to the Fourier
    Transform of the two time series returned by
    :py:func:`get_td_waveform_modes`; see that function for more details.

    Parameters
    ----------
    template: object
        An object that has attached properties. This can be used to subsitute
        for keyword arguments.

    {params}

    Returns
    -------
    dict
        Dictionary of mode tuples -> ``(ulm, vlm)``, the fourier transforms of
        the real and imaginary parts of the hlm time series, as
        :py:class:`pycbc.types.FrequencySeries`.

    """
    params = props(template, **kwargs)
    required = parameters.fd_required
    check_args(params, required)
    apprx = params["approximant"]
    if apprx not in _mode_waveform_fd:
        raise ValueError(f"I don't support approximant {apprx}, sorry")
    return _mode_waveform_fd[apprx](**params)


get_fd_waveform_modes.__doc__ = _formatdocstrlist(
    get_fd_waveform_modes.__doc__,
    parameters.fd_waveform_params,
    skip_params=["inclination", "coa_phase"],
)


def get_td_waveform_modes(template=None, **kwargs):
    r"""
    Generates time domain waveforms, but does not sum over the modes.

    The returned values are the real and imaginary parts of the complex
    :math:`\mathfrak{{h}}_{{\ell m}}(t)`. These are defined such that the plus
    and cross polarizations :math:`h_{{+,\times}}` are:

    .. math::

       h_{{+,\times}}(\theta, \phi; t) = (\Re, -\Im) \sum_{{\ell m}}
        {{}}_{{-2}}Y_{{\ell m}}(\theta, \phi) \mathfrak{{h}}_{{\ell m}}(t).


    Parameters
    ----------
    template: object
        An object that has attached properties. This can be used to subsitute
        for keyword arguments.

    {params}

    Returns
    -------
    dict
        Dictionary of mode tuples -> ``(ulm, vlm)``, the real and imaginary
        parts of the hlm, as :py:class:`pycbc.types.TimeSeries`.

    """
    params = props(template, **kwargs)
    required = parameters.td_required
    check_args(params, required)
    apprx = params["approximant"]
    if apprx not in _mode_waveform_td:
        raise ValueError(f"I don't support approximant {apprx}, sorry")
    return _mode_waveform_td[apprx](**params)


get_td_waveform_modes.__doc__ = _formatdocstrlist(
    get_td_waveform_modes.__doc__,
    parameters.td_waveform_params,
    skip_params=["inclination", "coa_phase"],
)


# Sparse-frequency J-frame & smooth co-precessing mode registries #############

COPREC_MODES_XPHM = ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4))
J_MODES_ALL = tuple((el, m) for el in (2, 3, 4) for m in range(-el, el + 1))
J_MODES_L2 = tuple((2, m) for m in range(-2, 3))
ALIGNED_22_MODES = ((2, 2),)
_MSA_V = frozenset((220, 221, 222, 223, 300))
_SP_XY = ("spin1x", "spin1y", "spin2x", "spin2y")
_PV2_TH = np.array([0.35, 0.85, 1.35, 1.95, 2.55], dtype=np.float64)


@dataclass
class JModeWaveform:
    """Inertial J-frame mode waveform streams on a sparse frequency grid."""

    freqs: np.ndarray
    modes: tuple
    h_pos: np.ndarray
    h_neg_conj: np.ndarray
    theta_jn: float = 0.0
    alpha0: float = 0.0
    phi_aligned: float = 0.0
    zeta_pol: float = 0.0
    approximant: str = ""
    chip: float = 0.0
    is_aligned_single_stream: bool = False
    coprec_indices: tuple = None


@dataclass
class SmoothModeData:
    """Smooth co-precessing mode amplitudes/phases and Euler twisting angles."""

    freqs: np.ndarray
    coprec_modes: tuple
    cp_amp: np.ndarray
    cp_phase: np.ndarray
    alpha: np.ndarray = None
    beta: np.ndarray = None
    gamma: np.ndarray = None
    alpha_by_mp: np.ndarray = None
    beta_by_mp: np.ndarray = None
    gamma_by_mp: np.ndarray = None
    theta_jn: float = 0.0
    alpha0: float = 0.0
    phi_aligned: float = 0.0
    zeta_pol: float = 0.0
    modes_j: tuple = ALIGNED_22_MODES
    approximant: str = ""
    chip: float = 0.0
    alpha_offset_mode: str = "xphm_pi_minus_alpha0"
    mtotal: float = 0.0


def spin_weighted_y_m2(ell, emm, theta, phi=0.0):
    """Evaluate spin-weighted spherical harmonic _{-2}Y_{ell, emm}(theta, phi)."""
    th = np.asarray(theta, dtype=np.float64)
    if th.ndim == 0:
        g = get_glm(int(ell), int(emm), float(th))
    else:
        a = [get_glm(int(ell), int(emm), float(t)) for t in th.ravel()]
        g = np.reshape(a, th.shape)
    return g * np.exp(1j * int(emm) * np.asarray(phi, dtype=np.float64))


def reconstruct_pols(jmodes, incl=None, phi0=0.0):
    """Reconstruct (hp, hc) from JModeWaveform at given inclination and phase."""
    th = jmodes.theta_jn if incl is None else float(incl)
    al = jmodes.is_aligned_single_stream
    hpt = np.zeros(len(jmodes.freqs), dtype=np.complex128)
    hnt = np.zeros_like(hpt)
    for k, (el, m) in enumerate(jmodes.modes):
        yp = spin_weighted_y_m2(el, -m if al else m, th, 0.0 if al else phi0)
        yn = np.conj(spin_weighted_y_m2(el, m, th, 0.0) if al else yp)
        if al:
            yp, yn = yp * np.exp(1j * m * phi0), yn * np.exp(1j * m * phi0)
        hpt += yp * jmodes.h_pos[k]
        hnt += yn * jmodes.h_neg_conj[k]
    hpj, hcj = 0.5 * (hpt + hnt), 0.5j * (hpt - hnt)
    c2, s2 = math.cos(-2.0 * jmodes.zeta_pol), math.sin(-2.0 * jmodes.zeta_pol)
    return c2 * hpj - s2 * hcj, s2 * hpj + c2 * hcj


def prune_modes_by_snr(jmodes, target_snr=30.0, tol_nats=1e-4, psd_weights=None):
    """Prune modes whose conservative Cauchy-Schwarz contribution < tol_nats."""
    if len(jmodes.modes) <= 1:
        return np.ones(len(jmodes.modes), dtype=bool)
    pwr = np.abs(jmodes.h_pos) ** 2 + np.abs(jmodes.h_neg_conj) ** 2
    amps = np.sqrt(np.sum(pwr if psd_weights is None else pwr * psd_weights, axis=1))
    ma = float(np.max(amps))
    if ma <= 0.0:
        return np.ones(len(amps), dtype=bool)
    keep = (float(target_snr) ** 2 * amps / ma) >= float(tol_nats)
    keep[int(np.argmax(amps))] = keep[int(np.argmax(amps))] or not np.any(keep)
    return keep


def _fv(f):
    v = lal.CreateREAL8Vector(len(f))
    v.data = np.asarray(f, dtype=np.float64)
    return v


def _si(p):
    s1 = tuple(float(p.get(k) or 0.0) for k in ("spin1x", "spin1y", "spin1z"))
    s2 = tuple(float(p.get(k) or 0.0) for k in ("spin2x", "spin2y", "spin2z"))
    m1, m2 = float(p["mass1"]) * lal.MSUN_SI, float(p["mass2"]) * lal.MSUN_SI
    d = float(p.get("distance") or 100.0) * 1e6 * lal.PC_SI
    inc, phr = float(p.get("inclination") or 0.0), float(p.get("coa_phase") or 0.0)
    return m1, m2, d, inc, phr, float(p.get("f_ref") or 0.0) or 20.0, s1, s2


def _uap(arr, floor=1e-60):
    amp, ph = np.abs(arr), np.zeros(arr.shape, dtype=np.float64)
    for i in range(arr.shape[0]):
        nz = amp[i] > floor
        if np.any(nz):
            ph[i, nz] = np.unwrap(np.angle(arr[i, nz]))
    return amp, ph


def _senv(h):
    a = np.abs(h)
    ma = max(float(np.max(a)), 1e-60)
    ph = np.where(a > 1e-9 * ma, h / np.maximum(a, 1e-300), 1.0 + 0j)
    return np.sqrt(a * a + (1e-5 * ma) ** 2) * ph


def _xp_prep(p, sf=False):
    st = p["approximant"] == "IMRPhenomXPHM-SpinTaylor"
    pe = _wf._phenomxphm_spintaylor_args(p) if st else dict(p)
    raw = pe.get("phenomx_prec_version")
    pv = 300 if raw is None else int(raw)
    lp = lal.CreateDict() if sf else _check_lal_pars(pe)
    if sf:
        ls, fsm, v = lalsimulation, pe.get("phenomx_final_spin_mod"), pv
        # SpinTaylor (>=310) uses NNLO L->J conventions matching PrecVersion 102
        ls.SimInspiralWaveformParamsInsertPhenomXPrecVersion(lp, 102 if v >= 310 else v)
        if fsm is not None:
            ls.SimInspiralWaveformParamsInsertPhenomXPFinalSpinMod(lp, int(fsm))
    return pe, pv, lp


def _s2j_x(p, app="IMRPhenomXPHM", ex=None):
    pe, _, lp = _xp_prep({**p, "approximant": app}, ex is None)
    m1, m2, _, inc, phr, fr, s1, s2 = _si(pe)
    fn = lalsimulation.SimIMRPhenomXPCalculateModelParametersFromSourceFrame
    return tuple(float(x) for x in fn(m1, m2, fr, phr, inc, *s1, *s2, ex or lp))


def _j2s_lal(fn, arg, p, th, ph0, pj, a0r, per):
    m1, m2, _, _, _, fr, s1, s2 = _si(p)
    _, _, _, b0, a00, pal0, _ = fn(m1, m2, fr, 0.0, 0.0, *s1, *s2, arg)
    az = math.pi - ((float(a00) if a0r is None else float(a0r)) - float(ph0))
    sb, cb = math.sin(b0), math.cos(b0)
    sp, cp = math.sin(-float(pal0)), math.cos(-float(pal0))
    sth, cth, caz, saz = math.sin(th), math.cos(th), math.cos(az), math.sin(az)
    nx = sth * (caz * cb * cp - saz * sp) + cth * sb * cp
    ny = sth * (caz * cb * sp + saz * cp) + cth * sb * sp
    inc = math.acos(min(1.0, max(-1.0, -sth * caz * sb + cth * cb)))
    phr = math.atan2(nx, ny) % (2 * math.pi)
    zp = fn(m1, m2, fr, phr, inc, *s1, *s2, arg)[6]
    return inc, phr, (float(pj) + float(zp)) % per


def _j2s_x(p, th, ph0, pj, a0r, app, ex, per):
    pe, _, lp = _xp_prep({**p, "approximant": app}, ex is None)
    fn = lalsimulation.SimIMRPhenomXPCalculateModelParametersFromSourceFrame
    return _j2s_lal(fn, ex or lp, pe, th, ph0, pj, a0r, per)


def _s2j_p(p, app="IMRPhenomPv2", ex=None):
    del ex
    ls, (m1, m2, _, inc, phr, fr, s1, s2) = lalsimulation, _si(p)
    pve = ls.IMRPhenomPv2NRTidal_V if "NRTidal" in app else ls.IMRPhenomPv2_V
    fn = ls.SimIMRPhenomPCalculateModelParametersFromSourceFrame
    return tuple(float(x) for x in fn(m1, m2, fr, phr, inc, *s1, *s2, pve))


def _j2s_p(p, th, ph0, pj, a0r, app, ex, per):
    del ex
    ls = lalsimulation
    pve = ls.IMRPhenomPv2NRTidal_V if "NRTidal" in app else ls.IMRPhenomPv2_V
    fn = ls.SimIMRPhenomPCalculateModelParametersFromSourceFrame
    return _j2s_lal(fn, pve, p, th, ph0, pj, a0r, per)


_frame_converters = {}


def source_to_j_frame(params, approximant=None, extra_lal_params=None):
    """Convert source-frame parameters to J-frame tuple."""
    app = approximant or params.get("approximant", "")
    c = _frame_converters.get(app)
    if c is not None:
        return c[0](params, app, extra_lal_params)
    t = (float(params.get("spin1z") or 0.0), float(params.get("spin2z") or 0.0), 0.0)
    inc = float(params.get("inclination") or 0.0)
    return (*t, inc, 0.0, float(params.get("coa_phase") or 0.0), 0.0)


def j_to_source_frame(
    params,
    theta_jn,
    phi0_rel,
    psi_j,
    alpha0_ref=None,
    approximant=None,
    extra_lal_params=None,
    pol_period=math.pi,
):
    """Map J-frame (theta_jn, phi0_rel, psi_j) to (inclination, coa_phase, pol)."""
    app = approximant or params.get("approximant", "")
    c = _frame_converters.get(app)
    if c is not None and c[1] is not None:
        a = (params, theta_jn, phi0_rel, psi_j)
        return c[1](*a, alpha0_ref, app, extra_lal_params, pol_period)
    return float(theta_jn), float(phi0_rel) % (2 * math.pi), float(psi_j) % pol_period


def _twist_c(h_cp, al, be, ga, cp_modes, a0, om, split=False):
    from .waveform_modes_cpu import twist_coprec_c

    ang = {"xphm_pi_minus_alpha0": math.pi - a0, "xphm_minus_alpha0": -a0}.get(om, 0.0)
    el = np.array([m[0] for m in cp_modes], np.int64)
    mp = np.array([m[1] for m in cp_modes], np.int64)
    mats = [np.ascontiguousarray(a, np.float64) for a in (al, be, ga)]
    hc = np.ascontiguousarray(h_cp, np.complex128)
    hp, hn = twist_coprec_c(hc, *mats, float(ang), el, mp, int(bool(split)))
    if not split:
        return hp, hn, J_MODES_ALL, None
    ms = tuple((e, m) for e, _ in cp_modes for m in range(-e, e + 1))
    ci = tuple(k for k, (e, _) in enumerate(cp_modes) for _ in range(-e, e + 1))
    return hp, hn, ms, ci


def _xphm_extract(p, smooth=False, carriers=False):
    ls, freqs = lalsimulation, np.ascontiguousarray(p["sample_points"].data, np.float64)
    pe, pv, lp = _xp_prep(p)
    m1, m2, dist, inc, phr, fr, s1, s2 = _si(pe)
    _, _, chip, th_j, a0, pal, zp = _s2j_x(pe, pe["approximant"])
    use_msa = carriers or (
        pv in _MSA_V and not (chip <= 1e-10 and abs(th_j - inc) > 0.1)
    )
    if smooth and not use_msa:
        raise ValueError(f"Smooth MSA angles unavailable for prec_version={pv}")
    app = p["approximant"]
    meta = (th_j, a0, pal, zp, app, chip)
    pre = (pv >= 310) and (freqs[0] >= fr)
    i0, fv = int(pre), _fv(np.concatenate(([0.5 * fr], freqs)) if pre else freqs)
    if use_msa:
        h_cp = np.empty((len(COPREC_MODES_XPHM), len(freqs)), dtype=np.complex128)
        fn, lpm = ls.SimIMRPhenomXPHMFrequencySequence, _check_lal_pars(pe)
        ls.SimInspiralWaveformParamsInsertPhenomXReturnCoPrec(lpm, 1)
        ma = ls.SimInspiralCreateModeArray()
        for i, (el, mp) in enumerate(COPREC_MODES_XPHM):
            ls.SimInspiralModeArrayActivateMode(ma, el, mp)
            ls.SimInspiralWaveformParamsInsertModeArray(lpm, ma)
            hpc, hcc = fn(fv, m1, m2, *s1, *s2, dist, inc, phr, fr, lpm)
            h_cp[i] = (hpc.data.data + 1j * hcc.data.data)[i0:]
            ls.SimInspiralModeArrayDeactivateMode(ma, el, mp)
        if carriers:
            return np.array([_senv(r) for r in h_cp]), COPREC_MODES_XPHM
        nf = len(freqs)
        f4 = _fv(np.concatenate((2.0 * freqs, freqs, 2.0 / 3.0 * freqs, 0.5 * freqs)))
        a4, g4, c4 = ls.SimIMRPhenomXPMSAAngles(f4, m1, m2, *s1, *s2, 0.0, fr, 2, lp)
        al, ga = [np.unwrap(x.data.reshape(4, nf), axis=1) for x in (a4, g4)]
        be = np.arccos(np.clip(c4.data.reshape(4, nf), -1.0, 1.0))
        om = "xphm_minus_alpha0" if chip <= 1e-12 else "xphm_pi_minus_alpha0"
        if smooth:
            amp, ph = _uap(h_cp)
            mt = float(pe["mass1"]) + float(pe["mass2"])
            a = (al[1], be[1], ga[1], al, be, ga, *meta[:4], J_MODES_ALL, app, chip)
            return SmoothModeData(freqs, COPREC_MODES_XPHM, amp, ph, *a, om, mt)
        sp = bool(p.get("split_coprec"))
        hp, hn, ms, ci = _twist_c(h_cp, al, be, ga, COPREC_MODES_XPHM, a0, om, sp)
        return JModeWaveform(freqs, ms, hp, hn, *meta, False, ci)
    hp = np.empty((len(J_MODES_ALL), len(freqs)), dtype=np.complex128)
    hn = np.empty_like(hp)
    fn = ls.SimIMRPhenomXPHMFrequencySequenceOneMode
    for i, (el, em) in enumerate(J_MODES_ALL):
        p1, c1 = fn(fv, el, em, m1, m2, *s1, *s2, dist, inc, phr, fr, lp)
        hp[i], hn[i] = p1.data.data[i0:], np.conj(c1.data.data[i0:])
    return JModeWaveform(freqs, J_MODES_ALL, hp, hn, *meta)


def _al_sm(freqs, modes, h_pos, p, inc, phr):
    amp, ph = _uap(h_pos, floor=0.0)
    mt = float(p["mass1"]) + float(p["mass2"])
    a = (None, None, None, None, None, None, inc, 0.0, phr, 0.0, modes)
    return SmoothModeData(freqs, modes, amp, ph, *a, p["approximant"], 0.0, "none", mt)


def _xhm_extract(p, smooth=False):
    freqs = np.ascontiguousarray(p["sample_points"].data, dtype=np.float64)
    fv, lp = _fv(freqs), _check_lal_pars(p)
    (m1, m2, dist, inc, phr, fr, s1, s2), ms = _si(p), COPREC_MODES_XPHM
    hp = np.empty((len(ms), len(freqs)), dtype=np.complex128)
    fn = lalsimulation.SimIMRPhenomXHMFrequencySequenceOneMode
    for i, (el, mp) in enumerate(ms):
        v = fn(fv, m1, m2, s1[2], s2[2], el, -mp, dist, 0.0, fr, lp).data.data
        hp[i] = ((-1j) ** mp) * v
    if smooth:
        return _al_sm(freqs, ms, hp, p, inc, phr)
    hn = np.array([((-1) ** el) * hp[i] for i, (el, _) in enumerate(ms)])
    a = (inc, 0.0, phr, 0.0, p["approximant"], 0.0, True)
    return JModeWaveform(freqs, ms, hp, hn, *a)


_PV2_INV = None


def _pv2_fd_mode_sequence(**p):
    global _PV2_INV
    if _PV2_INV is None:
        m = [[spin_weighted_y_m2(2, k, t) for k in range(-2, 3)] for t in _PV2_TH]
        _PV2_INV = np.linalg.inv(np.array(m, dtype=np.complex128))
    ls, freqs = lalsimulation, np.ascontiguousarray(p["sample_points"].data, np.float64)
    m1, m2, dist, inc, phr, fr, s1, s2 = _si(p)
    app = p["approximant"]
    pve = ls.IMRPhenomPv2NRTidal_V if "NRTidal" in app else ls.IMRPhenomPv2_V
    nrt = ls.NRTidalv2_V if "v2" in app else ls.NRTidal_V
    nrt = nrt if "NRTidal" in app else ls.NoNRT_V
    sf = ls.SimIMRPhenomPCalculateModelParametersFromSourceFrame
    c1, c2, chp, thj, a0, phc, zp = sf(m1, m2, fr, phr, inc, *s1, *s2, pve)
    fv = _fv(freqs)
    l1, l2 = float(p.get("lambda1") or 0.0), float(p.get("lambda2") or 0.0)
    hps = np.empty((5, len(freqs)), dtype=np.complex128)
    hns = np.empty_like(hps)
    seq, tail = ls.SimIMRPhenomPFrequencySequence, (m1, m2, dist, a0, phc, fr, pve, nrt)
    for r, th in enumerate(_PV2_TH):
        ex = lal.CreateDict()
        if "NRTidal" in app:
            ls.SimInspiralWaveformParamsInsertTidalLambda1(ex, l1)
            ls.SimInspiralWaveformParamsInsertTidalLambda2(ex, l2)
        pr, cr = seq(fv, c1, c2, chp, float(th), *tail, ex)
        pd, cd = pr.data.data, cr.data.data
        hps[r], hns[r] = pd - 1j * cd, pd + 1j * cd
    meta = (float(thj), float(a0), float(phc), float(zp), app, float(chp))
    return JModeWaveform(freqs, J_MODES_L2, _PV2_INV @ hps, _PV2_INV @ hns, *meta)


_mode_waveform_fd_sequence, _smooth_mode_waveform_fd, _carrier_mode_fd = {}, {}, {}
if lalsimulation is not None:
    for _a in ("IMRPhenomXPHM", "IMRPhenomXPHM-SpinTaylor"):
        _frame_converters[_a] = (_s2j_x, _j2s_x)
        _mode_waveform_fd_sequence[_a] = lambda **p: _xphm_extract(p, False)
        _smooth_mode_waveform_fd[_a] = lambda **p: _xphm_extract(p, True)
        _carrier_mode_fd[_a] = lambda **p: _xphm_extract(p, False, True)
    _mode_waveform_fd_sequence["IMRPhenomXHM"] = lambda **p: _xhm_extract(p, False)
    _smooth_mode_waveform_fd["IMRPhenomXHM"] = lambda **p: _xhm_extract(p, True)
    for _a in ("IMRPhenomPv2", "IMRPhenomPv2_NRTidal", "IMRPhenomPv2_NRTidalv2"):
        _frame_converters[_a] = (_s2j_p, _j2s_p)
        _mode_waveform_fd_sequence[_a] = _pv2_fd_mode_sequence


def fd_waveform_mode_sequence_approximants():
    """Return approximants registered in the sparse-frequency mode sequence registry."""
    return sorted(_mode_waveform_fd_sequence)


def smooth_fd_mode_sequence_approximants():
    """Return approximants registered in the smooth FD mode sequence registry."""
    return sorted(_smooth_mode_waveform_fd)


def _iap(freqs_out, fg, z_grid):
    from scipy.interpolate import CubicSpline as Cs

    amp = np.abs(z_grid)
    nz = amp > 1e-12 * max(float(np.max(amp)), 1e-60)
    if np.count_nonzero(nz) < 4:
        return np.zeros_like(freqs_out, dtype=np.complex128)
    fnz = fg[nz]
    ai = np.nan_to_num(Cs(fnz, amp[nz], extrapolate=False)(freqs_out), nan=0.0)
    pi = Cs(fnz, np.unwrap(np.angle(z_grid[nz])), extrapolate=True)(freqs_out)
    return ai * np.exp(1j * pi)


def _al22_fb(freqs, p, smooth=False):
    kw = {k: v for k, v in p.items() if k != "sample_points"}
    kw.update(inclination=0.0, coa_phase=0.0)
    hp0, _ = _wf.get_fd_waveform_sequence(sample_points=freqs, **kw)
    h0 = (2.0 / math.sqrt(5.0 / (4.0 * math.pi))) * np.asarray(hp0.data, np.complex128)
    inc, phr = float(p.get("inclination") or 0.0), float(p.get("coa_phase") or 0.0)
    if smooth:
        return _al_sm(freqs, ALIGNED_22_MODES, h0[None, :], p, inc, phr)
    a = (inc, 0.0, phr, 0.0, p["approximant"], 0.0, True)
    return JModeWaveform(freqs, ALIGNED_22_MODES, h0[None, :], h0[None, :].copy(), *a)


def _generic_fb(freqs, p):
    app = p["approximant"]
    inc, phr = float(p.get("inclination") or 0.0), float(p.get("coa_phase") or 0.0)
    flo = float(p.get("f_lower") or 0.0) or max(5.0, min(20.0, 0.5 * float(freqs[0])))
    n2 = max(4096.0, 2 ** math.ceil(math.log2(max(4.0 * freqs[-1], 2048.0))))
    dt = float(p.get("delta_t") or 0.0) or 1.0 / n2
    df, ff = (
        float(p.get("delta_f") or 0.25),
        float(p.get("f_final") or freqs[-1] * 1.05),
    )
    t2f = _wf.td_waveform_to_fd_waveform
    if app in _mode_waveform_fd or app in _mode_waveform_td:
        fd = app in _mode_waveform_fd
        k_fd = {**p, "f_final": ff, "delta_f": df}
        k_td = {**p, "f_lower": flo, "delta_t": dt}
        hlms = get_fd_waveform_modes(**k_fd) if fd else get_td_waveform_modes(**k_td)
        nmx = 0 if fd else max(len(u) for u, _ in hlms.values())
        fl = 0 if fd else pnutils.nearest_larger_binary_number(nmx + 1024) // 2 + 1
        ms = tuple(sorted(hlms))
        hp = np.empty((len(ms), len(freqs)), dtype=np.complex128)
        hn = np.empty_like(hp)
        for k, lm in enumerate(ms):
            u, v = hlms[lm] if fd else [t2f(s.copy(), length=fl) for s in hlms[lm]]
            pm, fg = np.exp(1j * lm[1] * phr), u.sample_frequencies.data
            hp[k] = _iap(freqs, fg, (u.data + 1j * v.data) * pm)
            hn[k] = _iap(freqs, fg, (u.data - 1j * v.data) * np.conj(pm))
        return JModeWaveform(freqs, ms, hp, hn, inc, approximant=app)
    if app in _wf.fd_sequence:
        kw = {k: v for k, v in p.items() if k != "sample_points"}
        hps, hcs = _wf.get_fd_waveform_sequence(sample_points=freqs, **kw)
        hpf = np.asarray(hps.data, dtype=np.complex128)
        hcf = np.asarray(hcs.data, dtype=np.complex128)
    elif app in _wf.cpu_fd or app in _wf.cpu_td:
        if app in _wf.cpu_fd:
            kw = {**p, "f_lower": flo, "delta_f": df, "f_final": ff}
            hs, cs = _wf.get_fd_waveform(**kw)
        else:
            ht, ct = _wf.get_td_waveform(**{**p, "f_lower": flo, "delta_t": dt})
            fl = pnutils.nearest_larger_binary_number(len(ht) + 1024) // 2 + 1
            hs, cs = t2f(ht, length=fl), t2f(ct, length=fl)
        fg = hs.sample_frequencies.data
        hpf, hcf = _iap(freqs, fg, hs.data), _iap(freqs, fg, cs.data)
    else:
        raise ValueError(f"Unsupported approximant for mode sequence: {app}")
    n22 = math.sqrt(5.0 / (4.0 * math.pi))
    hpa, hna = ((hpf - 1j * hcf) / n22)[None, :], ((hpf + 1j * hcf) / n22)[None, :]
    return JModeWaveform(freqs, ALIGNED_22_MODES, hpa, hna, approximant=app)


def get_fd_waveform_mode_sequence(template=None, smooth=False, **kwargs):
    """Return ``JModeWaveform`` or ``SmoothModeData`` on ``sample_points``."""
    p = props(template, **kwargs)
    if p.get("sample_points") is None:
        raise ValueError("Must provide sample_points for get_fd_waveform_mode_sequence")
    sp = p["sample_points"]
    freqs = np.ascontiguousarray(sp.data if isinstance(sp, Array) else sp, np.float64)
    p["sample_points"], app = Array(freqs), p["approximant"]
    reg = _smooth_mode_waveform_fd if smooth else _mode_waveform_fd_sequence
    if app in reg:
        return reg[app](**p)
    if app in _wf.fd_sequence and all(float(p.get(k) or 0.0) == 0.0 for k in _SP_XY):
        return _al22_fb(freqs, p, smooth=smooth)
    if smooth:
        raise ValueError(f"Smooth mode decomposition unavailable for approximant {app}")
    return _generic_fb(freqs, p)


def twist_smooth_modes_to_j(smooth_data):
    """Twist ``SmoothModeData`` co-precessing modes into ``JModeWaveform``."""
    s = smooth_data
    h_cp = s.cp_amp * np.exp(1j * s.cp_phase)
    m = (s.theta_jn, s.alpha0, s.phi_aligned, s.zeta_pol, s.approximant, s.chip)
    if s.alpha_by_mp is None:
        c = [((-1) ** e) * h_cp[k] for k, (e, _) in enumerate(s.coprec_modes)]
        return JModeWaveform(s.freqs, s.modes_j, h_cp, np.array(c), *m, True)
    ang = (s.alpha_by_mp, s.beta_by_mp, s.gamma_by_mp)
    hp, hn, _, _ = _twist_c(h_cp, *ang, s.coprec_modes, s.alpha0, s.alpha_offset_mode)
    return JModeWaveform(s.freqs, s.modes_j, hp, hn, *m)


def rescale_smooth_modes_to_mass(smooth_data, target_mtotal, freqs_out):
    """Exact GR M-scaling of ``SmoothModeData`` to ``target_mtotal``."""
    from scipy.interpolate import CubicSpline as Cs

    s = smooth_data
    if float(s.mtotal) <= 0.0:
        raise ValueError("SmoothModeData.mtotal must be > 0 for GR mass rescaling")
    fo = np.ascontiguousarray(freqs_out, dtype=np.float64)
    sc = float(target_mtotal) / float(s.mtotal)
    lr, ls_ = np.log(s.freqs), np.log(fo * sc)
    ao = np.nan_to_num(Cs(lr, s.cp_amp, axis=1, extrapolate=False)(ls_), nan=0.0)
    po = Cs(lr, s.cp_phase, axis=1, extrapolate=True)(ls_)
    kw = {"freqs": fo, "cp_amp": ao * sc * sc, "cp_phase": po}
    kw["mtotal"] = float(target_mtotal)
    if s.alpha_by_mp is not None:
        ang = (s.alpha_by_mp, s.beta_by_mp, s.gamma_by_mp)
        a0, b0, g0 = [Cs(lr, a, axis=1, extrapolate=True)(ls_) for a in ang]
        kw.update(alpha=a0[1], beta=b0[1], gamma=g0[1])
        kw.update(alpha_by_mp=a0, beta_by_mp=b0, gamma_by_mp=g0)
    return replace(s, **kw)


def get_smooth_mode_carriers(freqs, params):
    """Build smooth, non-beating carrier arrays ``(N_c, N_f)`` and carrier modes."""
    fa = np.ascontiguousarray(freqs, dtype=np.float64)
    p = props(None, **{**params, "sample_points": Array(fa)})
    app = p["approximant"]
    is_al = all(float(p.get(k) or 0.0) == 0.0 for k in _SP_XY)
    if app in _smooth_mode_waveform_fd or (app in _wf.fd_sequence and is_al):
        try:
            sm = get_fd_waveform_mode_sequence(**{**p, "smooth": True})
            h = sm.cp_amp * np.exp(1j * sm.cp_phase)
            return np.array([_senv(r) for r in h]), sm.coprec_modes
        except ValueError:
            pass
    if app in _carrier_mode_fd:
        return _carrier_mode_fd[app](**p)
    if app in _wf.fd_sequence:
        f_amp = np.geomspace(fa[0], fa[-1], min(512, len(fa)))
        jm_g = get_fd_waveform_mode_sequence(**{**p, "sample_points": Array(f_amp)})
        pr2 = np.sum(np.abs(jm_g.h_pos) ** 2 + np.abs(jm_g.h_neg_conj) ** 2, axis=0)
        flr = (1e-5 * max(float(np.sqrt(np.max(pr2))), 1e-60)) ** 2
        amp = np.interp(fa, f_amp, np.sqrt(pr2 + flr))
        zk = frozenset((*_SP_XY, "inclination", "coa_phase"))
        pal = {k: (0.0 if k in zk else v) for k, v in p.items() if k != "sample_points"}
        hr = np.asarray(
            _wf.get_fd_waveform_sequence(sample_points=fa, **pal)[0].data, np.complex128
        )
    else:
        jmf = get_fd_waveform_mode_sequence(**p)
        pr2 = np.sum(np.abs(jmf.h_pos) ** 2 + np.abs(jmf.h_neg_conj) ** 2, axis=0)
        amp = np.sqrt(pr2 + (1e-5 * max(float(np.sqrt(np.max(pr2))), 1e-60)) ** 2)
        hr = jmf.h_pos[int(np.argmax(np.sum(np.abs(jmf.h_pos) ** 2, axis=1)))]
    ar = np.abs(hr)
    m0 = 1e-9 * max(float(np.max(ar)), 1e-60)
    ph = np.where(ar > m0, hr / np.maximum(ar, 1e-300), 1.0 + 0j)
    return (amp * ph)[None, :], ALIGNED_22_MODES
