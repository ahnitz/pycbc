# Copyright (C) 2017  Christopher M. Biwer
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
"""
This modules provides classes and functions for transforming parameters.
"""

import configparser
import logging
import os

import numpy
from scipy.special import ndtr, ndtri

from pycbc import VARARGS_DELIM, conversions, coordinates, cosmology
from pycbc.boundaries import Bounds
from pycbc.io import record
from pycbc.pnutils import jframe_to_l0frame
from pycbc.waveform import parameters

logger = logging.getLogger(__name__)


class BaseTransform:
    """A base class for transforming between two sets of parameters."""

    name = None
    inverse = None
    _inputs = []
    _outputs = []

    def __init__(self):
        self.inputs = set(self._inputs)
        self.outputs = set(self._outputs)

    def __call__(self, maps):
        return self.transform(maps)

    def transform(self, maps):
        """This function transforms from inputs to outputs."""
        raise NotImplementedError("Not added.")

    def inverse_transform(self, maps):
        """
        The inverse conversions of transform. This function transforms from
        outputs to inputs.
        """
        raise NotImplementedError("Not added.")

    def jacobian(self, maps):
        """The Jacobian for the inputs to outputs transformation."""
        raise NotImplementedError("Jacobian transform not implemented.")

    def inverse_jacobian(self, maps):
        """The Jacobian for the outputs to inputs transformation."""
        raise NotImplementedError("Jacobian transform not implemented.")

    @staticmethod
    def format_output(old_maps, new_maps):
        """
        This function takes the returned dict from `transform` and converts
        it to the same datatype as the input.

        Parameters
        ----------
        old_maps : {FieldArray, dict}
            The mapping object to add new maps to.
        new_maps : dict
            A dict with key as parameter name and value is numpy.array.

        Returns
        -------
        {FieldArray, dict}
            The old_maps object with new keys from new_maps.

        """
        # if input is FieldArray then return FieldArray
        if isinstance(old_maps, record.FieldArray):
            keys = new_maps.keys()
            values = [new_maps[key] for key in keys]
            for key, vals in zip(keys, values, strict=True):
                try:
                    old_maps = old_maps.add_fields([vals], [key])
                except ValueError:
                    old_maps[key] = vals
            return old_maps

        # if input is dict then return dict
        if isinstance(old_maps, dict):
            out = old_maps.copy()
            out.update(new_maps)
            return out

        # else error
        raise TypeError("Input type must be FieldArray or dict.")

    @classmethod
    def from_config(cls, cp, section, outputs, skip_opts=None, additional_opts=None):
        """
        Initializes a transform from the given section.

        Parameters
        ----------
        cp : pycbc.workflow.WorkflowConfigParser
            A parsed configuration file that contains the transform options.
        section : str
            Name of the section in the configuration file.
        outputs : str
            The names of the parameters that are output by this transformation,
            separated by `VARARGS_DELIM`. These must appear in the "tag" part
            of the section header.
        skip_opts : list, optional
            Do not read options in the given list.
        additional_opts : dict, optional
            Any additional arguments to pass to the class. If an option is
            provided that also exists in the config file, the value provided
            will be used instead of being read from the file.

        Returns
        -------
        cls
            An instance of the class.

        """
        tag = outputs
        if skip_opts is None:
            skip_opts = []
        additional_opts = {} if additional_opts is None else additional_opts.copy()
        outputs = set(outputs.split(VARARGS_DELIM))
        special_args = ["name", *skip_opts, *list(additional_opts.keys())]
        # get any extra arguments to pass to init
        extra_args = {}
        for opt in cp.options(f"{section}-{tag}"):
            if opt in special_args:
                continue
            # check if option can be cast as a float
            val = cp.get_opt_tag(section, opt, tag)
            try:
                val = float(val)
            except ValueError:
                pass
            # add option
            extra_args.update({opt: val})
        extra_args.update(additional_opts)
        out = cls(**extra_args)
        # check that the outputs matches
        if outputs - out.outputs != set() or out.outputs - outputs != set():
            raise ValueError(
                "outputs of class do not match outputs specified in section"
            )
        return out


class CustomTransform(BaseTransform):
    """
    Allows for any transform to be defined.

    Parameters
    ----------
    input_args : (list of) str
        The names of the input parameters.
    output_args : (list of) str
        The names of the output parameters.
    transform_functions : dict
        Dictionary mapping input args to a string giving a function call;
        e.g., ``{'q': 'q_from_mass1_mass2(mass1, mass2)'}``.
    jacobian : str, optional
        String giving a jacobian function. The function must be in terms of
        the input arguments.

    Examples
    --------
    Create a custom transform that converts mass1, mass2 to mtotal, q:

    >>> t = transforms.CustomTransform(
    ...     ['mass1', 'mass2'],
    ...     ['mtotal', 'q'],
    ...     {'mtotal': 'mass1+mass2', 'q': 'mass1/mass2'},
    ...     '(mass1 + mass2) / mass2**2',
    ... )

    Evaluate a pair of masses:

    >>> t.transform({'mass1': 10., 'mass2': 5.})
    {'mass1': 10.0, 'mass2': 5.0, 'mtotal': 15.0, 'q': 2.0}

    The Jacobian for the same pair of masses:

    >>> t.jacobian({'mass1': 10., 'mass2': 5.})
    0.59999999999999998

    """

    name = "custom"

    def __init__(self, input_args, output_args, transform_functions, jacobian=None):
        if isinstance(input_args, str):
            input_args = [input_args]
        if isinstance(output_args, str):
            output_args = [output_args]
        self.inputs = set(input_args)
        self.outputs = set(output_args)
        self.transform_functions = transform_functions
        self._jacobian = jacobian
        # we'll create a scratch FieldArray space to do transforms on
        # we'll default to length 1; this will be changed if a map is passed
        # with more than one value in it
        self._createscratch()

    def _createscratch(self, shape=1):
        """Creates a scratch FieldArray to use for transforms."""
        self._scratch = record.FieldArray(
            shape, dtype=[(p, float) for p in self.inputs]
        )

    def _copytoscratch(self, maps):
        """
        Copies the data in maps to the scratch space.

        If the maps contain arrays that are not the same shape as the scratch
        space, a new scratch space will be created.
        """
        try:
            for p in self.inputs:
                self._scratch[p][:] = maps[p]
        except ValueError:
            # we'll get a ValueError if the scratch space isn't the same size
            # as the maps; in that case, re-create the scratch space with the
            # appropriate size and try again
            invals = maps[next(iter(self.inputs))]
            shape = invals.shape if isinstance(invals, numpy.ndarray) else len(invals)
            self._createscratch(shape)
            for p in self.inputs:
                self._scratch[p][:] = maps[p]

    def _getslice(self, maps):
        """Determines how to slice the scratch for returning values."""
        invals = maps[next(iter(self.inputs))]
        if not isinstance(invals, (numpy.ndarray, list)):
            getslice = 0
        else:
            getslice = slice(None, None)
        return getslice

    def transform(self, maps):
        """
        Applies the transform functions to the given maps object.

        Parameters
        ----------
        maps : dict, or FieldArray

        Returns
        -------
        dict or FieldArray
            A map object containing the transformed variables, along with the
            original variables. The type of the output will be the same as the
            input.

        """
        if self.transform_functions is None:
            raise NotImplementedError("no transform function(s) provided")
        # copy values to scratch
        self._copytoscratch(maps)
        # ensure that we return the same data type in each dict
        getslice = self._getslice(maps)
        # evaluate the functions
        out = {
            p: self._scratch[func][getslice]
            for p, func in self.transform_functions.items()
        }
        return self.format_output(maps, out)

    def jacobian(self, maps):
        if self._jacobian is None:
            raise NotImplementedError("no jacobian provided")
        # copy values to scratch
        self._copytoscratch(maps)
        out = self._scratch[self._jacobian]
        if isinstance(out, numpy.ndarray):
            out = out[self._getslice(maps)]
        return out

    @classmethod
    def from_config(cls, cp, section, outputs):
        """
        Loads a CustomTransform from the given config file.

        Example section:

        .. code-block:: ini

            [{section}-outvar1+outvar2]
            name = custom
            inputs = inputvar1, inputvar2
            outvar1 = func1(inputs)
            outvar2 = func2(inputs)
            jacobian = func(inputs)
        """
        tag = outputs
        outputs = set(outputs.split(VARARGS_DELIM))
        inputs = map(str.strip, cp.get_opt_tag(section, "inputs", tag).split(","))
        # get the functions for each output
        transform_functions = {}
        for var in outputs:
            # check if option can be cast as a float
            func = cp.get_opt_tag(section, var, tag)
            transform_functions[var] = func
        s = f"{section}-{tag}"
        if cp.has_option(s, "jacobian"):
            jacobian = cp.get_opt_tag(section, "jacobian", tag)
        else:
            jacobian = None
        return cls(inputs, outputs, transform_functions, jacobian=jacobian)


class CustomTransformMultiOutputs(CustomTransform):
    """
    Allows for any transform to be defined. Based on CustomTransform,
    but also supports multi-returning value functions.

    Parameters
    ----------
    input_args : (list of) str
        The names of the input parameters.
    output_args : (list of) str
        The names of the output parameters.
    transform_functions : dict
        Dictionary mapping input args to a string giving a function call;
        e.g., ``{'q': 'q_from_mass1_mass2(mass1, mass2)'}``.
    jacobian : str, optional
        String giving a jacobian function. The function must be in terms of
        the input arguments.

    """

    name = "custom_multi"

    def __init__(self, input_args, output_args, transform_functions, jacobian=None):
        super().__init__(input_args, output_args, transform_functions, jacobian)

    def transform(self, maps):
        """
        Applies the transform functions to the given maps object.

        Parameters
        ----------
        maps : dict, or FieldArray

        Returns
        -------
        dict or FieldArray
            A map object containing the transformed variables, along with the
            original variables. The type of the output will be the same as the
            input.

        """
        if self.transform_functions is None:
            raise NotImplementedError("no transform function(s) provided")
        # copy values to scratch
        self._copytoscratch(maps)
        # ensure that we return the same data type in each dict
        getslice = self._getslice(maps)
        # evaluate the functions
        # func[0] is the function itself, func[1] is the index,
        # this supports multiple returning values function
        out = {
            p: self._scratch[func[0]][func[1]][getslice]
            if len(self._scratch[func[0]]) > 1
            else self._scratch[func[0]][getslice]
            for p, func in self.transform_functions.items()
        }
        return self.format_output(maps, out)

    @classmethod
    def from_config(cls, cp, section, outputs):
        """
        Loads a CustomTransformMultiOutputs from the given config file.

        Example section:

        .. code-block:: ini

            [{section}-outvar1+outvar2]
            name = custom_multi
            inputs = inputvar1, inputvar2
            outvar1, outvar2 = func1(inputs)
            jacobian = func2(inputs)
        """
        tag = outputs
        outputs = list(outputs.split(VARARGS_DELIM))
        all_vars = ", ".join(outputs)
        inputs = map(str.strip, cp.get_opt_tag(section, "inputs", tag).split(","))
        # get the functions for each output
        transform_functions = {}
        output_index = slice(None, None, None)
        for var in outputs:
            # check if option can be cast as a float
            try:
                func = cp.get_opt_tag(section, var, tag)
            except configparser.Error:
                func = cp.get_opt_tag(section, all_vars, tag)
                output_index = slice(outputs.index(var), outputs.index(var) + 1)
            transform_functions[var] = [func, output_index]
        s = f"{section}-{tag}"
        if cp.has_option(s, "jacobian"):
            jacobian = cp.get_opt_tag(section, "jacobian", tag)
        else:
            jacobian = None
        return cls(inputs, outputs, transform_functions, jacobian=jacobian)


#
# =============================================================================
#
#                             Forward Transforms
#
# =============================================================================
#


class MchirpQToMass1Mass2(BaseTransform):
    """Converts chirp mass and mass ratio to component masses."""

    name = "mchirp_q_to_mass1_mass2"

    def __init__(
        self, mass1_param=None, mass2_param=None, mchirp_param=None, q_param=None
    ):
        if mass1_param is None:
            mass1_param = parameters.mass1
        if mass2_param is None:
            mass2_param = parameters.mass2
        if mchirp_param is None:
            mchirp_param = parameters.mchirp
        if q_param is None:
            q_param = parameters.q
        self.mass1_param = mass1_param
        self.mass2_param = mass2_param
        self.mchirp_param = mchirp_param
        self.q_param = q_param
        self._inputs = [self.mchirp_param, self.q_param]
        self._outputs = [self.mass1_param, self.mass2_param]
        super().__init__()

    def transform(self, maps):
        """
        This function transforms from chirp mass and mass ratio to component
        masses.

        Parameters
        ----------
        maps : a mapping object

        Examples
        --------
        Convert a dict of numpy.array:

        >>> import numpy
        >>> from pycbc import transforms
        >>> t = transforms.MchirpQToMass1Mass2()
        >>> t.transform({'mchirp': numpy.array([10.]), 'q': numpy.array([2.])})
        {'mass1': array([ 16.4375183]), 'mass2': array([ 8.21875915]),
         'mchirp': array([ 10.]), 'q': array([ 2.])}

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        out[self.mass1_param] = conversions.mass1_from_mchirp_q(
            maps[self.mchirp_param], maps[self.q_param]
        )
        out[self.mass2_param] = conversions.mass2_from_mchirp_q(
            maps[self.mchirp_param], maps[self.q_param]
        )
        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        """
        This function transforms from component masses to chirp mass and
        mass ratio.

        Parameters
        ----------
        maps : a mapping object

        Examples
        --------
        Convert a dict of numpy.array:

        >>> import numpy
        >>> from pycbc import transforms
        >>> t = transforms.MchirpQToMass1Mass2()
        >>> t.inverse_transform(
        ...     {'mass1': numpy.array([16.4]), 'mass2': numpy.array([8.2])}
        ... )
            {'mass1': array([ 16.4]), 'mass2': array([ 8.2]),
             'mchirp': array([ 9.97717521]), 'q': 2.0}

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        m1 = maps[self.mass1_param]
        m2 = maps[self.mass2_param]
        out[self.mchirp_param] = conversions.mchirp_from_mass1_mass2(m1, m2)
        out[self.q_param] = m1 / m2
        return self.format_output(maps, out)

    def jacobian(self, maps):
        """
        Returns the Jacobian for transforming mchirp and q to mass1 and
        mass2.
        """
        mchirp = maps[self.mchirp_param]
        q = maps[self.q_param]
        return mchirp * ((1.0 + q) / q**3.0) ** (2.0 / 5)

    def inverse_jacobian(self, maps):
        """
        Returns the Jacobian for transforming mass1 and mass2 to
        mchirp and q.
        """
        m1 = maps[self.mass1_param]
        m2 = maps[self.mass2_param]
        return conversions.mchirp_from_mass1_mass2(m1, m2) / m2**2.0


class MchirpEtaToMass1Mass2(BaseTransform):
    """Converts chirp mass and symmetric mass ratio to component masses."""

    name = "mchirp_eta_to_mass1_mass2"
    _inputs = [parameters.mchirp, parameters.eta]
    _outputs = [parameters.mass1, parameters.mass2]

    def transform(self, maps):
        """
        This function transforms from chirp mass and symmetric mass ratio to
        component masses.

        Parameters
        ----------
        maps : a mapping object

        Examples
        --------
        Convert a dict of numpy.array:

        >>> import numpy
        >>> from pycbc import transforms
        >>> t = transforms.MchirpEtaToMass1Mass2()
        >>> t.transform({'mchirp': numpy.array([10.]), 'eta': numpy.array([0.25])})
        {'mass1': array([ 16.4375183]), 'mass2': array([ 8.21875915]),
         'mchirp': array([ 10.]), 'eta': array([ 0.25])}

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        out[parameters.mass1] = conversions.mass1_from_mchirp_eta(
            maps[parameters.mchirp], maps[parameters.eta]
        )
        out[parameters.mass2] = conversions.mass2_from_mchirp_eta(
            maps[parameters.mchirp], maps[parameters.eta]
        )
        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        """
        This function transforms from component masses to chirp mass and
        symmetric mass ratio.

        Parameters
        ----------
        maps : a mapping object

        Examples
        --------
        Convert a dict of numpy.array:

        >>> import numpy
        >>> from pycbc import transforms
        >>> t = transforms.MchirpQToMass1Mass2()
        >>> t.inverse_transform(
        ...     {'mass1': numpy.array([8.2]), 'mass2': numpy.array([8.2])}
        ... )
            {'mass1': array([ 8.2]), 'mass2': array([ 8.2]),
             'mchirp': array([ 9.97717521]), 'eta': 0.25}

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        m1 = maps[parameters.mass1]
        m2 = maps[parameters.mass2]
        out[parameters.mchirp] = conversions.mchirp_from_mass1_mass2(m1, m2)
        out[parameters.eta] = conversions.eta_from_mass1_mass2(m1, m2)
        return self.format_output(maps, out)

    def jacobian(self, maps):
        """
        Returns the Jacobian for transforming mchirp and eta to mass1 and
        mass2.
        """
        mchirp = maps[parameters.mchirp]
        eta = maps[parameters.eta]
        m1 = conversions.mass1_from_mchirp_eta(mchirp, eta)
        m2 = conversions.mass2_from_mchirp_eta(mchirp, eta)
        return mchirp * (m1 - m2) / (m1 + m2) ** 3

    def inverse_jacobian(self, maps):
        """
        Returns the Jacobian for transforming mass1 and mass2 to
        mchirp and eta.
        """
        m1 = maps[parameters.mass1]
        m2 = maps[parameters.mass2]
        mchirp = conversions.mchirp_from_mass1_mass2(m1, m2)
        eta = conversions.eta_from_mass1_mass2(m1, m2)
        return -1.0 * mchirp / eta ** (6.0 / 5)


class ChirpDistanceToDistance(BaseTransform):
    """Converts chirp distance to luminosity distance, given the chirp mass."""

    name = "chirp_distance_to_distance"
    _inputs = [parameters.chirp_distance, parameters.mchirp]
    _outputs = [parameters.distance]

    def __init__(self, ref_mass=1.4):
        self.inputs = set(self._inputs)
        self.outputs = set(self._outputs)
        self.ref_mass = ref_mass

    def transform(self, maps):
        """
        This function transforms from chirp distance to luminosity distance,
        given the chirp mass.

        Parameters
        ----------
        maps : a mapping object

        Examples
        --------
        Convert a dict of numpy.array:

        >>> import numpy as np
        >>> from pycbc import transforms
        >>> t = transforms.ChirpDistanceToDistance()
        >>> t.transform({'chirp_distance': np.array([40.]), 'mchirp': np.array([1.2])})
        {'mchirp': array([ 1.2]), 'chirp_distance': array([ 40.]),
         'distance': array([ 39.48595679])}

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        out[parameters.distance] = conversions.distance_from_chirp_distance_mchirp(
            maps[parameters.chirp_distance],
            maps[parameters.mchirp],
            ref_mass=self.ref_mass,
        )
        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        """
        This function transforms from luminosity distance to chirp distance,
        given the chirp mass.

        Parameters
        ----------
        maps : a mapping object

        Examples
        --------
        Convert a dict of numpy.array:

        >>> import numpy as np
        >>> from pycbc import transforms
        >>> t = transforms.ChirpDistanceToDistance()
        >>> t.inverse_transform(
        ...     {'distance': np.array([40.]), 'mchirp': np.array([1.2])}
        ... )
        {'distance': array([ 40.]), 'chirp_distance': array([ 40.52073522]),
         'mchirp': array([ 1.2])}

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        out[parameters.chirp_distance] = conversions.chirp_distance(
            maps[parameters.distance], maps[parameters.mchirp], ref_mass=self.ref_mass
        )
        return self.format_output(maps, out)

    def jacobian(self, maps):
        """
        Returns the Jacobian for transforming chirp distance to
        luminosity distance, given the chirp mass.
        """
        mchirp = maps["mchirp"]
        return (2.0 ** (-1.0 / 5) * self.ref_mass / mchirp) ** (-5.0 / 6)

    def inverse_jacobian(self, maps):
        """
        Returns the Jacobian for transforming luminosity distance to
        chirp distance, given the chirp mass.
        """
        mchirp = maps["mchirp"]
        return (2.0 ** (-1.0 / 5) * self.ref_mass / mchirp) ** (5.0 / 6)


class AlignTotalSpin(BaseTransform):
    """
    Converts angles from total angular momentum J frame to orbital angular
    momentum L (waveform) frame
    """

    name = "align_total_spin"
    _inputs = [
        parameters.thetajn,
        parameters.spin1x,
        parameters.spin1y,
        parameters.spin1z,
        parameters.spin2x,
        parameters.spin2y,
        parameters.spin2z,
        parameters.mass1,
        parameters.mass2,
        parameters.f_ref,
        "phi_ref",
    ]
    _outputs = [
        parameters.inclination,
        parameters.spin1x,
        parameters.spin1y,
        parameters.spin1z,
        parameters.spin2x,
        parameters.spin2y,
        parameters.spin2z,
    ]

    def __init__(self):
        self.inputs = set(self._inputs)
        self.outputs = set(self._outputs)
        super().__init__()

    def transform(self, maps):
        """
        Rigidly rotate binary so that the total angular momentum has the given
        inclination (iota) instead of the orbital angular momentum. Return
        the new inclination, s1, and s2. s1 and s2 are dimensionless spin.
        Note: the spins are assumed to be given in the frame defined by the
        orbital angular momentum.
        """
        if isinstance(maps, dict):
            maps = record.FieldArray.from_kwargs(**maps)
        newfields = [n for n in self._outputs if n not in maps.fieldnames]
        newmaps = maps.add_fields(
            [numpy.zeros(len(maps))] * len(newfields), names=newfields
        )
        for item in newmaps:
            if not all(
                s == 0.0
                for s in [
                    item[parameters.spin1x],
                    item[parameters.spin1y],
                    item[parameters.spin2x],
                    item[parameters.spin2y],
                ]
            ):
                # Calculate the quantities required by jframe_to_l0frame
                s1_a, s1_az, s1_pol = coordinates.cartesian_to_spherical(
                    item[parameters.spin1x],
                    item[parameters.spin1y],
                    item[parameters.spin1z],
                )
                s2_a, s2_az, s2_pol = coordinates.cartesian_to_spherical(
                    item[parameters.spin2x],
                    item[parameters.spin2y],
                    item[parameters.spin2z],
                )

                out = jframe_to_l0frame(
                    item[parameters.mass1],
                    item[parameters.mass2],
                    item[parameters.f_ref],
                    phiref=item["phi_ref"],
                    thetajn=item[parameters.thetajn],
                    phijl=numpy.pi,
                    spin1_a=s1_a,
                    spin2_a=s2_a,
                    spin1_polar=s1_pol,
                    spin2_polar=s2_pol,
                    spin12_deltaphi=s1_az - s2_az,
                )

                for key in out:
                    item[key] = out[key]
            else:
                item[parameters.inclination] = item[parameters.thetajn]

        return newmaps


class SphericalToCartesian(BaseTransform):
    """
    Converts spherical coordinates to cartesian.

    Parameters
    ----------
    x : str
        The name of the x parameter.
    y : str
        The name of the y parameter.
    z : str
        The name of the z parameter.
    radial : str
        The name of the radial parameter.
    azimuthal : str
        The name of the azimuthal angle parameter.
    polar : str
        The name of the polar angle parameter.

    """

    name = "spherical_to_cartesian"

    def __init__(self, x, y, z, radial, azimuthal, polar):
        self.x = x
        self.y = y
        self.z = z
        self.radial = radial
        self.polar = polar
        self.azimuthal = azimuthal
        self._inputs = [self.radial, self.azimuthal, self.polar]
        self._outputs = [self.x, self.y, self.z]
        super().__init__()

    def transform(self, maps):
        """
        This function transforms from spherical to cartesian spins.

        Parameters
        ----------
        maps : a mapping object

        Examples
        --------
        Convert a dict of numpy.array:

        >>> import numpy
        >>> from pycbc import transforms
        >>> t = transforms.SphericalToCartesian('x', 'y', 'z',
                                                'a', 'phi', 'theta')
        >>> t.transform({'a': numpy.array([0.1]), 'phi': numpy.array([0.1]),
                        'theta': numpy.array([0.1])})
            {'a': array([ 0.1]), 'phi': array([ 0.1]), 'theta': array([ 0.1]),
             'x': array([ 0.00993347]), 'y': array([ 0.00099667]),
             'z': array([ 0.09950042])}

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        a = self.radial
        az = self.azimuthal
        po = self.polar
        x, y, z = coordinates.spherical_to_cartesian(maps[a], maps[az], maps[po])
        out = {self.x: x, self.y: y, self.z: z}
        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        """
        This function transforms from cartesian to spherical spins.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        x = self.x
        y = self.y
        z = self.z
        a, az, po = coordinates.cartesian_to_spherical(maps[x], maps[y], maps[z])
        out = {self.radial: a, self.azimuthal: az, self.polar: po}
        return self.format_output(maps, out)


class SphericalSpin1ToCartesianSpin1(SphericalToCartesian):
    """
    Converts spherical spin parameters (radial and two angles) to
    catesian spin parameters. This class only transforms spins for the first
    component mass.

    **Deprecation Warning:** This will be removed in a future update. Use
    :py:class:`SphericalToCartesian` with spin-parameter names passed in
    instead.
    """

    name = "spherical_spin_1_to_cartesian_spin_1"

    def __init__(self):
        logger.warning(
            "Deprecation warning: the %s transform will be "
            "removed in a future update. Please use %s instead, "
            "passing spin1x, spin1y, spin1z, spin1_a, "
            "spin1_azimuthal, spin1_polar as arguments.",
            self.name,
            SphericalToCartesian.name,
        )
        super().__init__(
            "spin1x", "spin1y", "spin1z", "spin1_a", "spin1_azimuthal", "spin1_polar"
        )


class SphericalSpin2ToCartesianSpin2(SphericalToCartesian):
    """
    Converts spherical spin parameters (radial and two angles) to
    catesian spin parameters. This class only transforms spins for the first
    component mass.

    **Deprecation Warning:** This will be removed in a future update. Use
    :py:class:`SphericalToCartesian` with spin-parameter names passed in
    instead.
    """

    name = "spherical_spin_2_to_cartesian_spin_2"

    def __init__(self):
        logger.warning(
            "Deprecation warning: the %s transform will be "
            "removed in a future update. Please use %s instead, "
            "passing spin2x, spin2y, spin2z, spin2_a, "
            "spin2_azimuthal, spin2_polar as arguments.",
            self.name,
            SphericalToCartesian.name,
        )
        super().__init__(
            "spin2x", "spin2y", "spin2z", "spin2_a", "spin2_azimuthal", "spin2_polar"
        )


class DistanceToRedshift(BaseTransform):
    """Converts distance to redshift."""

    name = "distance_to_redshift"
    inverse = None
    _inputs = [parameters.distance]
    _outputs = [parameters.redshift]

    def transform(self, maps):
        """
        This function transforms from distance to redshift.

        Parameters
        ----------
        maps : a mapping object

        Examples
        --------
        Convert a dict of numpy.array:

        >>> import numpy
        >>> from pycbc import transforms
        >>> t = transforms.DistanceToRedshift()
        >>> t.transform({'distance': numpy.array([1000])})
            {'distance': array([1000]), 'redshift': 0.19650987609144363}

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {parameters.redshift: cosmology.redshift(maps[parameters.distance])}
        return self.format_output(maps, out)


class AlignedMassSpinToCartesianSpin(BaseTransform):
    """Converts mass-weighted spins to cartesian z-axis spins."""

    name = "aligned_mass_spin_to_cartesian_spin"
    _inputs = [parameters.mass1, parameters.mass2, parameters.chi_eff, "chi_a"]
    _outputs = [
        parameters.mass1,
        parameters.mass2,
        parameters.spin1z,
        parameters.spin2z,
    ]

    def transform(self, maps):
        """
        This function transforms from aligned mass-weighted spins to
        cartesian spins aligned along the z-axis.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        mass1 = maps[parameters.mass1]
        mass2 = maps[parameters.mass2]
        out = {}
        out[parameters.spin1z] = conversions.spin1z_from_mass1_mass2_chi_eff_chi_a(
            mass1, mass2, maps[parameters.chi_eff], maps["chi_a"]
        )
        out[parameters.spin2z] = conversions.spin2z_from_mass1_mass2_chi_eff_chi_a(
            mass1, mass2, maps[parameters.chi_eff], maps["chi_a"]
        )
        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        """
        This function transforms from component masses and cartesian spins
        to mass-weighted spin parameters aligned with the angular momentum.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        mass1 = maps[parameters.mass1]
        spin1z = maps[parameters.spin1z]
        mass2 = maps[parameters.mass2]
        spin2z = maps[parameters.spin2z]
        out = {
            parameters.chi_eff: conversions.chi_eff(mass1, mass2, spin1z, spin2z),
            "chi_a": conversions.chi_a(mass1, mass2, spin1z, spin2z),
        }
        return self.format_output(maps, out)


class PrecessionMassSpinToCartesianSpin(BaseTransform):
    """Converts mass-weighted spins to cartesian x-y plane spins."""

    name = "precession_mass_spin_to_cartesian_spin"
    _inputs = [parameters.mass1, parameters.mass2, "xi1", "xi2", "phi_a", "phi_s"]
    _outputs = [
        parameters.mass1,
        parameters.mass2,
        parameters.spin1x,
        parameters.spin1y,
        parameters.spin2x,
        parameters.spin2y,
    ]

    def transform(self, maps):
        """
        This function transforms from mass-weighted spins to caretsian spins
        in the x-y plane.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        # find primary and secondary masses
        # since functions in conversions.py map to primary/secondary masses
        m_p = conversions.primary_mass(maps["mass1"], maps["mass2"])
        m_s = conversions.secondary_mass(maps["mass1"], maps["mass2"])

        # find primary and secondary xi
        # can re-purpose spin functions for just a generic variable
        xi_p = conversions.primary_spin(
            maps["mass1"], maps["mass2"], maps["xi1"], maps["xi2"]
        )
        xi_s = conversions.secondary_spin(
            maps["mass1"], maps["mass2"], maps["xi1"], maps["xi2"]
        )

        # convert using convention of conversions.py that is mass1 > mass2
        spinx_p = conversions.spin1x_from_xi1_phi_a_phi_s(
            xi_p, maps["phi_a"], maps["phi_s"]
        )
        spiny_p = conversions.spin1y_from_xi1_phi_a_phi_s(
            xi_p, maps["phi_a"], maps["phi_s"]
        )
        spinx_s = conversions.spin2x_from_mass1_mass2_xi2_phi_a_phi_s(
            m_p, m_s, xi_s, maps["phi_a"], maps["phi_s"]
        )
        spiny_s = conversions.spin2y_from_mass1_mass2_xi2_phi_a_phi_s(
            m_p, m_s, xi_s, maps["phi_a"], maps["phi_s"]
        )

        # map parameters from primary/secondary to indices
        out = {}
        if isinstance(m_p, numpy.ndarray):
            mass1, mass2 = map(numpy.array, [maps["mass1"], maps["mass2"]])
            mask_mass1_gte_mass2 = mass1 >= mass2
            mask_mass1_lt_mass2 = mass1 < mass2
            out[parameters.spin1x] = numpy.concatenate(
                (spinx_p[mask_mass1_gte_mass2], spinx_s[mask_mass1_lt_mass2])
            )
            out[parameters.spin1y] = numpy.concatenate(
                (spiny_p[mask_mass1_gte_mass2], spiny_s[mask_mass1_lt_mass2])
            )
            out[parameters.spin2x] = numpy.concatenate(
                (spinx_p[mask_mass1_lt_mass2], spinx_s[mask_mass1_gte_mass2])
            )
            out[parameters.spin2y] = numpy.concatenate(
                (spinx_p[mask_mass1_lt_mass2], spinx_s[mask_mass1_gte_mass2])
            )
        elif maps["mass1"] > maps["mass2"]:
            out[parameters.spin1x] = spinx_p
            out[parameters.spin1y] = spiny_p
            out[parameters.spin2x] = spinx_s
            out[parameters.spin2y] = spiny_s
        else:
            out[parameters.spin1x] = spinx_s
            out[parameters.spin1y] = spiny_s
            out[parameters.spin2x] = spinx_p
            out[parameters.spin2y] = spiny_p

        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        """
        This function transforms from component masses and cartesian spins to
        mass-weighted spin parameters perpendicular with the angular momentum.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        # convert
        out = {}
        xi1 = conversions.primary_xi(
            maps[parameters.mass1],
            maps[parameters.mass2],
            maps[parameters.spin1x],
            maps[parameters.spin1y],
            maps[parameters.spin2x],
            maps[parameters.spin2y],
        )
        xi2 = conversions.secondary_xi(
            maps[parameters.mass1],
            maps[parameters.mass2],
            maps[parameters.spin1x],
            maps[parameters.spin1y],
            maps[parameters.spin2x],
            maps[parameters.spin2y],
        )
        out["phi_a"] = conversions.phi_a(
            maps[parameters.mass1],
            maps[parameters.mass2],
            maps[parameters.spin1x],
            maps[parameters.spin1y],
            maps[parameters.spin2x],
            maps[parameters.spin2y],
        )
        out["phi_s"] = conversions.phi_s(
            maps[parameters.spin1x],
            maps[parameters.spin1y],
            maps[parameters.spin2x],
            maps[parameters.spin2y],
        )

        # map parameters from primary/secondary to indices
        if isinstance(xi1, numpy.ndarray):
            mass1, mass2 = map(
                numpy.array, [maps[parameters.mass1], maps[parameters.mass2]]
            )
            mask_mass1_gte_mass2 = mass1 >= mass2
            mask_mass1_lt_mass2 = mass1 < mass2
            out["xi1"] = numpy.concatenate(
                (xi1[mask_mass1_gte_mass2], xi2[mask_mass1_lt_mass2])
            )
            out["xi2"] = numpy.concatenate(
                (xi1[mask_mass1_gte_mass2], xi2[mask_mass1_lt_mass2])
            )
        elif maps["mass1"] > maps["mass2"]:
            out["xi1"] = xi1
            out["xi2"] = xi2
        else:
            out["xi1"] = xi2
            out["xi2"] = xi1

        return self.format_output(maps, out)


class CartesianSpinToChiP(BaseTransform):
    """Converts cartesian spins to `chi_p`."""

    name = "cartesian_spin_to_chi_p"
    _inputs = [
        parameters.mass1,
        parameters.mass2,
        parameters.spin1x,
        parameters.spin1y,
        parameters.spin2x,
        parameters.spin2y,
    ]
    _outputs = ["chi_p"]

    def transform(self, maps):
        """
        This function transforms from component masses and caretsian spins
        to chi_p.

        Parameters
        ----------
        maps : a mapping object

        Examples
        --------
        Convert a dict of numpy.array:

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        out["chi_p"] = conversions.chi_p(
            maps[parameters.mass1],
            maps[parameters.mass2],
            maps[parameters.spin1x],
            maps[parameters.spin1y],
            maps[parameters.spin2x],
            maps[parameters.spin2y],
        )
        return self.format_output(maps, out)


class LambdaFromTOVFile(BaseTransform):
    """
    Transforms mass values corresponding to Lambda values for a given EOS
    interpolating from the mass-Lambda data for that EOS read in from an
    external ASCII file.

    The interpolation of the mass-Lambda data is a one-dimensional piecewise
    linear interpolation. If the ``redshift_mass`` keyword argument is ``True``
    (the default), the mass values to be transformed are assumed to be detector
    frame masses. In that case, a distance should be provided along with the
    mass for transformation to the source frame mass before the Lambda values
    are extracted from the interpolation. If the transform is read in from a
    config file, an example code block would be:

    .. code-block:: ini

        [{section}-lambda1]
        name = lambda_from_tov_file
        mass_param = mass1
        lambda_param = lambda1
        distance = 40
        mass_lambda_file = {filepath}

    If this transform is used in a parameter estimation analysis where
    distance is a variable parameter, the distance to be used will vary
    with each draw. In that case, the example code block will be:

    .. code-block:: ini

        [{section}-lambda1]
        name = lambda_from_tov_file
        mass_param = mass1
        lambda_param = lambda1
        mass_lambda_file = filepath

    If your prior is in terms of the source-frame masses (``srcmass``), then
    you can shut off the redshifting by adding ``do-not-redshift-mass`` to the
    config file. In this case you do not need to worry about a distance.
    Example:

    .. code-block:: ini

        [{section}-lambda1]
        name = lambda_from_tov_file
        mass_param = srcmass1
        lambda_param = lambda1
        mass_lambda_file = filepath
        do-not-redshift-mass =

    Parameters
    ----------
    mass_param : str
        The name of the mass parameter to transform.
    lambda_param : str
        The name of the tidal deformability parameter that mass_param is to
        be converted to interpolating from the data in the mass-Lambda file.
    mass_lambda_file : str
        Path of the mass-Lambda data file. The first column in the data file
        should contain mass values, and the second column Lambda values.
    distance : float, optional
        The distance (in Mpc) of the source. Used to redshift the mass. Needed
        if ``redshift_mass`` is True and no distance parameter exists If
        None, then a distance must be provided to the transform.
    redshift_mass : bool, optional
        Redshift the mass parameters when computing the lambdas. Default is
        False.
    file_columns : list of str, optional
        The names and order of columns in the ``mass_lambda_file``. Must
        contain at least 'mass' and 'lambda'. If not provided, will assume the
        order is ('mass', 'lambda').

    """

    name = "lambda_from_tov_file"

    def __init__(
        self,
        mass_param,
        lambda_param,
        mass_lambda_file,
        distance=None,
        redshift_mass=True,
        file_columns=None,
    ):
        self._mass_lambda_file = mass_lambda_file
        self._mass_param = mass_param
        self._lambda_param = lambda_param
        self.redshift_mass = redshift_mass
        self._distance = distance
        self._inputs = [mass_param, "distance"]
        self._outputs = [lambda_param]
        if file_columns is None:
            file_columns = ["mass", "lambda"]
        dtype = [(fname, float) for fname in file_columns]
        data = numpy.loadtxt(self._mass_lambda_file, dtype=dtype)
        self._data = data
        super().__init__()

    @property
    def mass_param(self):
        """Returns the input mass parameter."""
        return self._mass_param

    @property
    def lambda_param(self):
        """Returns the output lambda parameter."""
        return self._lambda_param

    @property
    def data(self):
        return self._data

    @property
    def mass_data(self):
        """
        Returns the mass data read from the mass-Lambda data file for
        an EOS.
        """
        return self._data["mass"]

    @property
    def lambda_data(self):
        """
        Returns the Lambda data read from the mass-Lambda data file for
        an EOS.
        """
        return self._data["lambda"]

    @property
    def distance(self):
        """
        Returns the fixed distance to transform mass samples from detector
        to source frame if one is specified.
        """
        return self._distance

    @staticmethod
    def lambda_from_tov_data(m_src, mass_data, lambda_data):
        """
        Returns Lambda corresponding to a given mass interpolating from the
        TOV data.

        Parameters
        ----------
        m : float
            Value of the mass.
        mass_data : array
            Mass array from the Lambda-M curve of an EOS.
        lambda_data : array
            Lambda array from the Lambda-M curve of an EOS.

        Returns
        -------
        lambdav : float
            The Lambda corresponding to the mass `m` for the EOS considered.

        """
        if m_src > mass_data.max():
            # assume black hole
            lambdav = 0.0
        else:
            lambdav = numpy.interp(m_src, mass_data, lambda_data)
        return lambdav

    def transform(self, maps):
        """
        Computes the transformation of mass to Lambda.

        Parameters
        ----------
        maps : dict or FieldArray
            A dictionary or FieldArray which provides a map between the
            parameter name of the variable to transform and its value(s).

        Returns
        -------
        out : dict or FieldArray
            A map between the transformed variable name and value(s), along
            with the original variable name and value(s).

        """
        m = maps[self._mass_param]
        if self.redshift_mass:
            if self._distance is not None:
                d = self._distance
            else:
                try:
                    d = maps["distance"]
                except KeyError as e:
                    logger.warning(
                        "Either provide distance samples in the "
                        "list of samples to be transformed, or "
                        "provide a fixed distance value as input "
                        "when initializing LambdaFromTOVFile."
                    )
                    raise e
            shift = 1.0 / (1.0 + cosmology.redshift(abs(d)))
        else:
            shift = 1.0
        out = {
            self._lambda_param: self.lambda_from_tov_data(
                m * shift, self._data["mass"], self._data["lambda"]
            )
        }
        return self.format_output(maps, out)

    @classmethod
    def from_config(cls, cp, section, outputs):
        # see if we're redshifting masses
        if cp.has_option(f"{section}-{outputs}", "do-not-redshift-mass"):
            additional_opts = {"redshift_mass": False}
            skip_opts = ["do-not-redshift-mass"]
        else:
            additional_opts = None
            skip_opts = None
        return super().from_config(
            cp, section, outputs, skip_opts=skip_opts, additional_opts=additional_opts
        )


class LambdaFromMultipleTOVFiles(BaseTransform):
    """
    Uses multiple equation of states.

    Parameters
    ----------
    mass_param : str
        The name of the mass parameter to transform.
    lambda_param : str
        The name of the tidal deformability parameter that mass_param is to
        be converted to interpolating from the data in the mass-Lambda file.
    mass_lambda_file : str
        Path of the mass-Lambda data file. The first column in the data file
        should contain mass values, and the second column Lambda values.
    distance : float, optional
        The distance (in Mpc) of the source. Used to redshift the mass. If
        None, then a distance must be provided to the transform.
    file_columns : list of str, optional
        The names and order of columns in the ``mass_lambda_file``. Must
        contain at least 'mass' and 'lambda'. If not provided, will assume the
        order is ('radius', 'mass', 'lambda').

    """

    name = "lambda_from_multiple_tov_files"

    def __init__(
        self,
        mass_param,
        lambda_param,
        map_file,
        distance=None,
        redshift_mass=True,
        file_columns=None,
    ):
        self._map_file = map_file
        self._mass_param = mass_param
        self._lambda_param = lambda_param
        self._distance = distance
        self.redshift_mass = redshift_mass
        self._inputs = [mass_param, "eos", "distance"]
        self._outputs = [lambda_param]
        # create a dictionary of the EOS files from the map_file
        self._eos_files = {}
        with open(self._map_file) as fp:
            for line in fp:
                fname = line.rstrip("\n")
                eosidx = int(os.path.basename(fname).split(".")[0])
                self._eos_files[eosidx] = os.path.abspath(fname)
        # create an eos cache for fast load later
        self._eos_cache = {}
        if file_columns is None:
            file_columns = ("radius", "mass", "lambda")
        self._file_columns = file_columns
        super().__init__()

    @property
    def mass_param(self):
        """Returns the input mass parameter."""
        return self._mass_param

    @property
    def lambda_param(self):
        """Returns the output lambda parameter."""
        return self._lambda_param

    @property
    def map_file(self):
        """
        Returns the mass data read from the mass-Lambda data file for
        an EOS.
        """
        return self._map_file

    @property
    def distance(self):
        """
        Returns the fixed distance to transform mass samples from detector
        to source frame if one is specified.
        """
        return self._distance

    def get_eos(self, eos_index):
        """
        Gets the EOS for the given index.

        If the index is not in range returns None.
        """
        try:
            eos = self._eos_cache[eos_index]
        except KeyError:
            try:
                fname = self._eos_files[eos_index]
                eos = LambdaFromTOVFile(
                    mass_param=self._mass_param,
                    lambda_param=self._lambda_param,
                    mass_lambda_file=fname,
                    distance=self._distance,
                    redshift_mass=self.redshift_mass,
                    file_columns=self._file_columns,
                )
                self._eos_cache[eos_index] = eos
            except KeyError:
                eos = None
        return eos

    def transform(self, maps):
        """Transforms mass value and eos index into a lambda value"""
        # floor
        eos_index = int(maps["eos"])
        eos = self.get_eos(eos_index)
        if eos is not None:
            return eos.transform(maps)
        # no eos, just return nan
        out = {self._lambda_param: numpy.nan}
        return self.format_output(maps, out)

    @classmethod
    def from_config(cls, cp, section, outputs):
        # see if we're redshifting masses
        if cp.has_option(f"{section}-{outputs}", "do-not-redshift-mass"):
            additional_opts = {"redshift_mass": False}
            skip_opts = ["do-not-redshift-mass"]
        else:
            additional_opts = None
            skip_opts = None
        return super().from_config(
            cp, section, outputs, skip_opts=skip_opts, additional_opts=additional_opts
        )


class GEOToSSB(BaseTransform):
    """
    Converts arrival time, sky localization, and polarization angle in the
    geocentric frame to the corresponding values in the SSB frame.
    """

    name = "geo_to_ssb"

    default_params_name = {
        "default_tc_geo": parameters.tc,
        "default_longitude_geo": parameters.ra,
        "default_latitude_geo": parameters.dec,
        "default_polarization_geo": parameters.polarization,
        "default_tc_ssb": parameters.tc,
        "default_longitude_ssb": parameters.eclipticlongitude,
        "default_latitude_ssb": parameters.eclipticlatitude,
        "default_polarization_ssb": parameters.polarization,
    }

    def __init__(
        self,
        tc_geo_param=None,
        longitude_geo_param=None,
        latitude_geo_param=None,
        polarization_geo_param=None,
        tc_ssb_param=None,
        longitude_ssb_param=None,
        latitude_ssb_param=None,
        polarization_ssb_param=None,
    ):
        params = [
            tc_geo_param,
            longitude_geo_param,
            latitude_geo_param,
            polarization_geo_param,
            tc_ssb_param,
            longitude_ssb_param,
            latitude_ssb_param,
            polarization_ssb_param,
        ]

        for index in range(len(params)):
            if params[index] is None:
                key = list(self.default_params_name.keys())[index]
                params[index] = self.default_params_name[key]

        self.tc_geo_param = params[0]
        self.longitude_geo_param = params[1]
        self.latitude_geo_param = params[2]
        self.polarization_geo_param = params[3]
        self.tc_ssb_param = params[4]
        self.longitude_ssb_param = params[5]
        self.latitude_ssb_param = params[6]
        self.polarization_ssb_param = params[7]
        self._inputs = [
            self.tc_geo_param,
            self.longitude_geo_param,
            self.latitude_geo_param,
            self.polarization_geo_param,
        ]
        self._outputs = [
            self.tc_ssb_param,
            self.longitude_ssb_param,
            self.latitude_ssb_param,
            self.polarization_ssb_param,
        ]

        super().__init__()

    def transform(self, maps):
        """
        This function transforms arrival time, sky localization,
        and polarization angle in the geocentric frame to the corresponding
        values in the SSB frame.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        (
            out[self.tc_ssb_param],
            out[self.longitude_ssb_param],
            out[self.latitude_ssb_param],
            out[self.polarization_ssb_param],
        ) = coordinates.geo_to_ssb(
            maps[self.tc_geo_param],
            maps[self.longitude_geo_param],
            maps[self.latitude_geo_param],
            maps[self.polarization_geo_param],
        )
        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        """
        This function transforms arrival time, sky localization,
        and polarization angle in the SSB frame to the corresponding
        values in the geocentric frame.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        (
            out[self.tc_geo_param],
            out[self.longitude_geo_param],
            out[self.latitude_geo_param],
            out[self.polarization_geo_param],
        ) = coordinates.ssb_to_geo(
            maps[self.tc_ssb_param],
            maps[self.longitude_ssb_param],
            maps[self.latitude_ssb_param],
            maps[self.polarization_ssb_param],
        )
        return self.format_output(maps, out)

    @classmethod
    def from_config(cls, cp, section, outputs):
        tag = outputs
        skip_opts = []
        additional_opts = {}

        # get custom variable names
        variables = {
            "tc-geo": cls.default_params_name["default_tc_geo"],
            "longitude-geo": cls.default_params_name["default_longitude_geo"],
            "latitude-geo": cls.default_params_name["default_latitude_geo"],
            "polarization-geo": cls.default_params_name["default_polarization_geo"],
            "tc-ssb": cls.default_params_name["default_tc_ssb"],
            "longitude-ssb": cls.default_params_name["default_longitude_ssb"],
            "latitude-ssb": cls.default_params_name["default_latitude_ssb"],
            "polarization-ssb": cls.default_params_name["default_polarization_ssb"],
        }
        for param_name, default in variables.items():
            name_underline = param_name.replace("-", "_")
            if cp.has_option(f"{section}-{outputs}", param_name):
                skip_opts.append(param_name)
                additional_opts.update(
                    {
                        name_underline + "_param": cp.get_opt_tag(
                            section, param_name, tag
                        )
                    }
                )
            else:
                additional_opts.update({name_underline + "_param": default})

        return super().from_config(
            cp, section, outputs, skip_opts=skip_opts, additional_opts=additional_opts
        )


class LISAToSSB(BaseTransform):
    """
    Converts arrival time, sky localization, and polarization angle in the
    LISA frame to the corresponding values in the SSB frame.
    """

    name = "lisa_to_ssb"

    default_params_name = {
        "default_tc_lisa": parameters.tc,
        "default_longitude_lisa": parameters.eclipticlongitude,
        "default_latitude_lisa": parameters.eclipticlatitude,
        "default_polarization_lisa": parameters.polarization,
        "default_tc_ssb": parameters.tc,
        "default_longitude_ssb": parameters.eclipticlongitude,
        "default_latitude_ssb": parameters.eclipticlatitude,
        "default_polarization_ssb": parameters.polarization,
    }

    def __init__(
        self,
        tc_lisa_param=None,
        longitude_lisa_param=None,
        latitude_lisa_param=None,
        polarization_lisa_param=None,
        tc_ssb_param=None,
        longitude_ssb_param=None,
        latitude_ssb_param=None,
        polarization_ssb_param=None,
    ):
        params = [
            tc_lisa_param,
            longitude_lisa_param,
            latitude_lisa_param,
            polarization_lisa_param,
            tc_ssb_param,
            longitude_ssb_param,
            latitude_ssb_param,
            polarization_ssb_param,
        ]
        for index in range(len(params)):
            if params[index] is None:
                key = list(self.default_params_name.keys())[index]
                params[index] = self.default_params_name[key]

        self.tc_lisa_param = params[0]
        self.longitude_lisa_param = params[1]
        self.latitude_lisa_param = params[2]
        self.polarization_lisa_param = params[3]
        self.tc_ssb_param = params[4]
        self.longitude_ssb_param = params[5]
        self.latitude_ssb_param = params[6]
        self.polarization_ssb_param = params[7]
        self._inputs = [
            self.tc_lisa_param,
            self.longitude_lisa_param,
            self.latitude_lisa_param,
            self.polarization_lisa_param,
        ]
        self._outputs = [
            self.tc_ssb_param,
            self.longitude_ssb_param,
            self.latitude_ssb_param,
            self.polarization_ssb_param,
        ]
        super().__init__()

    def transform(self, maps):
        """
        This function transforms arrival time, sky localization,
        and polarization angle in the LISA frame to the corresponding
        values in the SSB frame.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        (
            out[self.tc_ssb_param],
            out[self.longitude_ssb_param],
            out[self.latitude_ssb_param],
            out[self.polarization_ssb_param],
        ) = coordinates.lisa_to_ssb(
            maps[self.tc_lisa_param],
            maps[self.longitude_lisa_param],
            maps[self.latitude_lisa_param],
            maps[self.polarization_lisa_param],
        )
        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        """
        This function transforms arrival time, sky localization,
        and polarization angle in the SSB frame to the corresponding
        values in the LISA frame.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        (
            out[self.tc_lisa_param],
            out[self.longitude_lisa_param],
            out[self.latitude_lisa_param],
            out[self.polarization_lisa_param],
        ) = coordinates.ssb_to_lisa(
            maps[self.tc_ssb_param],
            maps[self.longitude_ssb_param],
            maps[self.latitude_ssb_param],
            maps[self.polarization_ssb_param],
        )
        return self.format_output(maps, out)

    @classmethod
    def from_config(cls, cp, section, outputs):
        tag = outputs
        skip_opts = []
        additional_opts = {}

        # get custom variable names
        variables = {
            "tc-lisa": cls.default_params_name["default_tc_lisa"],
            "longitude-lisa": cls.default_params_name["default_longitude_lisa"],
            "latitude-lisa": cls.default_params_name["default_latitude_lisa"],
            "polarization-lisa": cls.default_params_name["default_polarization_lisa"],
            "tc-ssb": cls.default_params_name["default_tc_ssb"],
            "longitude-ssb": cls.default_params_name["default_longitude_ssb"],
            "latitude-ssb": cls.default_params_name["default_latitude_ssb"],
            "polarization-ssb": cls.default_params_name["default_polarization_ssb"],
        }
        for param_name, default in variables.items():
            name_underline = param_name.replace("-", "_")
            if cp.has_option(f"{section}-{outputs}", param_name):
                skip_opts.append(param_name)
                additional_opts.update(
                    {
                        name_underline + "_param": cp.get_opt_tag(
                            section, param_name, tag
                        )
                    }
                )
            else:
                additional_opts.update({name_underline + "_param": default})

        return super().from_config(
            cp, section, outputs, skip_opts=skip_opts, additional_opts=additional_opts
        )


class LISAToGEO(BaseTransform):
    """
    Converts arrival time, sky localization, and polarization angle in the
    LISA frame to the corresponding values in the geocentric frame.
    """

    name = "lisa_to_geo"

    default_params_name = {
        "default_tc_lisa": parameters.tc,
        "default_longitude_lisa": parameters.eclipticlongitude,
        "default_latitude_lisa": parameters.eclipticlatitude,
        "default_polarization_lisa": parameters.polarization,
        "default_tc_geo": parameters.tc,
        "default_longitude_geo": parameters.ra,
        "default_latitude_geo": parameters.dec,
        "default_polarization_geo": parameters.polarization,
    }

    def __init__(
        self,
        tc_lisa_param=None,
        longitude_lisa_param=None,
        latitude_lisa_param=None,
        polarization_lisa_param=None,
        tc_geo_param=None,
        longitude_geo_param=None,
        latitude_geo_param=None,
        polarization_geo_param=None,
    ):
        params = [
            tc_lisa_param,
            longitude_lisa_param,
            latitude_lisa_param,
            polarization_lisa_param,
            tc_geo_param,
            longitude_geo_param,
            latitude_geo_param,
            polarization_geo_param,
        ]
        for index in range(len(params)):
            if params[index] is None:
                key = list(self.default_params_name.keys())[index]
                params[index] = self.default_params_name[key]

        self.tc_lisa_param = params[0]
        self.longitude_lisa_param = params[1]
        self.latitude_lisa_param = params[2]
        self.polarization_lisa_param = params[3]
        self.tc_geo_param = params[4]
        self.longitude_geo_param = params[5]
        self.latitude_geo_param = params[6]
        self.polarization_geo_param = params[7]
        self._inputs = [
            self.tc_lisa_param,
            self.longitude_lisa_param,
            self.latitude_lisa_param,
            self.polarization_lisa_param,
        ]
        self._outputs = [
            self.tc_geo_param,
            self.longitude_geo_param,
            self.latitude_geo_param,
            self.polarization_geo_param,
        ]
        super().__init__()

    def transform(self, maps):
        """
        This function transforms arrival time, sky localization,
        and polarization angle in the LISA frame to the corresponding
        values in the geocentric frame.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        (
            out[self.tc_geo_param],
            out[self.longitude_geo_param],
            out[self.latitude_geo_param],
            out[self.polarization_geo_param],
        ) = coordinates.lisa_to_geo(
            maps[self.tc_lisa_param],
            maps[self.longitude_lisa_param],
            maps[self.latitude_lisa_param],
            maps[self.polarization_lisa_param],
        )
        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        """
        This function transforms arrival time, sky localization,
        and polarization angle in the geocentric frame to the corresponding
        values in the LISA frame.

        Parameters
        ----------
        maps : a mapping object

        Returns
        -------
        out : dict
            A dict with key as parameter name and value as numpy.array or float
            of transformed values.

        """
        out = {}
        (
            out[self.tc_lisa_param],
            out[self.longitude_lisa_param],
            out[self.latitude_lisa_param],
            out[self.polarization_lisa_param],
        ) = coordinates.geo_to_lisa(
            maps[self.tc_geo_param],
            maps[self.longitude_geo_param],
            maps[self.latitude_geo_param],
            maps[self.polarization_geo_param],
        )
        return self.format_output(maps, out)

    @classmethod
    def from_config(cls, cp, section, outputs):
        tag = outputs
        skip_opts = []
        additional_opts = {}

        # get custom variable names
        variables = {
            "tc-lisa": cls.default_params_name["default_tc_lisa"],
            "longitude-lisa": cls.default_params_name["default_longitude_lisa"],
            "latitude-lisa": cls.default_params_name["default_latitude_lisa"],
            "polarization-lisa": cls.default_params_name["default_polarization_lisa"],
            "tc-geo": cls.default_params_name["default_tc_geo"],
            "longitude-geo": cls.default_params_name["default_longitude_geo"],
            "latitude-geo": cls.default_params_name["default_latitude_geo"],
            "polarization-geo": cls.default_params_name["default_polarization_geo"],
        }
        for param_name, default in variables.items():
            name_underline = param_name.replace("-", "_")
            if cp.has_option(f"{section}-{outputs}", param_name):
                skip_opts.append(param_name)
                additional_opts.update(
                    {
                        name_underline + "_param": cp.get_opt_tag(
                            section, param_name, tag
                        )
                    }
                )
            else:
                additional_opts.update({name_underline + "_param": default})

        return super().from_config(
            cp, section, outputs, skip_opts=skip_opts, additional_opts=additional_opts
        )


class Log(BaseTransform):
    """
    Applies a log transform from an `inputvar` parameter to an `outputvar`
    parameter. This is the inverse of the exponent transform.

    Parameters
    ----------
    inputvar : str
        The name of the parameter to transform.
    outputvar : str
        The name of the transformed parameter.

    """

    name = "log"

    def __init__(self, inputvar, outputvar):
        self._inputvar = inputvar
        self._outputvar = outputvar
        self._inputs = [inputvar]
        self._outputs = [outputvar]
        super().__init__()

    @property
    def inputvar(self):
        """Returns the input parameter."""
        return self._inputvar

    @property
    def outputvar(self):
        """Returns the output parameter."""
        return self._outputvar

    def transform(self, maps):
        r"""
        Computes :math:`\log(x)`.

        Parameters
        ----------
        maps : dict or FieldArray
            A dictionary or FieldArray which provides a map between the
            parameter name of the variable to transform and its value(s).

        Returns
        -------
        out : dict or FieldArray
            A map between the transformed variable name and value(s), along
            with the original variable name and value(s).

        """
        x = maps[self._inputvar]
        out = {self._outputvar: numpy.log(x)}
        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        r"""
        Computes :math:`y = e^{x}`.

        Parameters
        ----------
        maps : dict or FieldArray
            A dictionary or FieldArray which provides a map between the
            parameter name of the variable to transform and its value(s).

        Returns
        -------
        out : dict or FieldArray
            A map between the transformed variable name and value(s), along
            with the original variable name and value(s).

        """
        y = maps[self._outputvar]
        out = {self._inputvar: numpy.exp(y)}
        return self.format_output(maps, out)

    def jacobian(self, maps):
        r"""
        Computes the Jacobian of :math:`y = \log(x)`.

        This is:

        .. math::

            \frac{\mathrm{d}y}{\mathrm{d}x} = \frac{1}{x}.

        Parameters
        ----------
        maps : dict or FieldArray
            A dictionary or FieldArray which provides a map between the
            parameter name of the variable to transform and its value(s).

        Returns
        -------
        float
            The value of the jacobian at the given point(s).

        """
        x = maps[self._inputvar]
        return 1.0 / x

    def inverse_jacobian(self, maps):
        r"""
        Computes the Jacobian of :math:`y = e^{x}`.

        This is:

        .. math::

            \frac{\mathrm{d}y}{\mathrm{d}x} = e^{x}.

        Parameters
        ----------
        maps : dict or FieldArray
            A dictionary or FieldArray which provides a map between the
            parameter name of the variable to transform and its value(s).

        Returns
        -------
        float
            The value of the jacobian at the given point(s).

        """
        x = maps[self._outputvar]
        return numpy.exp(x)


class Logit(BaseTransform):
    r"""
    Applies a logit transform from an `inputvar` parameter to an `outputvar`
    parameter. This is the inverse of the logistic transform.

    Typically, the input of the logit function is assumed to have domain
    :math:`\in (0, 1)`. However, the `domain` argument can be used to expand
    this to any finite real interval.

    Parameters
    ----------
    inputvar : str
        The name of the parameter to transform.
    outputvar : str
        The name of the transformed parameter.
    domain : tuple or distributions.bounds.Bounds, optional
        The domain of the input parameter. Can be any finite
        interval. Default is (0., 1.).

    """

    name = "logit"

    def __init__(self, inputvar, outputvar, domain=(0.0, 1.0)):
        self._inputvar = inputvar
        self._outputvar = outputvar
        self._inputs = [inputvar]
        self._outputs = [outputvar]
        self._bounds = Bounds(domain[0], domain[1], btype_min="open", btype_max="open")
        # shortcuts for quick access later
        self._a = domain[0]
        self._b = domain[1]
        super().__init__()

    @property
    def inputvar(self):
        """Returns the input parameter."""
        return self._inputvar

    @property
    def outputvar(self):
        """Returns the output parameter."""
        return self._outputvar

    @property
    def bounds(self):
        """Returns the domain of the input parameter."""
        return self._bounds

    @staticmethod
    def logit(x, a=0.0, b=1.0):
        r"""
        Computes the logit function with domain :math:`x \in (a, b)`.

        This is given by:

        .. math::

            \mathrm{logit}(x; a, b) = \log\left(\frac{x-a}{b-x}\right).

        Note that this is also the inverse of the logistic function with range
        :math:`(a, b)`.

        Parameters
        ----------
        x : float
            The value to evaluate.
        a : float, optional
            The minimum bound of the domain of x. Default is 0.
        b : float, optional
            The maximum bound of the domain of x. Default is 1.

        Returns
        -------
        float
            The logit of x.

        """
        return numpy.log(x - a) - numpy.log(b - x)

    @staticmethod
    def logistic(x, a=0.0, b=1.0):
        r"""
        Computes the logistic function with range :math:`\in (a, b)`.

        This is given by:

        .. math::

            \mathrm{logistic}(x; a, b) = \frac{a + b e^x}{1 + e^x}.

        Note that this is also the inverse of the logit function with domain
        :math:`(a, b)`.

        Parameters
        ----------
        x : float
            The value to evaluate.
        a : float, optional
            The minimum bound of the range of the logistic function. Default
            is 0.
        b : float, optional
            The maximum bound of the range of the logistic function. Default
            is 1.

        Returns
        -------
        float
            The logistic of x.

        """
        expx = numpy.exp(x)
        return (a + b * expx) / (1.0 + expx)

    def transform(self, maps):
        r"""
        Computes :math:`\mathrm{logit}(x; a, b)`.

        The domain :math:`a, b` of :math:`x` are given by the class's bounds.

        Parameters
        ----------
        maps : dict or FieldArray
            A dictionary or FieldArray which provides a map between the
            parameter name of the variable to transform and its value(s).

        Returns
        -------
        out : dict or FieldArray
            A map between the transformed variable name and value(s), along
            with the original variable name and value(s).

        """
        x = maps[self._inputvar]
        # check that x is in bounds
        if not numpy.all(self._bounds.contains(x)):
            raise ValueError("one or more values are not in bounds")
        out = {self._outputvar: self.logit(x, self._a, self._b)}
        return self.format_output(maps, out)

    def inverse_transform(self, maps):
        r"""
        Computes :math:`y = \mathrm{logistic}(x; a,b)`.

        The codomain :math:`a, b` of :math:`y` are given by the class's bounds.

        Parameters
        ----------
        maps : dict or FieldArray
            A dictionary or FieldArray which provides a map between the
            parameter name of the variable to transform and its value(s).

        Returns
        -------
        out : dict or FieldArray
            A map between the transformed variable name and value(s), along
            with the original variable name and value(s).

        """
        y = maps[self._outputvar]
        out = {self._inputvar: self.logistic(y, self._a, self._b)}
        return self.format_output(maps, out)

    def jacobian(self, maps):
        r"""
        Computes the Jacobian of :math:`y = \mathrm{logit}(x; a,b)`.

        This is:

        .. math::

            \frac{\mathrm{d}y}{\mathrm{d}x} = \frac{b -a}{(x-a)(b-x)},

        where :math:`x \in (a, b)`.

        Parameters
        ----------
        maps : dict or FieldArray
            A dictionary or FieldArray which provides a map between the
            parameter name of the variable to transform and its value(s).

        Returns
        -------
        float
            The value of the jacobian at the given point(s).

        """
        x = maps[self._inputvar]
        # check that x is in bounds
        if not numpy.all(self._bounds.contains(x)):
            raise ValueError("one or more values are not in bounds")
        return (self._b - self._a) / ((x - self._a) * (self._b - x))

    def inverse_jacobian(self, maps):
        r"""
        Computes the Jacobian of :math:`y = \mathrm{logistic}(x; a,b)`.

        This is:

        .. math::

            \frac{\mathrm{d}y}{\mathrm{d}x} = \frac{e^x (b-a)}{(1+e^y)^2},

        where :math:`y \in (a, b)`.

        Parameters
        ----------
        maps : dict or FieldArray
            A dictionary or FieldArray which provides a map between the
            parameter name of the variable to transform and its value(s).

        Returns
        -------
        float
            The value of the jacobian at the given point(s).

        """
        x = maps[self._outputvar]
        expx = numpy.exp(x)
        return expx * (self._b - self._a) / (1.0 + expx) ** 2.0

    @classmethod
    def from_config(cls, cp, section, outputs, skip_opts=None, additional_opts=None):
        """
        Initializes a Logit transform from the given section.

        The section must specify an input and output variable name. The domain
        of the input may be specified using `min-{input}`, `max-{input}`.
        Example:

        .. code-block:: ini

            [{section}-logitq]
            name = logit
            inputvar = q
            outputvar = logitq
            min-q = 1
            max-q = 8

        Parameters
        ----------
        cp : pycbc.workflow.WorkflowConfigParser
            A parsed configuration file that contains the transform options.
        section : str
            Name of the section in the configuration file.
        outputs : str
            The names of the parameters that are output by this transformation,
            separated by `VARARGS_DELIM`. These must appear in the "tag" part
            of the section header.
        skip_opts : list, optional
            Do not read options in the given list.
        additional_opts : dict, optional
            Any additional arguments to pass to the class. If an option is
            provided that also exists in the config file, the value provided
            will be used instead of being read from the file.

        Returns
        -------
        cls
            An instance of the class.

        """
        # pull out the minimum, maximum values of the input variable
        inputvar = cp.get_opt_tag(section, "inputvar", outputs)
        s = f"{section}-{outputs}"
        opt = f"min-{inputvar}"
        if skip_opts is None:
            skip_opts = []
        additional_opts = {} if additional_opts is None else additional_opts.copy()
        if cp.has_option(s, opt):
            a = cp.get_opt_tag(section, opt, outputs)
            skip_opts.append(opt)
        else:
            a = None
        opt = f"max-{inputvar}"
        if cp.has_option(s, opt):
            b = cp.get_opt_tag(section, opt, outputs)
            skip_opts.append(opt)
        else:
            b = None
        if (a is None and b is not None) or (b is None and a is not None):
            raise ValueError(
                f"if providing a min(max)-{inputvar}, "
                f"must also provide a max(min)-{inputvar}"
            )
        if a is not None:
            additional_opts.update({"domain": (float(a), float(b))})
        return super().from_config(cp, section, outputs, skip_opts, additional_opts)


#
# =============================================================================
#
#                             Inverse Transforms
#
# =============================================================================
#
class Mass1Mass2ToMchirpQ(MchirpQToMass1Mass2):
    """The inverse of MchirpQToMass1Mass2."""

    name = "mass1_mass2_to_mchirp_q"
    inverse = MchirpQToMass1Mass2
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform
    jacobian = inverse.inverse_jacobian
    inverse_jacobian = inverse.jacobian

    def __init__(
        self, mass1_param=None, mass2_param=None, mchirp_param=None, q_param=None
    ):
        if mass1_param is None:
            mass1_param = parameters.mass1
        if mass2_param is None:
            mass2_param = parameters.mass2
        if mchirp_param is None:
            mchirp_param = parameters.mchirp
        if q_param is None:
            q_param = parameters.q
        self.mass1_param = mass1_param
        self.mass2_param = mass2_param
        self.mchirp_param = mchirp_param
        self.q_param = q_param
        self._inputs = [self.mass1_param, self.mass2_param]
        self._outputs = [self.mchirp_param, self.q_param]
        BaseTransform.__init__(self)


class Mass1Mass2ToMchirpEta(MchirpEtaToMass1Mass2):
    """The inverse of MchirpEtaToMass1Mass2."""

    name = "mass1_mass2_to_mchirp_eta"
    inverse = MchirpEtaToMass1Mass2
    _inputs = inverse._outputs
    _outputs = inverse._inputs
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform
    jacobian = inverse.inverse_jacobian
    inverse_jacobian = inverse.jacobian


class DistanceToChirpDistance(ChirpDistanceToDistance):
    """The inverse of ChirpDistanceToDistance."""

    name = "distance_to_chirp_distance"
    inverse = ChirpDistanceToDistance
    _inputs = [parameters.distance, parameters.mchirp]
    _outputs = [parameters.chirp_distance]
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform
    jacobian = inverse.inverse_jacobian
    inverse_jacobian = inverse.jacobian


class CartesianToSpherical(SphericalToCartesian):
    """
    Converts spherical coordinates to cartesian.

    Parameters
    ----------
    x : str
        The name of the x parameter.
    y : str
        The name of the y parameter.
    z : str
        The name of the z parameter.
    radial : str
        The name of the radial parameter.
    azimuthal : str
        The name of the azimuthal angle parameter.
    polar : str
        The name of the polar angle parameter.

    """

    name = "cartesian_to_spherical"
    inverse = SphericalToCartesian
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform
    jacobian = inverse.inverse_jacobian
    inverse_jacobian = inverse.jacobian

    def __init__(self, *args):
        super().__init__(*args)
        # swap inputs and outputs
        outputs = self._inputs
        inputs = self._outputs
        self._inputs = inputs
        self._outputs = outputs
        self.inputs = set(self._inputs)
        self.outputs = set(self._outputs)


class CartesianSpin1ToSphericalSpin1(CartesianToSpherical):
    """
    The inverse of SphericalSpin1ToCartesianSpin1.

    **Deprecation Warning:** This will be removed in a future update. Use
    :py:class:`CartesianToSpherical` with spin-parameter names passed in
    instead.
    """

    name = "cartesian_spin_1_to_spherical_spin_1"

    def __init__(self):
        logger.warning(
            "Deprecation warning: the %s transform will be "
            "removed in a future update. Please use %s instead, "
            "passing spin1x, spin1y, spin1z, spin1_a, "
            "spin1_azimuthal, spin1_polar as arguments.",
            self.name,
            CartesianToSpherical.name,
        )
        super().__init__(
            "spin1x", "spin1y", "spin1z", "spin1_a", "spin1_azimuthal", "spin1_polar"
        )


class CartesianSpin2ToSphericalSpin2(CartesianToSpherical):
    """
    The inverse of SphericalSpin2ToCartesianSpin2.

    **Deprecation Warning:** This will be removed in a future update. Use
    :py:class:`CartesianToSpherical` with spin-parameter names passed in
    instead.
    """

    name = "cartesian_spin_2_to_spherical_spin_2"

    def __init__(self):
        logger.warning(
            "Deprecation warning: the %s transform will be "
            "removed in a future update. Please use %s instead, "
            "passing spin2x, spin2y, spin2z, spin2_a, "
            "spin2_azimuthal, spin2_polar as arguments.",
            self.name,
            CartesianToSpherical.name,
        )
        super().__init__(
            "spin2x", "spin2y", "spin2z", "spin2_a", "spin2_azimuthal", "spin2_polar"
        )


class CartesianSpinToAlignedMassSpin(AlignedMassSpinToCartesianSpin):
    """The inverse of AlignedMassSpinToCartesianSpin."""

    name = "cartesian_spin_to_aligned_mass_spin"
    inverse = AlignedMassSpinToCartesianSpin
    _inputs = inverse._outputs
    _outputs = inverse._inputs
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform
    jacobian = inverse.inverse_jacobian
    inverse_jacobian = inverse.jacobian


class CartesianSpinToPrecessionMassSpin(PrecessionMassSpinToCartesianSpin):
    """The inverse of PrecessionMassSpinToCartesianSpin."""

    name = "cartesian_spin_to_precession_mass_spin"
    inverse = PrecessionMassSpinToCartesianSpin
    _inputs = inverse._outputs
    _outputs = inverse._inputs
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform
    jacobian = inverse.inverse_jacobian
    inverse_jacobian = inverse.jacobian


class ChiPToCartesianSpin(CartesianSpinToChiP):
    """The inverse of `CartesianSpinToChiP`."""

    name = "cartesian_spin_to_chi_p"
    inverse = CartesianSpinToChiP
    _inputs = inverse._outputs
    _outputs = inverse._inputs
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform
    jacobian = inverse.inverse_jacobian
    inverse_jacobian = inverse.jacobian


class SSBToGEO(GEOToSSB):
    """The inverse of GEOToSSB."""

    name = "ssb_to_geo"
    inverse = GEOToSSB
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform

    def __init__(
        self,
        tc_geo_param=None,
        longitude_geo_param=None,
        latitude_geo_param=None,
        polarization_geo_param=None,
        tc_ssb_param=None,
        longitude_ssb_param=None,
        latitude_ssb_param=None,
        polarization_ssb_param=None,
    ):
        params = [
            tc_geo_param,
            longitude_geo_param,
            latitude_geo_param,
            polarization_geo_param,
            tc_ssb_param,
            longitude_ssb_param,
            latitude_ssb_param,
            polarization_ssb_param,
        ]
        for index in range(len(params)):
            if params[index] is None:
                key = list(self.default_params_name.keys())[index]
                params[index] = self.default_params_name[key]

        self.tc_geo_param = params[0]
        self.longitude_geo_param = params[1]
        self.latitude_geo_param = params[2]
        self.polarization_geo_param = params[3]
        self.tc_ssb_param = params[4]
        self.longitude_ssb_param = params[5]
        self.latitude_ssb_param = params[6]
        self.polarization_ssb_param = params[7]
        self._inputs = [
            self.tc_ssb_param,
            self.longitude_ssb_param,
            self.latitude_ssb_param,
            self.polarization_ssb_param,
        ]
        self._outputs = [
            self.tc_geo_param,
            self.longitude_geo_param,
            self.latitude_geo_param,
            self.polarization_geo_param,
        ]


class SSBToLISA(LISAToSSB):
    """The inverse of LISAToSSB."""

    name = "ssb_to_lisa"
    inverse = LISAToSSB
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform

    def __init__(
        self,
        tc_lisa_param=None,
        longitude_lisa_param=None,
        latitude_lisa_param=None,
        polarization_lisa_param=None,
        tc_ssb_param=None,
        longitude_ssb_param=None,
        latitude_ssb_param=None,
        polarization_ssb_param=None,
    ):
        params = [
            tc_lisa_param,
            longitude_lisa_param,
            latitude_lisa_param,
            polarization_lisa_param,
            tc_ssb_param,
            longitude_ssb_param,
            latitude_ssb_param,
            polarization_ssb_param,
        ]
        for index in range(len(params)):
            if params[index] is None:
                key = list(self.default_params_name.keys())[index]
                params[index] = self.default_params_name[key]

        self.tc_lisa_param = params[0]
        self.longitude_lisa_param = params[1]
        self.latitude_lisa_param = params[2]
        self.polarization_lisa_param = params[3]
        self.tc_ssb_param = params[4]
        self.longitude_ssb_param = params[5]
        self.latitude_ssb_param = params[6]
        self.polarization_ssb_param = params[7]
        self._inputs = [
            self.tc_ssb_param,
            self.longitude_ssb_param,
            self.latitude_ssb_param,
            self.polarization_ssb_param,
        ]
        self._outputs = [
            self.tc_lisa_param,
            self.longitude_lisa_param,
            self.latitude_lisa_param,
            self.polarization_lisa_param,
        ]


class GEOToLISA(LISAToGEO):
    """The inverse of LISAToGEO."""

    name = "geo_to_lisa"
    inverse = LISAToGEO
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform

    def __init__(
        self,
        tc_lisa_param=None,
        longitude_lisa_param=None,
        latitude_lisa_param=None,
        polarization_lisa_param=None,
        tc_geo_param=None,
        longitude_geo_param=None,
        latitude_geo_param=None,
        polarization_geo_param=None,
    ):
        params = [
            tc_lisa_param,
            longitude_lisa_param,
            latitude_lisa_param,
            polarization_lisa_param,
            tc_geo_param,
            longitude_geo_param,
            latitude_geo_param,
            polarization_geo_param,
        ]
        for index in range(len(params)):
            if params[index] is None:
                key = list(self.default_params_name.keys())[index]
                params[index] = self.default_params_name[key]

        self.tc_lisa_param = params[0]
        self.longitude_lisa_param = params[1]
        self.latitude_lisa_param = params[2]
        self.polarization_lisa_param = params[3]
        self.tc_geo_param = params[4]
        self.longitude_geo_param = params[5]
        self.latitude_geo_param = params[6]
        self.polarization_geo_param = params[7]
        self._inputs = [
            self.tc_geo_param,
            self.longitude_geo_param,
            self.latitude_geo_param,
            self.polarization_geo_param,
        ]
        self._outputs = [
            self.tc_lisa_param,
            self.longitude_lisa_param,
            self.latitude_lisa_param,
            self.polarization_lisa_param,
        ]


class Exponent(Log):
    """
    Applies an exponent transform to an `inputvar` parameter.

    This is the inverse of the log transform.

    Parameters
    ----------
    inputvar : str
        The name of the parameter to transform.
    outputvar : str
        The name of the transformed parameter.

    """

    name = "exponent"
    inverse = Log
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform
    jacobian = inverse.inverse_jacobian
    inverse_jacobian = inverse.jacobian

    def __init__(self, inputvar, outputvar):
        super().__init__(outputvar, inputvar)


class Logistic(Logit):
    r"""
    Applies a logistic transform from an `input` parameter to an `output`
    parameter. This is the inverse of the logit transform.

    Typically, the output of the logistic function has range :math:`\in [0,1)`.
    However, the `codomain` argument can be used to expand this to any
    finite real interval.

    Parameters
    ----------
    inputvar : str
        The name of the parameter to transform.
    outputvar : str
        The name of the transformed parameter.
    frange : tuple or distributions.bounds.Bounds, optional
        The range of the output parameter. Can be any finite
        interval. Default is (0., 1.).

    """

    name = "logistic"
    inverse = Logit
    transform = inverse.inverse_transform
    inverse_transform = inverse.transform
    jacobian = inverse.inverse_jacobian
    inverse_jacobian = inverse.jacobian

    def __init__(self, inputvar, outputvar, codomain=(0.0, 1.0)):
        super().__init__(outputvar, inputvar, domain=codomain)

    @property
    def bounds(self):
        """Returns the range of the output parameter."""
        return self._bounds

    @classmethod
    def from_config(cls, cp, section, outputs, skip_opts=None, additional_opts=None):
        """
        Initializes a Logistic transform from the given section.

        The section must specify an input and output variable name. The
        codomain of the output may be specified using `min-{output}`,
        `max-{output}`. Example:

        .. code-block:: ini

            [{section}-q]
            name = logistic
            inputvar = logitq
            outputvar = q
            min-q = 1
            max-q = 8

        Parameters
        ----------
        cp : pycbc.workflow.WorkflowConfigParser
            A parsed configuration file that contains the transform options.
        section : str
            Name of the section in the configuration file.
        outputs : str
            The names of the parameters that are output by this transformation,
            separated by `VARARGS_DELIM`. These must appear in the "tag" part
            of the section header.
        skip_opts : list, optional
            Do not read options in the given list.
        additional_opts : dict, optional
            Any additional arguments to pass to the class. If an option is
            provided that also exists in the config file, the value provided
            will be used instead of being read from the file.

        Returns
        -------
        cls
            An instance of the class.

        """
        # pull out the minimum, maximum values of the output variable
        outputvar = cp.get_opt_tag(section, "output", outputs)
        if skip_opts is None:
            skip_opts = []
        additional_opts = {} if additional_opts is None else additional_opts.copy()
        s = f"{section}-{outputs}"
        opt = f"min-{outputvar}"
        if cp.has_option(s, opt):
            a = cp.get_opt_tag(section, opt, outputs)
            skip_opts.append(opt)
        else:
            a = None
        opt = f"max-{outputvar}"
        if cp.has_option(s, opt):
            b = cp.get_opt_tag(section, opt, outputs)
            skip_opts.append(opt)
        else:
            b = None
        if (a is None and b is not None) or (b is None and a is not None):
            raise ValueError(
                f"if providing a min(max)-{outputvar}, "
                f"must also provide a max(min)-{outputvar}"
            )
        if a is not None:
            additional_opts.update({"codomain": (float(a), float(b))})
        return super().from_config(cp, section, outputs, skip_opts, additional_opts)


def _ms(v, *xs):
    return numpy.asarray(v, float) if any(numpy.ndim(x) > 0 for x in xs) else float(v)


def _in(m, ks):
    return (r := [m[k] for k in ks]), [numpy.asarray(v, float) for v in r]


def _out(tr, m, ks, vs, r, ok):
    d = {k: _ms(numpy.where(ok, v, numpy.nan), *r) for k, v in zip(ks, vs, strict=True)}
    return tr.format_output(m, d)


def _q(fn):
    def _w(*a, **kw):
        with numpy.errstate(invalid="ignore", divide="ignore", over="ignore"):
            return fn(*a, **kw)

    return _w


def _bind(tr, spec, n, kw):
    ps = [tuple(s.split("=")) for s in spec.split(",")]
    if bad := set(kw) - {k for k, _ in ps}:
        raise TypeError(f"Unexpected keyword(s): {sorted(bad)}")
    for (k, _), v in zip(ps, vals := [kw.get(k, d) for k, d in ps], strict=True):
        setattr(tr, k, v)
    tr._ki, tr._ko = tuple(vals[:n]), tuple(vals[n:])
    tr._inputs, tr._outputs = list(tr._ki), list(tr._ko)
    BaseTransform.__init__(tr)


_NEW = []


def _inv_cls(base, cname):
    rn = "".join(f"_{c}" if i and c.isupper() else c for i, c in enumerate(cname))

    class _I(base):
        name, inverse = rn.lower(), base
        transform, inverse_transform = base.inverse_transform, base.transform
        jacobian, inverse_jacobian = base.inverse_jacobian, base.jacobian

        def __init__(self, *a, **kw):
            super().__init__(*a, **kw)
            self._inputs, self._outputs = self._outputs, self._inputs
            BaseTransform.__init__(self)

    _I.__name__, _I.__qualname__, base.inverse = cname, cname, _I
    _NEW.extend((base, _I))
    return _I


class Mass1Mass2ToTau0Tau3(BaseTransform):
    """Converts ``(mass1, mass2)`` to PN chirp times ``(tau0, tau3)``."""

    name = "mass1_mass2_to_tau0_tau3"

    def __init__(self, f_lower=20.0, **kw):
        if (fl := float(f_lower)) <= 0.0:
            raise ValueError("f_lower must be positive")
        self.f_lower = fl
        sp = "mass1_param=mass1,mass2_param=mass2,tau0_param=tau0,tau3_param=tau3"
        _bind(self, sp, 2, kw)

    def _t03(self, a, b):
        c, fl = conversions, self.f_lower
        return c.tau0_from_mass1_mass2(a, b, fl), c.tau3_from_mass1_mass2(a, b, fl)

    @_q
    def transform(self, maps):
        r, (a, b) = _in(maps, self._ki)
        return _out(self, maps, self._ko, self._t03(a, b), r, (a > 0) & (b > 0))

    def _m_et(self, a, b):
        c, fl = conversions, self.f_lower
        mt, et = c.mtotal_from_tau0_tau3(a, b, fl), c.eta_from_tau0_tau3(a, b, fl)
        return mt, et, numpy.sqrt(numpy.maximum(0.0, 1.0 - 4.0 * et))

    @_q
    def inverse_transform(self, maps):
        r, (a, b) = _in(maps, self._ko)
        mt, et, s = self._m_et(a, b)
        ok, dm = (a > 0) & (b > 0) & (et > 0) & (et <= 0.25), 0.5 * mt * s
        return _out(self, maps, self._ki, (0.5 * mt + dm, 0.5 * mt - dm), r, ok)

    @_q
    def jacobian(self, maps):
        r, (a, b) = _in(maps, self._ki)
        t0, t3 = self._t03(a, b)
        j = ((a - b) * t0 * t3) / ((a + b) * a * b)
        return _ms(numpy.where((a > 0) & (b > 0), j, numpy.nan), *r)

    @_q
    def inverse_jacobian(self, maps):
        r, (a, b) = _in(maps, self._ko)
        mt, et, s = self._m_et(a, b)
        ok = (a > 0) & (b > 0) & (et > 0) & (et < 0.25)
        return _ms(numpy.where(ok, (mt * mt * et) / (a * b * s), numpy.nan), *r)


Tau0Tau3ToMass1Mass2 = _inv_cls(Mass1Mass2ToTau0Tau3, "Tau0Tau3ToMass1Mass2")


class PriorProbit(BaseTransform):
    """Maps a 1D prior-distributed parameter to a standard normal variable."""

    name, _var_is_input = "prior_probit", True

    def __init__(self, inputvar, outputvar, distribution=None, domain=(0.0, 1.0)):
        from pycbc import distributions as D

        v, o = (inputvar, outputvar) if self._var_is_input else (outputvar, inputvar)
        self._inputvar, self._outputvar = v, o
        d = D.Uniform(**{v: domain}) if distribution is None else distribution
        d = next((x for x in getattr(d, "distributions", (d,)) if v in x.params), None)
        if d is None or v not in d.params:
            raise ValueError(f"Parameter '{v}' not found in distribution")
        if len(d.params) > 1:
            a2k = dict(_mean=f"{v}_mean", _var=f"{v}_var", _semimins=f"semimin-{v}")
            a2k["_semimaxs"] = f"semimax-{v}"
            kw = {k: getattr(d, a)[v] for a, k in a2k.items() if hasattr(d, a)}
            kw |= {"dim": d.dim} if hasattr(d, "dim") else {}
            d = type(d)(**{v: d.bounds[v]}, **kw)
        self._D, self._dist, self._mid = D, d, float(d._cdfinv_param(v, 0.5))
        self._inputs, self._outputs = [v], [o]
        super().__init__()

    @_q
    def _x_to_z(self, xa):
        np, D, d, v = numpy, self._D, self._dist, self._inputvar
        a, b = (float(t) for t in d.bounds[v])
        ok = np.isfinite(xa) & (xa >= a) & (xa <= b)
        xs = np.where(ok, xa, a if np.isfinite(a) else 0.0)
        if isinstance(d, (D.Trapezoid, D.Gaussian)):
            u = d.cdf(v, xs)
        elif isinstance(d, (D.CosAngle, D.SinAngle)):
            f = np.sin if isinstance(d, D.CosAngle) else np.cos
            u = (f(xs) - f(a)) / (f(b) - f(a))
        elif isinstance(d, D.UniformLog10):
            u = np.log10(np.maximum(xs, 1e-300) / a) / np.log10(b / a)
        elif isinstance(d, D.UniformPowerLaw):
            u = (np.maximum(xs, 0.0) ** d.dim - a**d.dim) / (b**d.dim - a**d.dim)
        elif isinstance(d, D.Uniform):
            u = (xs - a) / (b - a)
        else:
            u, xv = np.full_like(xa, np.nan, float), np.atleast_1d(xa[ok])
            lo, hi = np.zeros_like(xv), np.ones_like(xv)
            for _ in range(52 if xv.size else 0):
                m = 0.5 * (lo + hi)
                lt = d._cdfinv_param(v, m) < xv
                lo, hi = np.where(lt, m, lo), np.where(lt, hi, m)
            u[ok] = 0.5 * (lo + hi)
        return np.where(ok, ndtri(np.clip(u, 1e-15, 1.0 - 1e-15)), np.nan)

    def _z_to_x(self, za):
        ok = numpy.isfinite(za) & (numpy.abs(za) <= 8.2)
        u = numpy.clip(ndtr(numpy.where(ok, za, 0.0)), 1e-15, 1.0 - 1e-15)
        return numpy.where(ok, self._dist._cdfinv_param(self._inputvar, u), numpy.nan)

    def _apply(self, maps, k0, k1, fn):
        v = maps[k0]
        return self.format_output(maps, {k1: _ms(fn(numpy.asarray(v, float)), v)})

    def transform(self, maps):
        return self._apply(maps, self._inputvar, self._outputvar, self._x_to_z)

    def inverse_transform(self, maps):
        return self._apply(maps, self._outputvar, self._inputvar, self._z_to_x)

    @_q
    def _jac(self, val, fwd):
        va, d, v = numpy.asarray(val, float), self._dist, self._inputvar
        xa, z = (va, self._x_to_z(va)) if fwd else (self._z_to_x(va), va)
        ok = numpy.isfinite(xa) & numpy.isfinite(z)
        lp = numpy.asarray(d.logpdf(**{v: numpy.where(ok, xa, self._mid)}), float)
        l2p = 0.5 * (numpy.where(ok, z, 0.0) ** 2 + numpy.log(2.0 * numpy.pi))
        ex = numpy.exp((1 if fwd else -1) * (lp + l2p))
        return _ms(numpy.where(ok, ex, numpy.nan), val)

    def jacobian(self, maps):
        return self._jac(maps[self._inputvar], True)

    def inverse_jacobian(self, maps):
        return self._jac(maps[self._outputvar], False)

    @classmethod
    def from_config(cls, cp, section, outputs, skip_opts=None, additional_opts=None):
        from pycbc import distributions as D

        g, vk = cp.get_opt_tag, "inputvar" if cls._var_is_input else "outputvar"
        d = {k: g(section, k, outputs) for k in cp.options(f"{section}-{outputs}")}
        v, skip, add = d[vk], list(skip_opts or []), dict(additional_opts or {})
        if (f"min-{v}" in d) != (f"max-{v}" in d):
            raise ValueError(f"Must provide both min-{v} and max-{v}")
        if f"min-{v}" in d:
            dom = (float(d[f"min-{v}"]), float(d[f"max-{v}"]))
            ex = {o: float(d[o]) for o in ("dim", f"{v}_mean", f"{v}_var") if o in d}
            skip += [f"min-{v}", f"max-{v}", "prior_type", *ex]
            dc = D.distribs[d.get("prior_type", "uniform")]
            add["distribution"] = dc(**{v: dom}, **ex)
        elif "distribution" not in add:
            ps = cp.get_subsections("prior")
            if not (sub := next((u for u in ps if v in u.split(VARARGS_DELIM)), None)):
                raise ValueError(f"No bounds or [prior-*] found for '{v}'")
            dc = D.distribs[g("prior", "name", sub)]
            add["distribution"] = dc.from_config(cp, "prior", sub)
        return super(PriorProbit, cls).from_config(cp, section, outputs, skip, add)


ProbitToPrior = _inv_cls(PriorProbit, "ProbitToPrior")
ProbitToPrior._var_is_input = False


class Mass1Mass2ToMchirpDelta(BaseTransform):
    """Converts ``(mass1, mass2)`` to ``(mchirp, delta)`` with optional q=1 mirror."""

    name = "mass1_mass2_to_mchirp_delta"

    def __init__(self, mirror=False, **kw):
        s = str(mirror).strip().lower()
        if s not in "1 true yes on 0 false no off".split():
            raise ValueError(f"Invalid mirror flag: {mirror!r}")
        self.mirror = s in ("1", "true", "yes", "on")
        sp = "mass1_param=mass1,mass2_param=mass2,mchirp_param=mchirp,delta_param=delta"
        _bind(self, sp, 2, kw)

    @_q
    def transform(self, maps):
        r, (a, b) = _in(maps, self._ki)
        vs = (conversions.mchirp_from_mass1_mass2(a, b), (a - b) / (a + b))
        return _out(self, maps, self._ko, vs, r, (a > 0) & (b > 0))

    def _mt(self, mc, de):
        df = numpy.abs(de) if self.mirror else de
        return (mc > 0) & (numpy.abs(de) < 1), df, mc * (0.25 * (1 - df * df)) ** -0.6

    @_q
    def inverse_transform(self, maps):
        r, (mc, de) = _in(maps, self._ko)
        ok, df, mt = self._mt(mc, de)
        ko = (0.5 * (1 + df) * mt, 0.5 * (1 - df) * mt)
        return _out(self, maps, self._ki, ko, r, ok)

    @_q
    def jacobian(self, maps):
        r, (a, b) = _in(maps, self._ki)
        mc = conversions.mchirp_from_mass1_mass2(a, b)
        j = numpy.where((a > 0) & (b > 0), -2.0 * mc / ((a + b) ** 2), numpy.nan)
        return _ms(j * (2.0 if self.mirror else 1.0), *r)

    @_q
    def inverse_jacobian(self, maps):
        r, (mc, de) = _in(maps, self._ko)
        ok, _, mt = self._mt(mc, de)
        ij = numpy.where(ok, -(mt * mt) / (2.0 * mc), numpy.nan)
        return _ms(ij * (0.5 if self.mirror else 1.0), *r)


MchirpDeltaToMass1Mass2 = _inv_cls(Mass1Mass2ToMchirpDelta, "MchirpDeltaToMass1Mass2")


class CartesianSpinToSphericalBall(BaseTransform):
    """Converts Cartesian spin ``(x, y, z)`` to isotropic ball ``(u_r, mu, phi)``."""

    name = "cartesian_spin_to_spherical_ball"

    def __init__(self, radial_mode="chi3", rmax=1.0, **kw):
        if radial_mode not in ("chi3", "linear", "tanh") or (rm := float(rmax)) <= 0.0:
            raise ValueError("Invalid radial_mode or non-positive rmax")
        self.radial_mode, self.rmax = radial_mode, rm
        sp = "x=spin1x,y=spin1y,z=spin1z,radial=spin1_u,"
        _bind(self, f"{sp}polar=spin1_costheta,azimuthal=spin1_phi", 3, kw)

    def _ok_inv(self, u, mu, phi):
        ok = (u >= 0.0) & (numpy.abs(mu) <= 1.0) & (phi >= 0.0) & (phi < 2.0 * numpy.pi)
        return ok if self.radial_mode == "tanh" else ok & (u <= 1.0)

    @_q
    def transform(self, maps):
        np, rm, md = numpy, self.rmax, self.radial_mode
        r, (x, y, z) = _in(maps, self._ki)
        chi = np.sqrt(x * x + y * y + z * z)
        ok, q = (chi < rm) if md == "tanh" else (chi <= rm), chi / rm
        ur = q**3 if md == "chi3" else (q if md == "linear" else np.arctanh(q))
        mu = np.where(chi > 0.0, np.clip(z / chi, -1.0, 1.0), 0.0)
        vs = (ur, mu, np.arctan2(y, x) % (2 * np.pi))
        return _out(self, maps, self._ko, vs, r, ok)

    @_q
    def inverse_transform(self, maps):
        np, rm, md = numpy, self.rmax, self.radial_mode
        r, (u, mu, phi) = _in(maps, self._ko)
        ok, up = self._ok_inv(u, mu, phi), np.maximum(u, 0.0)
        c = np.cbrt(up) if md == "chi3" else (up if md == "linear" else np.tanh(up))
        chi, st = rm * c, np.sqrt(np.maximum(0.0, 1.0 - mu * mu))
        vs = (chi * st * np.cos(phi), chi * st * np.sin(phi), chi * mu)
        return _out(self, maps, self._ki, vs, r, ok)

    @_q
    def jacobian(self, maps):
        np, rm, md = numpy, self.rmax, self.radial_mode
        r, (x, y, z) = _in(maps, self._ki)
        c2 = x * x + y * y + z * z
        ok = (c2 < rm * rm) if md == "tanh" else (c2 <= rm * rm)
        den = rm * c2 * (1.0 if md == "linear" else (1.0 - c2 / (rm * rm)))
        j = (-3.0 / rm**3) if md == "chi3" else np.where(c2 == 0.0, -np.inf, -1.0 / den)
        return _ms(np.where(ok, j, numpy.nan), *r)

    @_q
    def inverse_jacobian(self, maps):
        np, rm, md = numpy, self.rmax, self.radial_mode
        r, (u, mu, phi) = _in(maps, self._ko)
        f = 1 / 3 if md == "chi3" else (u * u if md == "linear" else np.tanh(u) ** 2)
        ij = -(rm**3) * (f / np.cosh(u) ** 2 if md == "tanh" else f)
        return _ms(np.where(self._ok_inv(u, mu, phi), ij, numpy.nan), *r)


SphericalBallToCartesianSpin = _inv_cls(
    CartesianSpinToSphericalBall, "SphericalBallToCartesianSpin"
)


class SphericalSpinToAlignedLogMag(BaseTransform):
    """Converts spherical spin ``(a, polar)`` to ``(z, t)`` with ``t ~ U(0, 1)``."""

    name = "spherical_spin_to_aligned_log_mag"

    def __init__(self, rmax=1.0, **kw):
        if (rm := float(rmax)) <= 0.0:
            raise ValueError("Non-positive rmax")
        self.rmax = rm
        _bind(self, "a=spin1_a,polar=spin1_polar,z=spin1_z,t=spin1_t", 2, kw)
        self.bounds = {self._ko[0]: (-rm, rm), self._ko[1]: (0.0, 1.0)}
        self.independent_uniform_bounds = {self._ko[1]: (0.0, 1.0)}

    @_q
    def transform(self, maps):
        np, rm = numpy, self.rmax
        r, (a, polar) = _in(maps, self._ki)
        ok = (a > 0.0) & (a <= rm) & (polar >= 0.0) & (polar <= np.pi)
        z = a * np.cos(polar)
        az = np.abs(z)
        t = np.where(
            (az > 0.0) & (az < rm),
            np.clip(
                np.log(np.maximum(a, az) / np.maximum(az, 1e-300))
                / np.log(rm / np.maximum(az, 1e-300)),
                0.0,
                1.0,
            ),
            np.where(az == 0.0, 1.0, 0.0),
        )
        return _out(self, maps, self._ko, (z, t), r, ok)

    @_q
    def inverse_transform(self, maps):
        np, rm = numpy, self.rmax
        r, (z, t) = _in(maps, self._ko)
        az = np.abs(z)
        ok = (az > 0.0) & (az < rm) & (t > 0.0) & (t <= 1.0)
        az_s = np.maximum(az, 1e-300)
        a = rm * (az_s / rm) ** (1.0 - np.clip(t, 0.0, 1.0))
        polar = np.arccos(np.clip(z / np.maximum(a, 1e-300), -1.0, 1.0))
        return _out(self, maps, self._ki, (a, polar), r, ok)

    @_q
    def jacobian(self, maps):
        np, rm = numpy, self.rmax
        r, (a, polar) = _in(maps, self._ki)
        z = a * np.cos(polar)
        az = np.abs(z)
        ok = (
            (a > 0.0)
            & (a <= rm)
            & (polar > 0.0)
            & (polar < np.pi)
            & (az > 0.0)
            & (az < rm)
        )
        j = np.sin(polar) / np.log(rm / np.maximum(az, 1e-300))
        return _ms(np.where(ok, j, numpy.nan), *r)

    @_q
    def inverse_jacobian(self, maps):
        np, rm = numpy, self.rmax
        r, (z, t) = _in(maps, self._ko)
        az = np.abs(z)
        ok = (az > 0.0) & (az < rm) & (t > 0.0) & (t <= 1.0)
        az_s = np.maximum(az, 1e-300)
        a = rm * (az_s / rm) ** (1.0 - np.clip(t, 0.0, 1.0))
        sp = np.sqrt(np.maximum(0.0, 1.0 - (z / np.maximum(a, 1e-300)) ** 2))
        ok = ok & (sp > 1e-15)
        ij = np.log(rm / az_s) / np.maximum(sp, 1e-300)
        return _ms(np.where(ok, ij, numpy.nan), *r)


AlignedLogMagToSphericalSpin = _inv_cls(
    SphericalSpinToAlignedLogMag, "AlignedLogMagToSphericalSpin"
)


# set the inverse of the forward transforms to the inverse transforms
MchirpQToMass1Mass2.inverse = Mass1Mass2ToMchirpQ
ChirpDistanceToDistance.inverse = DistanceToChirpDistance
SphericalToCartesian.inverse = CartesianToSpherical
SphericalSpin1ToCartesianSpin1.inverse = CartesianSpin1ToSphericalSpin1
SphericalSpin2ToCartesianSpin2.inverse = CartesianSpin2ToSphericalSpin2
AlignedMassSpinToCartesianSpin.inverse = CartesianSpinToAlignedMassSpin
PrecessionMassSpinToCartesianSpin.inverse = CartesianSpinToPrecessionMassSpin
ChiPToCartesianSpin.inverse = CartesianSpinToChiP
Log.inverse = Exponent
Logit.inverse = Logistic
GEOToSSB.inverse = SSBToGEO
LISAToSSB.inverse = SSBToLISA
LISAToGEO.inverse = GEOToLISA


#
# =============================================================================
#
#                      Collections of transforms
#
# =============================================================================
#

# dictionary of all transforms
transforms = {
    CustomTransform.name: CustomTransform,
    CustomTransformMultiOutputs.name: CustomTransformMultiOutputs,
    MchirpQToMass1Mass2.name: MchirpQToMass1Mass2,
    Mass1Mass2ToMchirpQ.name: Mass1Mass2ToMchirpQ,
    MchirpEtaToMass1Mass2.name: MchirpEtaToMass1Mass2,
    Mass1Mass2ToMchirpEta.name: Mass1Mass2ToMchirpEta,
    ChirpDistanceToDistance.name: ChirpDistanceToDistance,
    DistanceToChirpDistance.name: DistanceToChirpDistance,
    SphericalToCartesian.name: SphericalToCartesian,
    CartesianToSpherical.name: CartesianToSpherical,
    SphericalSpin1ToCartesianSpin1.name: SphericalSpin1ToCartesianSpin1,
    CartesianSpin1ToSphericalSpin1.name: CartesianSpin1ToSphericalSpin1,
    SphericalSpin2ToCartesianSpin2.name: SphericalSpin2ToCartesianSpin2,
    CartesianSpin2ToSphericalSpin2.name: CartesianSpin2ToSphericalSpin2,
    DistanceToRedshift.name: DistanceToRedshift,
    AlignedMassSpinToCartesianSpin.name: AlignedMassSpinToCartesianSpin,
    CartesianSpinToAlignedMassSpin.name: CartesianSpinToAlignedMassSpin,
    PrecessionMassSpinToCartesianSpin.name: PrecessionMassSpinToCartesianSpin,
    CartesianSpinToPrecessionMassSpin.name: CartesianSpinToPrecessionMassSpin,
    ChiPToCartesianSpin.name: ChiPToCartesianSpin,
    CartesianSpinToChiP.name: CartesianSpinToChiP,
    Log.name: Log,
    Exponent.name: Exponent,
    Logit.name: Logit,
    Logistic.name: Logistic,
    LambdaFromTOVFile.name: LambdaFromTOVFile,
    LambdaFromMultipleTOVFiles.name: LambdaFromMultipleTOVFiles,
    AlignTotalSpin.name: AlignTotalSpin,
    GEOToSSB.name: GEOToSSB,
    SSBToGEO.name: SSBToGEO,
    LISAToSSB.name: LISAToSSB,
    SSBToLISA.name: SSBToLISA,
    LISAToGEO.name: LISAToGEO,
    GEOToLISA.name: GEOToLISA,
}
for _t in _NEW:
    transforms[_t.name] = _t

# standard CBC transforms: these are transforms that do not require input
# arguments; they are typically used in CBC parameter estimation to transform
# to coordinates understood by the waveform generator
common_cbc_forward_transforms = [
    MchirpQToMass1Mass2(),
    DistanceToRedshift(),
    SphericalToCartesian(
        parameters.spin1x,
        parameters.spin1y,
        parameters.spin1z,
        parameters.spin1_a,
        parameters.spin1_azimuthal,
        parameters.spin1_polar,
    ),
    SphericalToCartesian(
        parameters.spin2x,
        parameters.spin2y,
        parameters.spin2z,
        parameters.spin2_a,
        parameters.spin2_azimuthal,
        parameters.spin2_polar,
    ),
    AlignedMassSpinToCartesianSpin(),
    PrecessionMassSpinToCartesianSpin(),
    ChiPToCartesianSpin(),
    ChirpDistanceToDistance(),
    GEOToSSB(),
    LISAToSSB(),
    LISAToGEO(),
]
common_cbc_inverse_transforms = [
    _t.inverse()
    for _t in common_cbc_forward_transforms
    if not (_t.inverse is None or _t.name == "spherical_to_cartesian")
]
common_cbc_inverse_transforms.extend(
    [
        CartesianToSpherical(
            parameters.spin1x,
            parameters.spin1y,
            parameters.spin1z,
            parameters.spin1_a,
            parameters.spin1_azimuthal,
            parameters.spin1_polar,
        ),
        CartesianToSpherical(
            parameters.spin2x,
            parameters.spin2y,
            parameters.spin2z,
            parameters.spin2_a,
            parameters.spin2_azimuthal,
            parameters.spin2_polar,
        ),
    ]
)

common_cbc_transforms = common_cbc_forward_transforms + common_cbc_inverse_transforms


def get_common_cbc_transforms(requested_params, variable_args, valid_params=None):
    """
    Determines if any additional parameters from the InferenceFile are
    needed to get derived parameters that user has asked for.

    First it will try to add any base parameters that are required to calculate
    the derived parameters. Then it will add any sampling parameters that are
    required to calculate the base parameters needed.

    Parameters
    ----------
    requested_params : list
        List of parameters that user wants.
    variable_args : list
        List of parameters that InferenceFile has.
    valid_params : list
        List of parameters that can be accepted.

    Returns
    -------
    requested_params : list
        Updated list of parameters that user wants.
    all_c : list
        List of BaseTransforms to apply.

    """
    variable_args = (
        set(variable_args) if not isinstance(variable_args, set) else variable_args
    )

    # try to parse any equations by putting all strings together
    # this will get some garbage but ensures all alphanumeric/underscored
    # parameter names are added
    new_params = []
    for opt in requested_params:
        s = ""
        for ch in opt:
            s += ch if ch.isalnum() or ch == "_" else " "
        new_params += s.split(" ")
    requested_params = set(list(requested_params) + list(new_params))

    # can pass a list of valid parameters to remove garbage from parsing above
    if valid_params:
        valid_params = set(valid_params)
        requested_params = requested_params.intersection(valid_params)

    # find all the transforms for the requested derived parameters
    # calculated from base parameters
    from_base_c = []
    for converter in common_cbc_inverse_transforms:
        if converter.outputs.issubset(variable_args) or converter.outputs.isdisjoint(
            requested_params
        ):
            continue
        intersect = converter.outputs.intersection(requested_params)
        if (
            not intersect
            or intersect.issubset(converter.inputs)
            or intersect.issubset(variable_args)
        ):
            continue
        requested_params.update(converter.inputs)
        from_base_c.append(converter)

    # find all the tranforms for the required base parameters
    # calculated from sampling parameters
    to_base_c = []
    for converter in common_cbc_forward_transforms:
        if (
            converter.inputs.issubset(variable_args)
            and len(converter.outputs.intersection(requested_params)) > 0
        ):
            requested_params.update(converter.inputs)
            to_base_c.append(converter)
            variable_args.update(converter.outputs)

    # get list of transforms that converts sampling parameters to the base
    # parameters and then converts base parameters to the derived parameters
    all_c = to_base_c + from_base_c

    return list(requested_params), all_c


def apply_transforms(samples, transforms, inverse=False):
    """
    Applies a list of BaseTransform instances on a mapping object.

    Parameters
    ----------
    samples : {FieldArray, dict}
        Mapping object to apply transforms to.
    transforms : list
        List of BaseTransform instances to apply. Nested transforms are assumed
        to be in order for forward transforms.
    inverse : bool, optional
        Apply inverse transforms. In this case transforms will be applied in
        the opposite order. Default is False.

    Returns
    -------
    samples : {FieldArray, dict}
        Mapping object with transforms applied. Same type as input.

    """
    if inverse:
        transforms = transforms[::-1]
    for t in transforms:
        try:
            samples = t.inverse_transform(samples) if inverse else t.transform(samples)
        except NotImplementedError:
            continue
    return samples


def compute_jacobian(samples, transforms, inverse=False):
    """
    Computes the jacobian of the list of transforms at the given sample
    points.

    Parameters
    ----------
    samples : {FieldArray, dict}
        Mapping object specifying points at which to compute jacobians.
    transforms : list
        List of BaseTransform instances to apply. Nested transforms are assumed
        to be in order for forward transforms.
    inverse : bool, optional
        Compute inverse jacobians. Default is False.

    Returns
    -------
    float :
        The product of the jacobians of all fo the transforms.

    """
    j = 1.0
    if inverse:
        for t in transforms:
            j *= t.inverse_jacobian(samples)
    else:
        for t in transforms:
            j *= t.jacobian(samples)
    return j


def order_transforms(transforms):
    """
    Orders transforms to ensure proper chaining.

    For example, if `transforms = [B, A, C]`, and `A` produces outputs needed
    by `B`, the transforms will be re-rorderd to `[A, B, C]`.

    Parameters
    ----------
    transforms : list
        List of transform instances to order.

    Outputs
    -------
    list :
        List of transformed ordered such that forward transforms can be carried
        out without error.

    """
    # get a set of all inputs and all outputs
    outputs = set().union(*[set(t.outputs) - set(t.inputs) for t in transforms])
    out = []
    remaining = list(transforms)
    while remaining:
        # pull out transforms that have no inputs in the set of outputs
        leftover = []
        for t in remaining:
            if t.inputs.isdisjoint(outputs):
                out.append(t)
                outputs -= t.outputs
            else:
                leftover.append(t)
        remaining = leftover
    return out


def read_transforms_from_config(cp, section="transforms"):
    """
    Returns a list of PyCBC transform instances for a section in the
    given configuration file.

    If the transforms are nested (i.e., the output of one transform is the
    input of another), the returned list will be sorted by the order of the
    nests.

    Parameters
    ----------
    cp : WorflowConfigParser
        An open config file to read.
    section : {"transforms", string}
        Prefix on section names from which to retrieve the transforms.

    Returns
    -------
    list
        A list of the parsed transforms.

    """
    trans = []
    for subsection in cp.get_subsections(section):
        name = cp.get_opt_tag(section, "name", subsection)
        t = transforms[name].from_config(cp, section, subsection)
        trans.append(t)
    return order_transforms(trans)
