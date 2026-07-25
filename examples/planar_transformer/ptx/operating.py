"""
Module for describing the converter operating point.

The transformer is excited with a three-level square wave voltage:
    - the primary is driven by the switching stage (voltage excitation)
    - the secondary is loaded by the rectifier stage (current excitation)

The following conventions are used:
    - the duty cycle is the fraction of the half-period with an applied voltage
    - a unity duty cycle corresponds to a pure square wave voltage
    - only the odd harmonics are non-zero (half-wave symmetry)
    - the phasors are peak values (consistent with the PyPEEC convention)

The voltage excitation is important for the accuracy of the core losses:
    - the core flux is imposed by the applied volt-seconds
    - the magnetizing current is a result of the field simulation
    - the flux is therefore not depending on an analytical inductance estimate

The secondary current is assumed to be a square wave in phase with the voltage.
This is representative for a converter with a rectified and filtered output.
"""

__license__ = "Mozilla Public License Version 2.0"

import numpy as np


def _get_harmonic_coefficient(h, duty):
    """
    Get the Fourier coefficient (peak value) of a three-level square wave.

    The waveform has a unity amplitude and half-wave symmetry.
    """

    return (4 / (h * np.pi)) * np.sin(h * np.pi * duty / 2)


def get_harmonic(spec):
    """
    Get the harmonic content of the excitation.

    A list of dicts is returned with the frequency and the excitation phasors.
    """

    # extract the data
    freq = spec["operating"]["freq"]
    duty = spec["operating"]["duty"]
    v_in = spec["operating"]["v_in"]
    i_out = spec["operating"]["i_out"]
    n_harmonic = spec["operating"]["n_harmonic"]

    # only the odd harmonics are non-zero (half-wave symmetry)
    harmonic_list = []
    for h in range(1, 2 * n_harmonic, 2):
        # get the Fourier coefficient of the waveform
        coeff = _get_harmonic_coefficient(h, duty)

        # discard the vanishing harmonics
        if abs(coeff) < 1e-12:
            continue

        # the secondary current is opposing the primary magnetomotive force
        harmonic_list.append(
            {
                "tag": "h_%d" % h,
                "h": h,
                "freq": h * freq,
                "v_drive": coeff * v_in,
                "i_load": -coeff * i_out,
            }
        )

    return harmonic_list


def get_flux_target(spec, layout):
    """
    Get the peak flux and flux density imposed by the applied volt-seconds.

    These values are analytical estimates used for reporting and for
    checking the field simulation (the simulation is the reference).
    """

    # extract the data
    freq = spec["operating"]["freq"]
    duty = spec["operating"]["duty"]
    v_in = spec["operating"]["v_in"]
    a_core = spec["core"]["a_core_center"]
    tag_drive = spec["operating"]["drive"]
    n_turn = layout["winding_def"][tag_drive]["n_turn_total"]

    # peak flux imposed by the applied volt-seconds
    phi_pk = (v_in * duty) / (4 * freq * n_turn)

    # peak flux density in the center leg
    b_pk = phi_pk / a_core

    return phi_pk, b_pk


def get_turn_ratio(spec, layout):
    """
    Get the turn ratio between the driven winding and the loaded windings.
    """

    # extract the data
    tag_drive = spec["operating"]["drive"]
    n_drive = layout["winding_def"][tag_drive]["n_turn_total"]

    # get the ratio for the loaded windings
    ratio = {}
    for tag, winding in layout["winding_def"].items():
        if tag != tag_drive:
            ratio[tag] = n_drive / winding["n_turn_total"]

    return ratio
