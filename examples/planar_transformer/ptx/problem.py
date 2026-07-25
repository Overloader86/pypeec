"""
Module for creating the PyPEEC problem of a planar transformer.

The commutation loop is described in the following way:
    - the copper (winding, termination, and pads) is solved with the PEEC method
    - the switching stage is a lumped element connected to the switch pad
    - the loop capacitors are lumped elements connected to the capacitor pads

PyPEEC is not featuring capacitive effects (no dielectric domains).
The capacitors are therefore inserted as lumped impedances:
    - a capacitor pad is a voltage source with a zero value
    - the internal impedance of the source is the capacitor impedance
    - the impedance is evaluated for each harmonic: Z = ESR + j*(w*ESL - 1/(w*C))

With this approach, the loop is closed through the capacitors:
    - the current sharing between parallel capacitors is solved by the PEEC method
    - the capacitor losses are obtained from the extracted terminal currents
    - the capacitor impedance is influencing the current distribution in the copper

The excitations are applied in the following way:
    - the driven winding is excited with a voltage source (the switch resistance is the internal impedance)
    - the loaded windings are excited with current sources (the load current is imposed)
"""

__license__ = "Mozilla Public License Version 2.0"

import numpy as np

from ptx import geometry as ptx_geometry
from ptx import operating as ptx_operating


def _get_capacitor_impedance(freq, capacitor):
    """
    Get the impedance of a single loop capacitor for a given frequency.
    """

    # extract the data
    c = capacitor["c"]
    esr = capacitor["esr"]
    esl = capacitor["esl"]

    # angular frequency
    w = 2 * np.pi * freq

    # series connection of the resistance, inductance, and capacitance
    return esr + 1j * (w * esl - 1 / (w * c))


def get_material_group(spec):
    """
    Get the grouping of the domains into materials.

    All the copper domains are sharing the same material parameters.
    Nevertheless, several materials are defined for the copper:
        - the solver is extracting the losses for each material
        - this grouping is providing the loss breakdown without any extra cost
        - the winding, termination, and component losses are separated
    """

    # get the domain names
    domain_def = ptx_geometry.get_domain_def(spec)

    # group the copper domains (one material per physical function)
    group_electric = {}
    for tag in spec["winding"]:
        group_electric["%s_winding" % tag] = domain_def["winding"][tag]
        group_electric["%s_termination" % tag] = domain_def["termination"][tag]
        group_electric["%s_pad" % tag] = domain_def["switch"][tag] + domain_def["capacitor"][tag]

    # group the core domains (legs and plates are separated)
    group_magnetic = {tag: [tag] for tag in domain_def["core"]}

    return group_electric, group_magnetic


def _get_material_def(spec):
    """
    Get the definition of the materials (copper domains and core domains).
    """

    # get the material groups
    (group_electric, group_magnetic) = get_material_group(spec)

    # assemble the material definition
    material_def = {}
    for tag, domain_list in group_electric.items():
        material_def[tag] = {
            "domain_list": domain_list,
            "material_type": "electric",
            "orientation_type": "isotropic",
            "var_type": "lumped",
        }
    for tag, domain_list in group_magnetic.items():
        material_def[tag] = {
            "domain_list": domain_list,
            "material_type": "magnetic",
            "orientation_type": "isotropic",
            "var_type": "lumped",
        }

    return material_def


def _get_source_def(spec):
    """
    Get the definition of the sources (switch pads and capacitor pads).
    """

    # extract the data
    tag_drive = spec["operating"]["drive"]

    # get the domain names
    domain_def = ptx_geometry.get_domain_def(spec)

    # create the sources
    source_def = {}
    for tag in spec["winding"]:
        # the driven winding is excited with a voltage source
        if tag == tag_drive:
            source_type = "voltage"
        else:
            source_type = "current"

        # the switch pad is the excitation of the winding
        source_def["%s_switch" % tag] = {
            "domain_list": domain_def["switch"][tag],
            "source_type": source_type,
            "var_type": "lumped",
        }

        # the capacitor pads are closing the commutation loop
        for domain in domain_def["capacitor"][tag]:
            source_def[domain] = {
                "domain_list": [domain],
                "source_type": "voltage",
                "var_type": "lumped",
            }

    return source_def


def _get_material_val(spec):
    """
    Get the values of the material parameters.

    The core losses are described with a complex permeability (linear model).
    This model is only used for the PEEC solution (the core losses are
    extracted afterwards with a Steinmetz model).
    """

    # extract the data
    rho_cu = spec["pcb"]["rho_cu"]
    mu_r = spec["core"]["mu_r"]
    tan_delta = spec["core"]["tan_delta"]

    # get the material groups
    (group_electric, group_magnetic) = get_material_group(spec)

    # a vanishing loss tangent is making the equation system singular
    if tan_delta <= 0.0:
        raise ValueError("the core loss tangent should be positive")

    # assemble the material values
    material_val = {}
    for tag in group_electric:
        material_val[tag] = {"rho_re": rho_cu, "rho_im": 0.0}
    for tag in group_magnetic:
        material_val[tag] = {"chi_re": mu_r - 1.0, "chi_im": tan_delta * mu_r}

    return material_val


def _get_source_val(spec, harmonic):
    """
    Get the values of the sources for a given harmonic.
    """

    # extract the data
    tag_drive = spec["operating"]["drive"]
    freq = harmonic["freq"]
    v_drive = harmonic["v_drive"]
    i_load = harmonic["i_load"]

    # get the domain names
    domain_def = ptx_geometry.get_domain_def(spec)

    # create the source values
    source_val = {}
    for tag in spec["winding"]:
        # the switch pad is either a voltage or a current excitation
        if tag == tag_drive:
            source_val["%s_switch" % tag] = {
                "V_re": float(np.real(v_drive)),
                "V_im": float(np.imag(v_drive)),
                "Z_re": spec["switch"][tag]["r_on"],
                "Z_im": 0.0,
            }
        else:
            source_val["%s_switch" % tag] = {
                "I_re": float(np.real(i_load)),
                "I_im": float(np.imag(i_load)),
                "Y_re": 0.0,
                "Y_im": 0.0,
            }

        # the capacitor pads are lumped impedances connected to the reference
        z_cap = _get_capacitor_impedance(freq, spec["capacitor"][tag])
        for domain in domain_def["capacitor"][tag]:
            source_val[domain] = {
                "V_re": 0.0,
                "V_im": 0.0,
                "Z_re": float(np.real(z_cap)),
                "Z_im": float(np.imag(z_cap)),
            }

    return source_val


def get_problem(spec):
    """
    Create the PyPEEC problem data (materials, sources, and harmonic sweeps).
    """

    # get the harmonic content of the excitation
    harmonic_list = ptx_operating.get_harmonic(spec)

    # get the material values (identical for all the harmonics)
    material_val = _get_material_val(spec)

    # create one sweep per harmonic (the solutions are chained for the initial guess)
    sweep_solver = {}
    tag_prev = None
    for harmonic in harmonic_list:
        tag = harmonic["tag"]
        sweep_solver[tag] = {
            "init": tag_prev,
            "param": {
                "freq": harmonic["freq"],
                "material_val": material_val,
                "source_val": _get_source_val(spec, harmonic),
            },
        }
        tag_prev = tag

    # assemble the problem data
    data_problem = {
        "material_def": _get_material_def(spec),
        "source_def": _get_source_def(spec),
        "sweep_solver": sweep_solver,
    }

    return data_problem
