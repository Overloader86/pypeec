"""
Module for parsing and resolving the design specification.

The specification describes a planar PCB-integrated transformer:
    - the X/Y/Z envelope available for the complete component
    - the planar core (footprint, center leg, plates, and material)
    - the PCB stack-up (number of copper layers and thicknesses)
    - the windings (turns, layer assignment, and clearances)
    - the terminations (routing towards the switches and the capacitors)
    - the loop components (capacitors and switches)
    - the converter operating point

The resolution of the specification is doing the following:
    - fill the optional fields with the default values
    - quantize the vertical dimensions with the voxel size
    - split the height budget between the PCB and the core plates
    - check the consistency of the specification

The vertical dimensions are quantized because the voxel structure is
using a uniform grid (the layer thicknesses are multiples of the voxel size).
"""

__license__ = "Mozilla Public License Version 2.0"

import copy


class SpecError(RuntimeError):
    """
    Exception raised for inconsistent design specifications.

    This exception is used for the specifications that cannot be built.
    Such designs are infeasible and are discarded during a design sweep.
    """


def _get_quantize(value, delta, name, n_min=1):
    """
    Quantize a dimension with the voxel size (round to the nearest voxel count).
    """

    n_voxel = round(value / delta)
    if n_voxel < n_min:
        raise SpecError("dimension is too small for the voxel size: %s = %.3e (dz = %.3e)" % (name, value, delta))

    return n_voxel, n_voxel * delta


def _check_resolution(value, delta, name):
    """
    Check that an in-plane dimension is resolved by the voxel structure.

    An unresolved clearance is shorting the adjacent traces during the voxelization.
    Such a short circuit is silently leading to a completely wrong solution.
    """

    if value < (1.5 * delta * (1 - 1e-9)):
        raise SpecError("dimension is not resolved by the voxel structure: %s = %.3e (voxel = %.3e)" % (name, value, delta))


def _get_default(data, key, value):
    """
    Get a value from a dict (fall back on a default value for missing/null entries).
    """

    if data.get(key) is None:
        return value

    return data[key]


def _get_stack(spec):
    """
    Split the height budget between the PCB stack-up and the core plates.

    The height budget is used in the following way:
        - the bottom core plate (E-core base)
        - the vertical clearance between the core and the copper
        - the PCB stack-up (copper layers and dielectric layers)
        - the vertical clearance between the copper and the core
        - the top core plate (I-core plate)

    The core plate thickness is the remaining height budget.
    Adding copper layers is therefore reducing the core plate thickness.
    """

    # extract the data
    dz = spec["mesh"]["dz"]
    lz = spec["envelope"]["lz"]
    n_cu = spec["pcb"]["n_cu"]
    t_cu = spec["pcb"]["t_cu"]
    t_die = spec["pcb"]["t_die"]
    gap_z = spec["core"]["gap_z"]

    # quantize the vertical dimensions with the voxel size
    (n_vox_cu, t_cu) = _get_quantize(t_cu, dz, "t_cu")
    (n_vox_die, t_die) = _get_quantize(t_die, dz, "t_die")
    (n_vox_gap, gap_z) = _get_quantize(gap_z, dz, "gap_z")

    # thickness of the PCB stack-up
    n_vox_pcb = n_cu * n_vox_cu + (n_cu - 1) * n_vox_die
    t_pcb = n_vox_pcb * dz

    # the remaining height budget is split between the two core plates
    n_vox_plate = (round(lz / dz) - n_vox_pcb - 2 * n_vox_gap) // 2
    if n_vox_plate < 1:
        raise SpecError("height budget is exhausted: the core plates are vanishing (lz = %.3e / t_pcb = %.3e)" % (lz, t_pcb))

    # total height of the component (after quantization)
    t_plate = n_vox_plate * dz
    lz_used = 2 * t_plate + 2 * gap_z + t_pcb

    # assign the resolved stack-up
    spec["stack"] = {
        "n_vox_cu": n_vox_cu,
        "n_vox_die": n_vox_die,
        "n_vox_gap": n_vox_gap,
        "n_vox_plate": n_vox_plate,
        "t_cu": t_cu,
        "t_die": t_die,
        "gap_z": gap_z,
        "t_plate": t_plate,
        "t_pcb": t_pcb,
        "lz_used": lz_used,
    }

    return spec


def _get_winding(spec):
    """
    Check and resolve the layer assignment of the windings.

    The windings are using an even number of layers (except for single-layer windings).
    With an even number of layers, the buried (inner) terminals are always paired with vias.
    Therefore, the external terminals of the windings are located at the outer radius.
    """

    # extract the data
    n_cu = spec["pcb"]["n_cu"]

    # check the layer assignment
    layer_all = []
    for tag, winding in spec["winding"].items():
        # extract the data
        layer_list = winding["layer"]
        n_turn = winding["n_turn"]

        # check the layer indices
        for layer in layer_list:
            if not (0 <= layer < n_cu):
                raise SpecError("invalid layer index for the winding: %s (layer = %d)" % (tag, layer))

        # check the number of layers
        if (len(layer_list) % 2 != 0) and (len(layer_list) != 1):
            raise SpecError("winding should use a single layer or an even number of layers: %s" % tag)

        # check the number of turns
        if n_turn < 1:
            raise SpecError("winding should have at least one turn: %s" % tag)

        # collect the used layers
        layer_all += layer_list

    # check that the layers are not shared between the windings
    if len(layer_all) != len(set(layer_all)):
        raise SpecError("the windings cannot share copper layers")

    return spec


def _get_core(spec):
    """
    Resolve the core geometry (outer legs and flux cross-sections).

    The outer legs are sized such that the flux density is balanced:
        - the center leg is carrying the total flux
        - the two outer legs are carrying half of the flux each
    """

    # extract the data
    a_c = spec["core"]["a_c"]
    b_c = spec["core"]["b_c"]
    lx_core = spec["core"]["lx_core"]
    ly_core = spec["core"]["ly_core"]
    w_out = spec["core"]["w_out"]

    # check the core footprint
    if lx_core > spec["envelope"]["lx"]:
        raise SpecError("the core footprint is exceeding the envelope (x-direction)")
    if ly_core > spec["envelope"]["ly"]:
        raise SpecError("the core footprint is exceeding the envelope (y-direction)")

    # cross-section of the center leg
    a_core_center = a_c * b_c

    # size the outer legs for a balanced flux density
    if w_out is None:
        w_out = a_core_center / (2 * ly_core)

    # cross-section of the outer legs (two legs spanning the core footprint)
    a_core_outer = 2 * w_out * ly_core

    # cross-section of the plates (flux is splitting in two halves)
    a_core_plate = 2 * b_c * spec["stack"]["t_plate"]

    # the outer legs should be resolved by the voxel structure
    _check_resolution(w_out, max(spec["mesh"]["dx"], spec["mesh"]["dy"]), "w_out")

    # assign the resolved core geometry
    spec["core"]["w_out"] = w_out
    spec["core"]["a_core_center"] = a_core_center
    spec["core"]["a_core_outer"] = a_core_outer
    spec["core"]["a_core_plate"] = a_core_plate

    # check the core geometry
    if (a_c >= lx_core) or (b_c >= ly_core):
        raise SpecError("the center leg is larger than the core footprint")
    if (2 * w_out + a_c) >= lx_core:
        raise SpecError("the outer legs are leaving no winding window (x-direction)")

    return spec


def get_spec(data_spec):
    """
    Parse a design specification and resolve the derived quantities.

    The input specification is not modified (a resolved copy is returned).
    A "SpecError" is raised for the designs that cannot be built.
    """

    # do not alter the input data
    spec = copy.deepcopy(data_spec)

    # fill the optional fields with the default values
    spec["core"]["w_out"] = _get_default(spec["core"], "w_out", None)
    spec["core"]["b_sat"] = _get_default(spec["core"], "b_sat", None)
    spec["termination"]["pad_diameter"] = _get_default(spec["termination"], "pad_diameter", 4.0 * spec["pcb"]["via_diameter"])
    spec["operating"]["n_harmonic"] = _get_default(spec["operating"], "n_harmonic", 1)
    spec["operating"]["drive"] = _get_default(spec["operating"], "drive", next(iter(spec["winding"])))

    # the driven winding is excited with a voltage source (the others with current sources)
    if spec["operating"]["drive"] not in spec["winding"]:
        raise SpecError("the driven winding is not defined: %s" % spec["operating"]["drive"])

    # the clearances between the traces should be resolved by the voxel structure
    #   - an unresolved clearance is shorting the adjacent turns
    #   - a shorted winding leads to a completely wrong solution
    d_xy = max(spec["mesh"]["dx"], spec["mesh"]["dy"])
    _check_resolution(spec["pcb"]["gap_trace"], d_xy, "gap_trace")
    _check_resolution(spec["core"]["gap_xy"], d_xy, "gap_xy")

    # resolve the specification
    spec = _get_stack(spec)
    spec = _get_winding(spec)
    spec = _get_core(spec)

    return spec
