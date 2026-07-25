"""
Module for evaluating a single design point.

The complete workflow is executed for a design specification:
    - resolve the specification and derive the layout
    - create and mesh the voxel geometry
    - create and solve the PEEC problem (harmonic sweeps)
    - extract the complete loss budget

Infeasible designs are not raising exceptions:
    - the design space exploration is generating infeasible designs
    - such designs are flagged and discarded from the results
"""

__license__ = "Mozilla Public License Version 2.0"

import copy

import numpy as np
import pypeec

from ptx import geometry as ptx_geometry
from ptx import layout as ptx_layout
from ptx import loss as ptx_loss
from ptx import operating as ptx_operating
from ptx import problem as ptx_problem
from ptx import spec as ptx_spec
from ptx.spec import SpecError


def _get_design(spec, layout, data_voxel):
    """
    Get the geometrical figures of merit of a design point.
    """

    # extract the data
    lx = spec["envelope"]["lx"]
    ly = spec["envelope"]["ly"]
    lz = spec["envelope"]["lz"]
    lx_core = spec["core"]["lx_core"]
    ly_core = spec["core"]["ly_core"]

    # area used by the core and left for the terminations
    area_envelope = lx * ly
    area_core = lx_core * ly_core
    area_term = area_envelope - area_core

    # assemble the design data
    design = {
        "area_envelope": area_envelope,
        "area_core": area_core,
        "area_termination": area_term,
        "fill_core": area_core / area_envelope,
        "volume": area_envelope * lz,
        "t_plate": spec["stack"]["t_plate"],
        "t_pcb": spec["stack"]["t_pcb"],
        "lz_used": spec["stack"]["lz_used"],
        "w_build": layout["w_build"],
        "a_core_center": spec["core"]["a_core_center"],
        "a_core_outer": spec["core"]["a_core_outer"],
        "w_out": spec["core"]["w_out"],
        "n_voxel": int(sum(len(idx) for idx in data_voxel["domain_def"].values())),
        "n_grid": int(np.prod(data_voxel["n"])),
    }

    # add the winding data
    for tag, winding in layout["winding_def"].items():
        design["n_turn_%s" % tag] = winding["n_turn_total"]
        design["w_trace_%s" % tag] = winding["w_trace"]
        design["length_%s" % tag] = winding["length"]
    for tag, termination in layout["termination_def"].items():
        design["length_term_%s" % tag] = termination["length_hot"] + termination["length_ret"]

    return design


def _get_status(spec, data_solution):
    """
    Get the status of the different harmonic solutions.
    """

    sweep_list = [harmonic["tag"] for harmonic in ptx_operating.get_harmonic(spec)]

    status = True
    for tag in sweep_list:
        status = status and bool(data_solution["data_sweep"][tag]["solution_ok"])

    return status


def get_override(data_spec, override):
    """
    Apply parameter overrides to a design specification.

    The parameters are addressed with dotted paths (e.g. "core.a_c").
    """

    # do not alter the input data
    data_spec = copy.deepcopy(data_spec)

    # apply the overrides
    for name, value in override.items():
        data = data_spec
        key_list = name.split(".")
        for key in key_list[:-1]:
            if key not in data:
                raise SpecError("invalid override path: %s" % name)
            data = data[key]
        if key_list[-1] not in data:
            raise SpecError("invalid override path: %s" % name)
        data[key_list[-1]] = value

    return data_spec


def run_design(data_spec, data_tolerance, override=None):
    """
    Evaluate a single design point (mesher, solver, and loss extraction).

    A dict with the results is returned:
        - "valid" - the design could be built and solved
        - "message" - reason for a failed evaluation
        - "design" - geometrical figures of merit
        - "loss" - complete loss budget
    """

    # apply the parameter overrides
    if override is None:
        override = {}

    # resolve the specification and create the geometry
    try:
        data_spec = get_override(data_spec, override)
        spec = ptx_spec.get_spec(data_spec)
        layout = ptx_layout.get_layout(spec)
        data_geometry = ptx_geometry.get_geometry(spec, layout)
    except SpecError as ex:
        return {"valid": False, "message": str(ex), "override": override}

    # mesh the geometry and solve the problem
    try:
        data_voxel = pypeec.run_mesher_data(data_geometry)
        data_problem = ptx_problem.get_problem(spec)
        data_solution = pypeec.run_solver_data(data_voxel, data_problem, data_tolerance)
    except (RuntimeError, ValueError) as ex:
        return {"valid": False, "message": str(ex), "override": override}

    # extract the results
    design = _get_design(spec, layout, data_voxel)
    loss = ptx_loss.get_loss(spec, layout, data_voxel, data_solution)

    # assemble the results
    result = {
        "valid": True,
        "message": "",
        "override": override,
        "converged": _get_status(spec, data_solution),
        "spec": spec,
        "layout": layout,
        "design": design,
        "loss": loss,
        "data_voxel": data_voxel,
        "data_solution": data_solution,
    }

    return result


def get_summary(result):
    """
    Get a flat summary of a design point (used for the design space exploration).
    """

    # infeasible designs are only described by the error message
    if not result["valid"]:
        summary = dict(result["override"])
        summary.update({"valid": False, "message": result["message"]})
        return summary

    # extract the data
    design = result["design"]
    loss = result["loss"]

    # assemble the summary
    summary = dict(result["override"])
    summary.update(
        {
            "valid": True,
            "message": "",
            "converged": result["converged"],
            "p_total": loss["p_total"],
            "p_winding": loss["p_winding"],
            "p_termination": loss["p_termination"],
            "p_core": loss["p_core"],
            "p_capacitor": loss["p_capacitor"],
            "p_switch": loss["p_switch"],
            "p_core_complex": sum(loss["loss_core_complex"].values()),
            "b_peec": loss["flux"]["b_peec"],
            "b_max": loss["flux"]["b_max"],
            "b_p99": loss["flux"]["b_p99"],
            "b_sat_margin": loss["flux"]["b_p99"] / result["spec"]["core"]["b_sat"] if result["spec"]["core"]["b_sat"] else np.nan,
            "flux_ratio": loss["flux"]["ratio"],
            "l_loop": loss["terminal"]["l_loop"],
            "r_loop": loss["terminal"]["r_loop"],
            "p_in": loss["terminal"]["p_in"],
            "fill_core": design["fill_core"],
            "t_plate": design["t_plate"],
            "w_build": design["w_build"],
            "n_voxel": design["n_voxel"],
        }
    )

    # add the winding data
    for name, value in design.items():
        if name.startswith(("n_turn_", "w_trace_", "length_")):
            summary[name] = value

    return summary
