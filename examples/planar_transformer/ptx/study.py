"""
Module for exploring the design space of a planar transformer.

The design space exploration is used for finding the best design:
    - the design variables are swept over the given ranges
    - the infeasible designs are detected and discarded
    - the loss budget is extracted for the feasible designs
    - the trade-off between the different loss contributions is analyzed

The following trade-offs are typically explored:
    - the center leg area (core losses against winding losses)
    - the core footprint (core losses against termination losses)
    - the number of copper layers (winding losses against core plate thickness)
    - the position of the switches and capacitors (termination and loop losses)
"""

__license__ = "Mozilla Public License Version 2.0"

import itertools

import numpy as np
import scilogger

from ptx import solve as ptx_solve

# get a logger
LOGGER = scilogger.get_logger(__name__, "ptx")


def get_combination(sweep_def):
    """
    Get the list of parameter overrides describing the design space.

    Two sweep modes are available:
        - "grid" - all the combinations of the given variable values
        - "list" - the variables are swept together (equal length required)
    """

    # extract the data
    mode = sweep_def.get("mode", "grid")
    variable = sweep_def["variable"]

    # get the combinations
    name_list = list(variable)
    if mode == "grid":
        value_all = itertools.product(*[variable[name] for name in name_list])
    elif mode == "list":
        n_value = {len(variable[name]) for name in name_list}
        if len(n_value) != 1:
            raise ValueError("the list mode requires variables with equal lengths")
        value_all = zip(*[variable[name] for name in name_list], strict=True)
    else:
        raise ValueError("invalid sweep mode")

    return [dict(zip(name_list, value_tmp, strict=True)) for value_tmp in value_all]


def run_sweep(data_spec, data_tolerance, sweep_def, fct_result=None):
    """
    Evaluate all the design points composing the design space.

    A list with the summary of the different design points is returned.
    An optional callback is called with the complete result of each design point.
    """

    # get the design points
    override_list = get_combination(sweep_def)

    # evaluate the design points
    summary_list = []
    for i, override in enumerate(override_list):
        with LOGGER.BlockIndent():
            LOGGER.info("design %d / %d : %s", i + 1, len(override_list), _get_label(override))
            result = ptx_solve.run_design(data_spec, data_tolerance, override)
            summary = ptx_solve.get_summary(result)
            if summary["valid"]:
                LOGGER.info("design %d / %d : total losses = %.2f W", i + 1, len(override_list), summary["p_total"])
            else:
                LOGGER.warning("design %d / %d : infeasible : %s", i + 1, len(override_list), summary["message"])
            if fct_result is not None:
                fct_result(override, result)
        summary_list.append(summary)

    return summary_list


def _get_label(override):
    """
    Get a compact label describing a design point.
    """

    return " / ".join("%s = %s" % (name, value) for name, value in override.items())


def get_valid(summary_list):
    """
    Filter the design points that could be evaluated.
    """

    return [summary for summary in summary_list if summary["valid"]]


def get_ranking(summary_list, key="p_total"):
    """
    Rank the feasible design points with respect to a criterion.
    """

    return sorted(get_valid(summary_list), key=lambda summary: summary[key])


def get_pareto(summary_list, key_x="p_core", key_y="p_copper"):
    """
    Get the Pareto front for two competing criteria (both minimized).

    The Pareto front contains the designs that cannot be improved
    with respect to one criterion without degrading the other one.
    """

    # get the feasible designs
    summary_valid = get_valid(summary_list)
    if len(summary_valid) == 0:
        return []

    # get the criteria
    x_vec = np.array([_get_criterion(summary, key_x) for summary in summary_valid])
    y_vec = np.array([_get_criterion(summary, key_y) for summary in summary_valid])

    # find the non-dominated designs
    pareto = []
    for i in range(len(summary_valid)):
        dominated = np.logical_and(x_vec <= x_vec[i], y_vec <= y_vec[i])
        dominated = np.logical_and(dominated, np.logical_or(x_vec < x_vec[i], y_vec < y_vec[i]))
        if not np.any(dominated):
            pareto.append(summary_valid[i])

    return sorted(pareto, key=lambda summary: _get_criterion(summary, key_x))


def _get_criterion(summary, key):
    """
    Get a criterion from a design summary (composite criteria are supported).
    """

    if key == "p_copper":
        return summary["p_winding"] + summary["p_termination"]

    return summary[key]
