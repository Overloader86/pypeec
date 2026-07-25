"""
Module for reporting the results of the design evaluations.

The following outputs are generated:
    - text report with the loss budget of a design point
    - drawing of the layout (windings, terminations, and core)
    - loss breakdown of the design points composing a sweep
    - trade-off between the core losses and the copper losses (Pareto front)
    - CSV file with all the results of a design space exploration
"""

__license__ = "Mozilla Public License Version 2.0"

import csv

import numpy as np

from ptx import study as ptx_study

# color used for the different loss contributions
COLOR_LOSS = {
    "p_winding": "#c85a3c",
    "p_termination": "#e8a33d",
    "p_core": "#4a7fb5",
    "p_capacitor": "#5aab6e",
    "p_switch": "#8c6bb1",
}

# name used for the different loss contributions
LABEL_LOSS = {
    "p_winding": "winding",
    "p_termination": "termination",
    "p_core": "core",
    "p_capacitor": "capacitor",
    "p_switch": "switch",
}


def get_text(result):
    """
    Create a text report with the loss budget of a design point.
    """

    # infeasible designs are only described by the error message
    if not result["valid"]:
        return "design is infeasible: %s\n" % result["message"]

    # extract the data
    spec = result["spec"]
    design = result["design"]
    loss = result["loss"]
    terminal = loss["terminal"]
    flux = loss["flux"]

    # create the report
    txt = []
    txt.append("=" * 68)
    txt.append("PLANAR PCB TRANSFORMER / DESIGN EVALUATION")
    txt.append("=" * 68)

    txt.append("")
    txt.append("ENVELOPE AND AREA BUDGET")
    txt.append("    envelope             = %.1f x %.1f x %.1f mm" % (1e3 * spec["envelope"]["lx"], 1e3 * spec["envelope"]["ly"], 1e3 * spec["envelope"]["lz"]))
    txt.append(
        "    core footprint       = %.1f x %.1f mm (%.0f %% of the area)"
        % (1e3 * spec["core"]["lx_core"], 1e3 * spec["core"]["ly_core"], 1e2 * design["fill_core"])
    )
    txt.append(
        "    center leg           = %.1f x %.1f mm (A_e = %.1f mm2)" % (1e3 * spec["core"]["a_c"], 1e3 * spec["core"]["b_c"], 1e6 * design["a_core_center"])
    )
    txt.append("    outer leg width      = %.2f mm (A_out = %.1f mm2)" % (1e3 * design["w_out"], 1e6 * design["a_core_outer"]))
    txt.append("    winding window       = %.2f mm (radial build)" % (1e3 * design["w_build"]))

    txt.append("")
    txt.append("HEIGHT BUDGET")
    txt.append("    PCB stack-up         = %.3f mm (%d copper layers)" % (1e3 * design["t_pcb"], spec["pcb"]["n_cu"]))
    txt.append("    core plate           = %.3f mm (each plate)" % (1e3 * design["t_plate"]))
    txt.append("    total height         = %.3f mm (budget %.3f mm)" % (1e3 * design["lz_used"], 1e3 * spec["envelope"]["lz"]))

    txt.append("")
    txt.append("WINDINGS")
    for tag in spec["winding"]:
        txt.append(
            "    %-8s             = %.2f turns / %.2f mm trace / %.1f mm length / %.1f mm routing"
            % (tag, design["n_turn_%s" % tag], 1e3 * design["w_trace_%s" % tag], 1e3 * design["length_%s" % tag], 1e3 * design["length_term_%s" % tag])
        )

    txt.append("")
    txt.append("OPERATING POINT AND CORE FLUX")
    txt.append("    frequency            = %.1f kHz (%d harmonics)" % (1e-3 * spec["operating"]["freq"], spec["operating"]["n_harmonic"]))
    txt.append("    applied voltage      = %.1f V (duty = %.2f)" % (spec["operating"]["v_in"], spec["operating"]["duty"]))
    txt.append("    input power          = %.1f W" % terminal["p_in"])
    txt.append("    drive impedance      = %.1f mOhm / %.2f uH (loaded transformer)" % (1e3 * terminal["r_loop"], 1e6 * terminal["l_loop"]))
    txt.append("    peak flux density    = %.1f mT (PEEC) / %.1f mT (volt-seconds)" % (1e3 * flux["b_peec"], 1e3 * flux["b_target"]))
    txt.append("    hot-spot flux density= %.1f mT (99th percentile) / %.1f mT (maximum)" % (1e3 * flux["b_p99"], 1e3 * flux["b_max"]))
    txt.append("    flux consistency     = %.2f (PEEC / volt-seconds)" % flux["ratio"])
    txt.append("    residual MMF         = %.2f A (drive MMF = %.2f A)" % (terminal["mmf_residual"], terminal["mmf_drive"]))
    if spec["core"]["b_sat"] is not None:
        margin = flux["b_p99"] / spec["core"]["b_sat"]
        status = "SATURATED" if margin > 1.0 else "ok"
        txt.append("    saturation check     = %.2f of B_sat (%.0f mT) -> %s" % (margin, 1e3 * spec["core"]["b_sat"], status))

    txt.append("")
    txt.append("LOSS BUDGET")
    for name, label in LABEL_LOSS.items():
        share = 1e2 * loss[name] / loss["p_total"] if loss["p_total"] > 0 else 0.0
        txt.append("    %-20s = %8.3f W (%4.1f %%)" % (label, loss[name], share))
    txt.append("    %-20s = %8.3f W" % ("total", loss["p_total"]))
    if terminal["p_in"] > 0:
        txt.append("    %-20s = %8.2f %%" % ("efficiency", 1e2 * (1 - loss["p_total"] / terminal["p_in"])))

    txt.append("")
    txt.append("LOSS DETAILS")
    for name, value in loss["loss_copper"].items():
        txt.append("    copper / %-24s = %8.3f W" % (name, value))
    for name, value in loss["loss_core_steinmetz"].items():
        txt.append("    core (iGSE) / %-19s = %8.3f W" % (name, value))
    for name, value in loss["loss_core_complex"].items():
        txt.append("    core (complex mu) / %-13s = %8.3f W" % (name, value))
    for name, value in loss["loss_capacitor"].items():
        current = ", ".join("%.1f A" % x for x in loss["current_capacitor"][name])
        txt.append("    capacitor / %-21s = %8.3f W (sharing: %s)" % (name, value, current))
    for name, value in loss["loss_switch"].items():
        txt.append("    switch / %-24s = %8.3f W (%.1f A rms)" % (name, value, loss["current_switch"][name]))

    txt.append("")
    txt.append("NUMERICS")
    txt.append("    used voxels          = %d (grid = %d)" % (design["n_voxel"], design["n_grid"]))
    txt.append("    solver convergence   = %s" % result["converged"])
    txt.append("=" * 68)

    return "\n".join(txt) + "\n"


def get_layout_plot(result, ax):
    """
    Draw the layout of a design point (windings, terminations, and core).
    """

    # extract the data
    spec = result["spec"]
    layout = result["layout"]
    lx = spec["envelope"]["lx"]
    ly = spec["envelope"]["ly"]
    lx_core = spec["core"]["lx_core"]
    ly_core = spec["core"]["ly_core"]
    a_c = spec["core"]["a_c"]
    b_c = spec["core"]["b_c"]
    w_out = spec["core"]["w_out"]
    center = layout["center"]

    # color of the different copper layers
    color_list = ["#c85a3c", "#e8a33d", "#4a7fb5", "#5aab6e", "#8c6bb1", "#7f7f7f"]

    # draw the envelope
    ax.add_patch(_get_patch(-lx / 2, -ly / 2, lx, ly, None, "black", 1.5))

    # draw the core
    y_core = center[1] - ly_core / 2
    ax.add_patch(_get_patch(-lx_core / 2, y_core, lx_core, ly_core, "#e0e0e0", "#808080", 1.0))
    ax.add_patch(_get_patch(-a_c / 2, center[1] - b_c / 2, a_c, b_c, "#a0a0a0", "#606060", 1.0))
    ax.add_patch(_get_patch(-lx_core / 2, y_core, w_out, ly_core, "#a0a0a0", "#606060", 1.0))
    ax.add_patch(_get_patch(lx_core / 2 - w_out, y_core, w_out, ly_core, "#a0a0a0", "#606060", 1.0))

    # draw the windings
    for winding in layout["winding_def"].values():
        for layer, coord in winding["path_def"].items():
            coord = np.array(coord)
            ax.plot(coord[:, 0], coord[:, 1], color=color_list[layer % len(color_list)], linewidth=1.6, solid_capstyle="round")
        for via in winding["via_def"]:
            ax.plot(via["coord"][0], via["coord"][1], "o", color="black", markersize=3)

    # draw the terminations
    for termination in layout["termination_def"].values():
        for key in ["escape_hot", "escape_ret"]:
            coord = np.array(termination[key]["coord"])
            ax.plot(coord[:, 0], coord[:, 1], color="#404040", linewidth=1.2, linestyle="--")
        for key in ["rail_hot", "rail_ret"]:
            coord = np.array(termination[key])
            ax.plot(coord[:, 0], coord[:, 1], color="#404040", linewidth=1.8)
        ax.plot(termination["coord_switch"][0], termination["coord_switch"][1], "s", color="#c0392b", markersize=8)
        for coord in termination["coord_cap"]:
            ax.plot(coord[0], coord[1], "D", color="#2471a3", markersize=7)

    # set the axis
    ax.set_aspect("equal")
    ax.set_xlim(-0.55 * lx, +0.55 * lx)
    ax.set_ylim(-0.55 * ly, +0.55 * ly)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title("layout (switch = square / capacitor = diamond)")


def _get_patch(x, y, dx, dy, facecolor, edgecolor, linewidth):
    """
    Create a rectangle patch for the layout drawing.
    """

    import matplotlib.patches as pat

    return pat.Rectangle(
        (x, y),
        dx,
        dy,
        facecolor="none" if facecolor is None else facecolor,
        edgecolor=edgecolor,
        linewidth=linewidth,
    )


def get_budget_plot(result, ax):
    """
    Draw the loss budget of a design point.
    """

    loss = result["loss"]

    name_list = list(LABEL_LOSS)
    value_list = [loss[name] for name in name_list]
    color = [COLOR_LOSS[name] for name in name_list]

    ax.bar([LABEL_LOSS[name] for name in name_list], value_list, color=color)
    for i, value in enumerate(value_list):
        ax.text(i, value, " %.2f W" % value, ha="center", va="bottom", fontsize=8)
    ax.set_ylabel("losses (W)")
    ax.set_ylim(0.0, 1.25 * max(value_list))
    ax.set_title("loss budget (total = %.2f W)" % loss["p_total"])
    ax.grid(axis="y", alpha=0.3)


def get_sweep_plot(summary_list, name, ax):
    """
    Draw the loss breakdown of the design points composing a sweep.
    """

    # get the feasible designs
    summary_valid = ptx_study.get_valid(summary_list)
    x_vec = [summary[name] for summary in summary_valid]

    # stack the different loss contributions
    bottom = np.zeros(len(summary_valid))
    for tag, label in LABEL_LOSS.items():
        value = np.array([summary[tag] for summary in summary_valid])
        ax.bar(range(len(x_vec)), value, bottom=bottom, color=COLOR_LOSS[tag], label=label, width=0.7)
        bottom += value

    # mark the best design
    idx_best = int(np.argmin(bottom))
    ax.plot(idx_best, bottom[idx_best], "v", color="black", markersize=9)

    ax.set_xticks(range(len(x_vec)))
    ax.set_xticklabels(["%.3g" % x for x in x_vec], rotation=45, ha="right", fontsize=8)
    ax.set_xlabel(name)
    ax.set_ylabel("losses (W)")
    ax.set_title("loss breakdown (best design is marked)")
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.3)


def get_pareto_plot(summary_list, ax, key_x="p_core"):
    """
    Draw the trade-off between the core losses and the copper losses.
    """

    # get the feasible designs and the Pareto front
    summary_valid = ptx_study.get_valid(summary_list)
    pareto = ptx_study.get_pareto(summary_list, key_x, "p_copper")

    # get the criteria
    x_vec = [summary[key_x] for summary in summary_valid]
    y_vec = [summary["p_winding"] + summary["p_termination"] for summary in summary_valid]
    total = [summary["p_total"] for summary in summary_valid]

    # draw the designs and the Pareto front
    sca = ax.scatter(x_vec, y_vec, c=total, cmap="viridis", s=45, zorder=3)
    x_pareto = [summary[key_x] for summary in pareto]
    y_pareto = [summary["p_winding"] + summary["p_termination"] for summary in pareto]
    ax.plot(x_pareto, y_pareto, "-o", color="#c0392b", markerfacecolor="none", markersize=11, zorder=2, label="Pareto front")

    ax.set_xlabel("core losses (W)")
    ax.set_ylabel("copper losses (winding and termination) (W)")
    ax.set_title("core / copper trade-off")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    return sca


def get_csv(summary_list, filename):
    """
    Write the results of a design space exploration into a CSV file.
    """

    # get the union of all the fields
    name_list = []
    for summary in summary_list:
        for name in summary:
            if name not in name_list:
                name_list.append(name)

    # write the file
    with open(filename, "w", newline="", encoding="utf-8") as fid:
        writer = csv.DictWriter(fid, fieldnames=name_list, restval="")
        writer.writeheader()
        for summary in summary_list:
            writer.writerow(summary)


def get_sweep_text(summary_list, name_list):
    """
    Create a text table with the results of a design space exploration.
    """

    # header of the table
    header = ["%-14s" % name for name in name_list]
    header += ["%9s" % tag for tag in ["winding", "termin.", "core", "cap.", "switch", "TOTAL"]]
    txt = ["  ".join(header)]
    txt.append("-" * len(txt[0]))

    # rank the designs with respect to the total losses
    for summary in ptx_study.get_ranking(summary_list):
        row = ["%-14s" % ("%.4g" % summary[name] if isinstance(summary[name], float) else summary[name]) for name in name_list]
        row += ["%9.3f" % summary[tag] for tag in ["p_winding", "p_termination", "p_core", "p_capacitor", "p_switch", "p_total"]]
        txt.append("  ".join(row))

    # list the infeasible designs
    for summary in summary_list:
        if not summary["valid"]:
            row = ["%-14s" % ("%.4g" % summary[name] if isinstance(summary[name], float) else summary[name]) for name in name_list]
            txt.append("  ".join(row) + "  infeasible: %s" % summary["message"])

    return "\n".join(txt) + "\n"
