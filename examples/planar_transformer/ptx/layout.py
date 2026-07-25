"""
Module for deriving the layout of a planar PCB-integrated transformer.

The layout is derived from the design specification:
    - the available footprint is shared between the core and the terminations
    - the available core footprint is shared between the legs and the windings
    - the available height is shared between the PCB stack-up and the core plates

This module is where the design trade-offs are made explicit:
    - a large center leg reduces the flux density (less core losses)
    - a large center leg reduces the winding window (thinner traces, more copper losses)
    - a large core footprint reduces the area left for the terminations (longer routing)
    - many copper layers reduce the core plate thickness (higher flux density in the plates)

Geometrical conventions:
    - the envelope is centered on the origin
    - the core footprint is located at the bottom of the envelope (negative y)
    - the termination strip is located at the top of the envelope (positive y)
    - the windings are wound around the center leg (counter-clockwise, positive z-axis MMF)

The windings are described with rectangular spirals:
    - the spirals are parameterized with the number of turns (t) and the perimeter position (u)
    - the perimeter position is measured counter-clockwise from the top-center of the turn
    - a spiral layer starts and ends at the same perimeter position (integer number of turns)
    - the layers are chained with vias (alternating between the inner and outer radii)
    - an even number of layers ensures that both external terminals are at the outer radius
"""

__license__ = "Mozilla Public License Version 2.0"

import numpy as np
from ptx.spec import SpecError

# number of polyline samples used for a complete turn
N_SAMPLE_TURN = 48


def _get_rect_point(a, b, o, u):
    """
    Get a point located on a rectangular contour.

    The contour is the boundary of a rectangle (2*a by 2*b) expanded with an offset (o).
    The position (u) is the counter-clockwise perimeter fraction measured from the top-center.
    """

    # half dimensions of the contour
    x_max = a + o
    y_max = b + o

    # perimeter of the contour
    perimeter = 4 * x_max + 4 * y_max

    # arc length from the top-center (counter-clockwise)
    s = np.mod(u, 1.0) * perimeter

    # segment lengths (top-left, left, bottom, right, and top-right)
    s_1 = x_max
    s_2 = s_1 + 2 * y_max
    s_3 = s_2 + 2 * x_max
    s_4 = s_3 + 2 * y_max

    # find the position along the contour
    if s <= s_1:
        return -s, +y_max
    if s <= s_2:
        return -x_max, +y_max - (s - s_1)
    if s <= s_3:
        return -x_max + (s - s_2), -y_max
    if s <= s_4:
        return +x_max, -y_max + (s - s_3)

    return +x_max - (s - s_4), +y_max


def _get_rect_u(a, b, o, x):
    """
    Get the perimeter position corresponding to a point of the top edge of a contour.

    The perimeter position is positive for the negative x-coordinates.
    """

    # half dimensions and perimeter of the contour
    x_max = a + o
    y_max = b + o
    perimeter = 4 * x_max + 4 * y_max

    # the top edge is located at the beginning and at the end of the perimeter
    return -x / perimeter


def _get_spiral(a, b, o_start, o_end, n_turn, u_start, center):
    """
    Create the polyline of a rectangular spiral.

    The spiral is wound counter-clockwise (positive z-axis MMF).
    The radial offset is varying linearly with the number of turns.
    """

    # number of samples (at least two points per turn)
    n_sample = max(4, round(N_SAMPLE_TURN * abs(n_turn)))

    # sample the spiral parameter
    t_vec = np.linspace(0.0, n_turn, n_sample + 1)
    o_vec = np.linspace(o_start, o_end, n_sample + 1)

    # get the polyline
    coord = []
    for t, o in zip(t_vec, o_vec, strict=True):
        (x, y) = _get_rect_point(a, b, o, u_start + t)
        coord.append([x + center[0], y + center[1]])

    return coord


def _get_layer_stack(spec):
    """
    Create the layer stack (voxel layers along the z-direction).

    The stack is composed of the core plates, the vertical clearances, and the PCB.
    """

    # extract the data
    n_cu = spec["pcb"]["n_cu"]
    n_vox_cu = spec["stack"]["n_vox_cu"]
    n_vox_die = spec["stack"]["n_vox_die"]
    n_vox_gap = spec["stack"]["n_vox_gap"]
    n_vox_plate = spec["stack"]["n_vox_plate"]

    # bottom core plate and clearance
    layer_stack = [
        {"n_layer": n_vox_plate, "tag_layer": "core_bot"},
        {"n_layer": n_vox_gap, "tag_layer": "gap_bot"},
    ]

    # PCB stack-up (copper layers separated by dielectric layers)
    tag_cu = []
    tag_pcb = []
    for i in range(n_cu):
        if i > 0:
            layer_stack.append({"n_layer": n_vox_die, "tag_layer": "die_%d" % i})
            tag_pcb.append("die_%d" % i)
        layer_stack.append({"n_layer": n_vox_cu, "tag_layer": "cu_%d" % i})
        tag_cu.append("cu_%d" % i)
        tag_pcb.append("cu_%d" % i)

    # clearance and top core plate
    layer_stack += [
        {"n_layer": n_vox_gap, "tag_layer": "gap_top"},
        {"n_layer": n_vox_plate, "tag_layer": "core_top"},
    ]

    # layers spanned by the core legs (the legs are crossing the complete PCB)
    tag_leg = ["gap_bot"] + tag_pcb + ["gap_top"]

    return layer_stack, tag_cu, tag_leg


def _get_window(spec):
    """
    Compute the winding window that is left by the core legs.

    The radial build is limited by the x-direction (center leg and outer legs)
    and by the y-direction (center leg and edge of the core footprint).
    """

    # extract the data
    a_c = spec["core"]["a_c"]
    b_c = spec["core"]["b_c"]
    lx_core = spec["core"]["lx_core"]
    ly_core = spec["core"]["ly_core"]
    w_out = spec["core"]["w_out"]
    gap_xy = spec["core"]["gap_xy"]

    # window between the center leg and the outer legs (clearance on both sides)
    w_window_x = (lx_core - a_c) / 2 - w_out
    w_build_x = w_window_x - 2 * gap_xy

    # window between the center leg and the edge of the core footprint
    w_window_y = (ly_core - b_c) / 2
    w_build_y = w_window_y - gap_xy

    # the radial build is limited by the most constraining direction
    w_build = min(w_build_x, w_build_y)

    if w_build <= 0:
        raise SpecError("the core legs are leaving no winding window (w_build = %.3e)" % w_build)

    return w_build, w_window_x, w_window_y


def _get_winding_trace(spec, w_build, tag):
    """
    Compute the trace width of a winding (the radial build is shared by the turns).

    Two winding styles are used:
        - "ring" - a single turn at a constant radius (the build is a single trace)
        - "spiral" - several turns with a radius increasing by one pitch per turn

    For a spiral, the radial build contains one more trace than the number of turns.
    This is due to the fact that the spiral starts and ends at the same perimeter position.
    """

    # extract the data
    dx = spec["mesh"]["dx"]
    dy = spec["mesh"]["dy"]
    gap_trace = spec["pcb"]["gap_trace"]
    n_turn = spec["winding"][tag]["n_turn"]
    style = _get_winding_style(spec, tag)

    # the turns are sharing the radial build (with the inter-turn clearances)
    if style == "ring":
        w_trace = w_build
    else:
        w_trace = (w_build - n_turn * gap_trace) / (n_turn + 1)

    # check that the traces can be built
    if w_trace <= 0:
        raise SpecError("the turns do not fit inside the winding window: %s" % tag)

    # check that the traces are resolved by the voxel structure
    if w_trace < 1.5 * max(dx, dy):
        raise SpecError("the traces are not resolved by the voxel structure: %s (w_trace = %.3e)" % (tag, w_trace))

    return w_trace, w_trace + gap_trace


def _get_winding_style(spec, tag):
    """
    Get the winding style from the connection type of the layers.

    The connection type determines the geometry of the layers:
        - "parallel" - identical open rings stitched with vias at both terminals
        - "series" - spirals chained with vias (alternating inner and outer radii)
    """

    # extract the data
    layer_list = spec["winding"][tag]["layer"]
    n_turn = spec["winding"][tag]["n_turn"]
    connection = spec["winding"][tag].get("connection", "series")

    # check the connection type
    if connection == "parallel":
        if n_turn != 1:
            raise SpecError("parallel layers are only supported for single-turn windings: %s" % tag)
        return "ring"
    if connection == "series":
        if len(layer_list) % 2 != 0:
            raise SpecError("series windings require an even number of layers: %s" % tag)
        return "spiral"

    raise SpecError("invalid winding connection type: %s" % tag)


def _get_escape_position(spec, idx_side):
    """
    Get the x-coordinates of the two escape traces of a winding.

    The escapes are located on the top edge of the outermost turn:
        - the "hot" escape (towards the switch) is the closest to the center
        - the "return" escape (towards the capacitors) is the furthest from the center
    The two windings are escaping on opposite sides of the symmetry axis.

    The routing of the two windings is separated by a clearance around the symmetry axis.
    This clearance is at least two voxels wide (avoid rasterization artifacts).
    """

    # extract the data
    dx = spec["mesh"]["dx"]
    dy = spec["mesh"]["dy"]
    w_term = spec["termination"]["width"]
    gap_trace = spec["pcb"]["gap_trace"]

    # side of the escape (negative x for the first winding, positive x for the second)
    sign = -1.0 if idx_side == 0 else +1.0

    # clearance between the routing of the two windings
    gap_center = max(gap_trace, 2 * max(dx, dy))

    # the escapes are separated by the trace clearance
    x_hot = sign * (gap_center / 2 + w_term / 2)
    x_ret = sign * (gap_center / 2 + 3 * w_term / 2 + gap_trace)

    return x_hot, x_ret


def _get_winding_layout(spec, w_build, center, tag, idx_side):
    """
    Create the layout of a single winding (spiral paths, vias, and terminals).
    """

    # extract the data
    a_c = spec["core"]["a_c"]
    b_c = spec["core"]["b_c"]
    gap_xy = spec["core"]["gap_xy"]
    gap_trace = spec["pcb"]["gap_trace"]
    layer_list = spec["winding"][tag]["layer"]
    n_turn = spec["winding"][tag]["n_turn"]
    style = _get_winding_style(spec, tag)

    # get the trace width and the radial pitch of the turns
    (w_trace, pitch) = _get_winding_trace(spec, w_build, tag)

    # radial offset of the innermost and outermost traces (trace center lines)
    #   - a ring is located at a single radius
    #   - a spiral is growing by one pitch per turn
    o_min = gap_xy + w_trace / 2
    if style == "ring":
        o_max = o_min
    else:
        o_max = o_min + n_turn * pitch

    # the vias should not short the adjacent turns
    d_via_turn = _get_via_diameter(spec, w_trace)

    # get the perimeter positions of the two external terminals
    (x_hot, x_ret) = _get_escape_position(spec, idx_side)
    u_hot = _get_rect_u(a_c / 2, b_c / 2, o_max, x_hot)
    u_ret = _get_rect_u(a_c / 2, b_c / 2, o_max, x_ret)

    # create the paths, the vias, and the terminals
    n_layer = len(layer_list)
    path_def = {}
    via_def = []
    if style == "ring":
        # the notch of the ring is located between the two external terminals
        if (u_ret - u_hot) > 0:
            (u_start, u_end) = (u_ret, u_hot + 1.0)
        else:
            (u_start, u_end) = (u_hot, u_ret + 1.0)

        # the traces are buffered with round caps (the copper extends beyond the polyline)
        #   - the polyline is shortened by half a trace width on both sides
        #   - without this correction, the notch is closed and the ring is a shorted turn
        #   - a shorted turn is silently cancelling the flux of the transformer
        perimeter = 4 * (a_c / 2 + o_max) + 4 * (b_c / 2 + o_max)
        u_inset = (w_trace / 2) / perimeter
        u_start += u_inset
        u_end -= u_inset

        # check that the notch of the ring is resolved
        u_notch = 1.0 - (u_end - u_start)
        if (u_notch * perimeter) < (w_trace + gap_trace):
            raise SpecError("the notch of the ring winding is too small (shorted turn): %s" % tag)

        # all the layers are identical open rings (stitched with vias at both terminals)
        n_turn_total = 1.0 - abs(u_ret - u_hot)
        for layer in layer_list:
            path_def[layer] = _get_spiral(a_c / 2, b_c / 2, o_max, o_max, u_end - u_start, u_start, center)

        # the rings are connected in parallel at both terminals
        for layer_a, layer_b in zip(layer_list[:-1], layer_list[1:], strict=True):
            via_def.append({"coord": path_def[layer_a][0], "diameter": d_via_turn, "layer": (layer_a, layer_b)})
            via_def.append({"coord": path_def[layer_a][-1], "diameter": d_via_turn, "layer": (layer_a, layer_b)})

        # the external terminals are located on the first layer
        term_hot = {"coord": [x_hot + center[0], b_c / 2 + o_max + center[1]], "layer": layer_list[0]}
        term_ret = {"coord": [x_ret + center[0], b_c / 2 + o_max + center[1]], "layer": layer_list[0]}

        # the layers are connected in parallel (the turn count is not multiplied)
        n_parallel = n_layer
    else:
        # the layers are chained in series (alternating between the outer and inner radii)
        for i, layer in enumerate(layer_list):
            if i == 0:
                # the first layer starts at the outer radius (external terminal)
                path_def[layer] = _get_spiral(a_c / 2, b_c / 2, o_max, o_min, n_turn, u_hot, center)
            elif i == (n_layer - 1):
                # the last layer ends at the outer radius (external terminal)
                delta = u_ret - u_hot
                if (i % 2) == 1:
                    path_def[layer] = _get_spiral(a_c / 2, b_c / 2, o_min, o_max, n_turn + delta, u_hot, center)
                else:
                    path_def[layer] = _get_spiral(a_c / 2, b_c / 2, o_max, o_min, n_turn + delta, u_hot, center)
            elif (i % 2) == 1:
                path_def[layer] = _get_spiral(a_c / 2, b_c / 2, o_min, o_max, n_turn, u_hot, center)
            else:
                path_def[layer] = _get_spiral(a_c / 2, b_c / 2, o_max, o_min, n_turn, u_hot, center)

        # chain the layers with vias (the via is located at the shared endpoint)
        for layer_a, layer_b in zip(layer_list[:-1], layer_list[1:], strict=True):
            via_def.append({"coord": path_def[layer_a][-1], "diameter": d_via_turn, "layer": (layer_a, layer_b)})

        # the external terminals are the free ends of the first and last layers
        term_hot = {"coord": path_def[layer_list[0]][0], "layer": layer_list[0]}
        term_ret = {"coord": path_def[layer_list[-1]][-1], "layer": layer_list[-1]}

        # total number of turns (including the partial turn of the terminal breakout)
        n_turn_total = n_layer * n_turn + (u_ret - u_hot)

        # the layers are connected in series (single current path)
        n_parallel = 1

    # total length of the copper path of the winding
    length = sum(_get_length(coord) for coord in path_def.values())

    # assemble the winding layout
    winding = {
        "tag": tag,
        "layer_list": layer_list,
        "style": style,
        "path_def": path_def,
        "via_def": via_def,
        "term_hot": term_hot,
        "term_ret": term_ret,
        "w_trace": w_trace,
        "pitch": pitch,
        "o_min": o_min,
        "o_max": o_max,
        "n_turn_total": n_turn_total,
        "n_parallel": n_parallel,
        "length": length,
        "x_hot": x_hot + center[0],
        "x_ret": x_ret + center[0],
    }

    return winding


def _get_length(coord):
    """
    Get the length of a polyline.
    """

    coord = np.array(coord, dtype=np.float64)
    delta = np.diff(coord, axis=0)

    return float(np.sum(np.hypot(delta[:, 0], delta[:, 1])))


def _get_termination_layout(spec, winding, tag, idx_side):
    """
    Create the layout of the termination of a winding.

    The termination strip contains two routing rows:
        - the return row (close to the core) with the capacitor pads
        - the hot row (further away) with the switch pad
    The escapes are routed on the winding layers and reach the rows with via stacks.
    """

    # extract the data
    ly = spec["envelope"]["ly"]
    ly_core = spec["core"]["ly_core"]
    w_term = spec["termination"]["width"]
    d_pad = spec["termination"]["pad_diameter"]
    gap_trace = spec["pcb"]["gap_trace"]
    n_cu = spec["pcb"]["n_cu"]
    x_switch = spec["termination"]["switch_dist"]
    x_cap = spec["termination"]["cap_dist"]
    pitch_cap = spec["termination"]["cap_pitch"]
    n_cap = spec["capacitor"][tag]["n"]

    # side of the termination
    sign = -1.0 if idx_side == 0 else +1.0

    # bottom of the termination strip (top edge of the core footprint)
    y_strip = -ly / 2 + ly_core

    # width occupied by a routing row (the component pads can be wider than the rails)
    w_row = max(w_term, d_pad)

    # clearance between the rows (at least two voxels to avoid rasterization artifacts)
    gap_row = max(gap_trace, 2 * spec["mesh"]["dy"])

    # position of the two routing rows (the winding can reach the edge of the core footprint)
    y_ret = y_strip + gap_row + w_row / 2
    y_hot = y_ret + w_row + gap_row

    # check that the termination strip is large enough
    if (y_hot + w_row / 2) > (ly / 2):
        raise SpecError("the termination strip is too small for the routing rows: %s" % tag)

    # position of the switch pad and of the capacitor pads
    coord_switch = [sign * x_switch, y_hot]
    coord_cap = [[sign * (x_cap + i * pitch_cap), y_ret] for i in range(n_cap)]

    # check that the components are inside the envelope
    x_max = max(abs(coord_switch[0]), max(abs(x) for (x, y) in coord_cap))
    if (x_max + d_pad / 2) > (spec["envelope"]["lx"] / 2):
        raise SpecError("the components are exceeding the envelope: %s" % tag)

    # check that the components are further away than the escapes
    if x_max <= abs(winding["x_ret"]):
        raise SpecError("the components are colliding with the escape traces: %s" % tag)

    # the escapes are routed vertically on the winding layers
    escape_hot = {
        "coord": [winding["term_hot"]["coord"], [winding["x_hot"], y_hot]],
        "layer": winding["term_hot"]["layer"],
    }
    escape_ret = {
        "coord": [winding["term_ret"]["coord"], [winding["x_ret"], y_ret]],
        "layer": winding["term_ret"]["layer"],
    }

    # the escapes reach the top routing layer with via stacks
    d_via_term = _get_via_diameter(spec, w_term)
    coord_via_hot = [[winding["x_hot"], y_hot]]
    coord_via_ret = [[winding["x_ret"], y_ret]]

    # the rails are routed on the top copper layer
    rail_hot = [[winding["x_hot"], y_hot], coord_switch]
    rail_ret = [[winding["x_ret"], y_ret]] + coord_cap

    # assemble the termination layout
    termination = {
        "tag": tag,
        "layer_rail": n_cu - 1,
        "escape_hot": escape_hot,
        "escape_ret": escape_ret,
        "via_hot": {"coord": coord_via_hot, "diameter": d_via_term, "layer": (escape_hot["layer"], n_cu - 1)},
        "via_ret": {"coord": coord_via_ret, "diameter": d_via_term, "layer": (escape_ret["layer"], n_cu - 1)},
        "rail_hot": rail_hot,
        "rail_ret": rail_ret,
        "coord_switch": coord_switch,
        "coord_cap": coord_cap,
        "w_term": w_term,
        "d_pad": d_pad,
        "length_hot": _get_length(escape_hot["coord"]) + _get_length(rail_hot),
        "length_ret": _get_length(escape_ret["coord"]) + _get_length(rail_ret),
    }

    return termination


def _get_via_diameter(spec, w_max):
    """
    Get the diameter of the equivalent via used for a layer transition.

    A layer transition is made with a via field (several vias in parallel).
    The via field is represented with a single via having the same copper cross-section.

    The equivalent via is enlarged if it cannot be resolved by the voxel structure.
    The impact on the results is negligible (the via resistance is very small
    compared to the resistance of the traces).
    """

    # extract the data
    dx = spec["mesh"]["dx"]
    dy = spec["mesh"]["dy"]
    d_via = spec["pcb"]["via_diameter"]
    n_via = spec["pcb"]["n_via"]

    # equivalent diameter with the same copper cross-section
    d_equivalent = np.sqrt(n_via) * d_via

    # the via should be resolved by the voxel structure
    d_equivalent = max(d_equivalent, 2 * max(dx, dy))

    # the via should not short the neighboring traces
    d_equivalent = min(d_equivalent, max(w_max, 2 * max(dx, dy)))

    return d_equivalent


def get_layout(spec):
    """
    Create the complete layout of a planar transformer from the design specification.
    """

    # extract the data
    ly = spec["envelope"]["ly"]
    ly_core = spec["core"]["ly_core"]

    # the core footprint is located at the bottom of the envelope
    center = [0.0, -ly / 2 + ly_core / 2]

    # get the layer stack
    (layer_stack, tag_cu, tag_leg) = _get_layer_stack(spec)

    # get the winding window left by the core legs
    (w_build, w_window_x, w_window_y) = _get_window(spec)

    # create the windings and the terminations
    winding_def = {}
    termination_def = {}
    for idx_side, tag in enumerate(spec["winding"]):
        winding_def[tag] = _get_winding_layout(spec, w_build, center, tag, idx_side)
        termination_def[tag] = _get_termination_layout(spec, winding_def[tag], tag, idx_side)

    # assemble the layout
    layout = {
        "center": center,
        "layer_stack": layer_stack,
        "tag_cu": tag_cu,
        "tag_leg": tag_leg,
        "w_build": w_build,
        "w_window_x": w_window_x,
        "w_window_y": w_window_y,
        "winding_def": winding_def,
        "termination_def": termination_def,
    }

    return layout
