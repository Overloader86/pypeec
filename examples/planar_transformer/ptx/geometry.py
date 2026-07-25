"""
Module for creating the PyPEEC voxel geometry of a planar transformer.

The geometry is created with the PyPEEC shape mesher (stacked 2D vector shapes).
The following domains are created:
    - "core_leg" - center leg and outer legs of the planar core
    - "core_plate" - bottom and top plates of the planar core
    - "xxx_turn" - turns of a winding (spirals and inter-layer vias)
    - "xxx_term" - termination of a winding (escapes, via stacks, and rails)
    - "xxx_switch" - pad connecting the winding to the switching stage
    - "xxx_cap_n" - pads connecting the winding to the loop capacitors

The termination domains are separated from the winding domains.
This separation allows the extraction of the termination losses.
"""

__license__ = "Mozilla Public License Version 2.0"


def _get_shape_polygon(layer, coord, operation="add"):
    """
    Create a polygon shape (used for the core).
    """

    return {
        "shape_layer": layer,
        "shape_operation": operation,
        "shape_type": "polygon",
        "shape_data": {"buffer": 0.0, "coord_shell": coord, "coord_holes": []},
    }


def _get_shape_trace(layer, coord, width):
    """
    Create a trace shape (used for the turns and the routing).
    """

    return {
        "shape_layer": layer,
        "shape_operation": "add",
        "shape_type": "trace",
        "shape_data": {"width": width, "coord": coord},
    }


def _get_shape_pad(layer, coord, diameter):
    """
    Create a pad shape (used for the vias and the component terminals).
    """

    return {
        "shape_layer": layer,
        "shape_operation": "add",
        "shape_type": "pad",
        "shape_data": {"diameter": diameter, "coord": coord},
    }


def _get_rect(x_min, x_max, y_min, y_max):
    """
    Get the corner coordinates of a rectangle.
    """

    return [[x_min, y_min], [x_max, y_min], [x_max, y_max], [x_min, y_max]]


def _get_core_shape(spec, layout):
    """
    Create the shapes describing the planar core (legs and plates).

    The core is an E+I planar core:
        - a center leg carrying the complete flux
        - two outer legs (on the x-sides) carrying half of the flux each
        - two plates (bottom and top) closing the magnetic circuit
    """

    # extract the data
    a_c = spec["core"]["a_c"]
    b_c = spec["core"]["b_c"]
    lx_core = spec["core"]["lx_core"]
    ly_core = spec["core"]["ly_core"]
    w_out = spec["core"]["w_out"]
    center = layout["center"]
    tag_leg = layout["tag_leg"]

    # coordinates of the core footprint
    x_min = -lx_core / 2
    x_max = +lx_core / 2
    y_min = center[1] - ly_core / 2
    y_max = center[1] + ly_core / 2

    # center leg and outer legs
    core_leg = [
        _get_shape_polygon(tag_leg, _get_rect(-a_c / 2, +a_c / 2, center[1] - b_c / 2, center[1] + b_c / 2)),
        _get_shape_polygon(tag_leg, _get_rect(x_min, x_min + w_out, y_min, y_max)),
        _get_shape_polygon(tag_leg, _get_rect(x_max - w_out, x_max, y_min, y_max)),
    ]

    # bottom and top plates
    core_plate = [
        _get_shape_polygon(["core_bot"], _get_rect(x_min, x_max, y_min, y_max)),
        _get_shape_polygon(["core_top"], _get_rect(x_min, x_max, y_min, y_max)),
    ]

    return {"core_leg": core_leg, "core_plate": core_plate}


def _get_winding_shape(layout, tag_cu, tag):
    """
    Create the shapes describing the turns of a winding (spirals and inter-layer vias).
    """

    # extract the data
    winding = layout["winding_def"][tag]
    w_trace = winding["w_trace"]

    # the turns of the different layers
    shape_list = []
    for layer, coord in winding["path_def"].items():
        shape_list.append(_get_shape_trace([tag_cu[layer]], coord, w_trace))

    # the vias chaining the layers
    for via in winding["via_def"]:
        (layer_a, layer_b) = via["layer"]
        layer_list = _get_via_layer(tag_cu, layer_a, layer_b)
        shape_list.append(_get_shape_pad(layer_list, [via["coord"]], via["diameter"]))

    return shape_list


def _get_via_layer(tag_cu, layer_a, layer_b):
    """
    Get the layer names spanned by a via connecting two copper layers.
    """

    idx_min = min(layer_a, layer_b)
    idx_max = max(layer_a, layer_b)

    layer_list = [tag_cu[idx_min]]
    for i in range(idx_min + 1, idx_max + 1):
        layer_list.append("die_%d" % i)
        layer_list.append(tag_cu[i])

    return layer_list


def _get_termination_shape(layout, tag_cu, tag):
    """
    Create the shapes describing the termination of a winding.

    The termination is composed of the following elements:
        - the escape traces (routed on the winding layers)
        - the via stacks (reaching the top copper layer)
        - the routing rails (routed on the top copper layer)
    """

    # extract the data
    termination = layout["termination_def"][tag]
    w_term = termination["w_term"]
    layer_rail = termination["layer_rail"]

    # escape traces (on the winding layers)
    shape_list = [
        _get_shape_trace([tag_cu[termination["escape_hot"]["layer"]]], termination["escape_hot"]["coord"], w_term),
        _get_shape_trace([tag_cu[termination["escape_ret"]["layer"]]], termination["escape_ret"]["coord"], w_term),
    ]

    # via stacks (reaching the top copper layer)
    for via in [termination["via_hot"], termination["via_ret"]]:
        (layer_a, layer_b) = via["layer"]
        layer_list = _get_via_layer(tag_cu, layer_a, layer_b)
        shape_list.append(_get_shape_pad(layer_list, via["coord"], via["diameter"]))

    # routing rails (on the top copper layer)
    shape_list.append(_get_shape_trace([tag_cu[layer_rail]], termination["rail_hot"], w_term))
    shape_list.append(_get_shape_trace([tag_cu[layer_rail]], termination["rail_ret"], w_term))

    return shape_list


def _get_terminal_shape(layout, tag_cu, tag):
    """
    Create the shapes describing the terminals (switch pad and capacitor pads).

    These domains are used for the sources:
        - the switch pad is the injection point of the loop current
        - the capacitor pads are the return points (lumped capacitor impedances)
    """

    # extract the data
    termination = layout["termination_def"][tag]
    d_pad = termination["d_pad"]
    layer_rail = tag_cu[termination["layer_rail"]]

    # the switch pad and the capacitor pads
    shape_def = {"%s_switch" % tag: [_get_shape_pad([layer_rail], [termination["coord_switch"]], d_pad)]}
    for i, coord in enumerate(termination["coord_cap"]):
        shape_def["%s_cap_%d" % (tag, i)] = [_get_shape_pad([layer_rail], [coord], d_pad)]

    return shape_def


def get_domain_def(spec):
    """
    Get the names of the domains grouped by physical function.

    The groups are used for the loss breakdown and for the material definition.
    """

    # magnetic domains
    domain_core = ["core_leg", "core_plate"]

    # electric domains (grouped by winding)
    domain_winding = {}
    domain_termination = {}
    domain_switch = {}
    domain_capacitor = {}
    for tag in spec["winding"]:
        domain_winding[tag] = ["%s_turn" % tag]
        domain_termination[tag] = ["%s_term" % tag]
        domain_switch[tag] = ["%s_switch" % tag]
        domain_capacitor[tag] = ["%s_cap_%d" % (tag, i) for i in range(spec["capacitor"][tag]["n"])]

    # assemble the domain definition
    domain_def = {
        "core": domain_core,
        "winding": domain_winding,
        "termination": domain_termination,
        "switch": domain_switch,
        "capacitor": domain_capacitor,
    }

    return domain_def


def get_geometry(spec, layout):
    """
    Create the PyPEEC geometry data (shape mesher) from the layout.
    """

    # extract the data
    lx = spec["envelope"]["lx"]
    ly = spec["envelope"]["ly"]
    dx = spec["mesh"]["dx"]
    dy = spec["mesh"]["dy"]
    dz = spec["mesh"]["dz"]
    tag_cu = layout["tag_cu"]

    # create the shapes of the core
    geometry_shape = _get_core_shape(spec, layout)

    # create the shapes of the windings and terminations
    for tag in spec["winding"]:
        geometry_shape["%s_turn" % tag] = _get_winding_shape(layout, tag_cu, tag)
        geometry_shape["%s_term" % tag] = _get_termination_shape(layout, tag_cu, tag)
        geometry_shape.update(_get_terminal_shape(layout, tag_cu, tag))

    # the terminal pads have the priority over the routing rails
    conflict_rules = []
    for tag in spec["winding"]:
        domain_keep = ["%s_switch" % tag]
        domain_keep += ["%s_cap_%d" % (tag, i) for i in range(spec["capacitor"][tag]["n"])]
        conflict_rules.append({"domain_resolve": ["%s_term" % tag], "domain_keep": domain_keep})
        conflict_rules.append({"domain_resolve": ["%s_term" % tag], "domain_keep": ["%s_turn" % tag]})

    # each winding forms a single galvanic circuit (winding, termination, and pads)
    #   - the integrity checks are performed with single-domain groups
    #   - the domains of a winding are representing each others for the insulation checks
    domain_connected = {}
    for tag in spec["winding"]:
        domain_tmp = ["%s_turn" % tag, "%s_term" % tag, "%s_switch" % tag]
        domain_tmp += ["%s_cap_%d" % (tag, i) for i in range(spec["capacitor"][tag]["n"])]
        domain_connected["%s_circuit" % tag] = {"domain_group": [[x] for x in domain_tmp], "connected": True}

    # the core should form a single magnetic circuit
    domain_connected["core_circuit"] = {"domain_group": [["core_leg"], ["core_plate"]], "connected": True}

    # the windings should be insulated from each other and from the core
    domain_insulated = [["core_leg"]] + [["%s_turn" % tag] for tag in spec["winding"]]
    domain_connected["insulation"] = {"domain_group": domain_insulated, "connected": False}

    # assemble the geometry data
    data_geometry = {
        "mesh_type": "shape",
        "data_voxelize": {
            "param": {
                "dx": dx,
                "dy": dy,
                "dz": dz,
                "cz": 0.0,
                "simplify": min(dx, dy) / 10,
                "construct": None,
                "xy_min": [-lx / 2, -ly / 2],
                "xy_max": [+lx / 2, +ly / 2],
            },
            "layer_stack": layout["layer_stack"],
            "geometry_shape": geometry_shape,
        },
        "data_point": {
            "check_cloud": True,
            "filter_cloud": True,
            "pts_cloud": [],
        },
        "data_resampling": {
            "use_reduce": True,
            "use_resample": False,
            "resampling_factor": [1, 1, 1],
        },
        "data_conflict": {
            "resolve_rules": True,
            "resolve_random": True,
            "conflict_rules": conflict_rules,
        },
        "data_integrity": {
            "check_integrity": True,
            "domain_connected": domain_connected,
            "domain_adjacent": {},
        },
    }

    return data_geometry
