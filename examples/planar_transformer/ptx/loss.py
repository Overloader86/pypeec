"""
Module for extracting the complete loss budget from the PyPEEC solution.

The following loss contributions are extracted:
    - winding losses (DC, skin, and proximity effects are included)
    - termination losses (escapes, via stacks, routing rails, and pads)
    - core losses (complex permeability and Steinmetz models)
    - capacitor losses (extracted terminal currents and the capacitor ESR)
    - switch conduction losses (extracted terminal currents and the switch resistance)

The copper losses are directly given by the solver:
    - the domains are grouped into materials with the physical function
    - the losses of the different harmonics are summed (orthogonal harmonics)

The core losses are computed with two different models:
    - "complex" - complex permeability (linear model used inside the PEEC solver)
    - "steinmetz" - improved generalized Steinmetz equation (iGSE)

The iGSE model is applied to the local flux density of each voxel:
    - the flux density waveform is reconstructed from the harmonic phasors
    - the waveform is projected on the principal axis of the flux trajectory
    - the iGSE model is evaluated for the local waveform of each voxel
    - the local losses are integrated over the core volume

This local evaluation is important for planar cores:
    - the flux density is strongly non-uniform (legs, plates, and corners)
    - a loss computation with an average flux density is underestimating the losses
"""

__license__ = "Mozilla Public License Version 2.0"

import numpy as np
import scipy.integrate as sci

from ptx import operating as ptx_operating
from ptx import problem as ptx_problem

# number of time samples used for the reconstruction of the waveforms
N_SAMPLE_PERIOD = 64


def _get_steinmetz_coefficient(k, alpha, beta):
    """
    Get the iGSE coefficient from the Steinmetz parameters.

    The iGSE loss density is given by:
        p = (1/T)*integral(k_i*abs(dB/dt)^alpha*(delta_B)^(beta-alpha))
    """

    # integral of the absolute cosine function (over a complete period)
    theta = np.linspace(0.0, 2 * np.pi, 1001)
    integral = sci.trapezoid(np.abs(np.cos(theta)) ** alpha, theta)

    # normalization of the Steinmetz coefficient
    return k / (((2 * np.pi) ** (alpha - 1)) * integral * (2 ** (beta - alpha)))


def _get_waveform(freq_vec, phasor_mat, n_sample):
    """
    Reconstruct a time domain waveform from the harmonic phasors.

    The phasors are peak values (consistent with the PyPEEC convention).
    The waveform and its time derivative are returned.
    """

    # time samples covering a complete period of the fundamental
    t_vec = np.linspace(0.0, 1 / np.min(freq_vec), n_sample, endpoint=False)

    # sum the contributions of the different harmonics
    shape = (len(t_vec),) + phasor_mat.shape[1:]
    var = np.zeros(shape, dtype=np.float64)
    der = np.zeros(shape, dtype=np.float64)
    for freq, phasor in zip(freq_vec, phasor_mat, strict=True):
        rot = np.exp(1j * 2 * np.pi * freq * t_vec)
        rot = np.reshape(rot, (len(t_vec),) + (1,) * (phasor.ndim))
        var += np.real(rot * phasor)
        der += np.real(rot * (1j * 2 * np.pi * freq) * phasor)

    return var, der


def _get_principal_axis(var):
    """
    Project a vector waveform on the principal axis of the trajectory.

    The principal axis is the direction with the largest variation.
    For an alternating field, this projection is exact.
    For a rotating field, this projection is an approximation.
    """

    # covariance of the trajectory of the different voxels
    mat = np.einsum("tvi,tvj->vij", var, var)

    # the principal axis is the dominant eigenvector
    (_, vec) = np.linalg.eigh(mat)

    return vec[:, :, -1]


def _get_core_loss_steinmetz(spec, data_voxel, data_solution, sweep_list):
    """
    Compute the core losses with the iGSE model (local evaluation).
    """

    # extract the data
    k = spec["core"]["steinmetz"]["k"]
    alpha = spec["core"]["steinmetz"]["alpha"]
    beta = spec["core"]["steinmetz"]["beta"]
    d = data_voxel["d"]
    idx_vm = data_solution["data_init"]["idx_vm"]

    # volume of a voxel
    v_voxel = float(np.prod(d))

    # collect the flux density phasors of the different harmonics
    freq_vec = []
    phasor_list = []
    for tag in sweep_list:
        data_sweep = data_solution["data_sweep"][tag]
        freq_vec.append(data_sweep["freq"])
        phasor_list.append(np.asarray(data_sweep["field_values"]["B_m"]["var"]))

    # nothing to do without magnetic domains
    if len(idx_vm) == 0:
        return {}, np.zeros(0, dtype=np.float64)

    # reconstruct the flux density waveform of the different voxels
    freq_vec = np.array(freq_vec, dtype=np.float64)
    phasor_mat = np.array(phasor_list, dtype=np.complex128)
    n_sample = max(N_SAMPLE_PERIOD, 8 * len(freq_vec))
    (b_vec, db_vec) = _get_waveform(freq_vec, phasor_mat, n_sample)

    # project the waveform on the principal axis of the flux trajectory
    axis = _get_principal_axis(b_vec)
    b_axis = np.einsum("tvi,vi->tv", b_vec, axis)
    db_axis = np.einsum("tvi,vi->tv", db_vec, axis)

    # peak-to-peak flux density of the different voxels
    delta_b = np.max(b_axis, axis=0) - np.min(b_axis, axis=0)

    # evaluate the iGSE model for the different voxels
    k_i = _get_steinmetz_coefficient(k, alpha, beta)
    with np.errstate(divide="ignore", invalid="ignore"):
        p_density = k_i * np.mean(np.abs(db_axis) ** alpha, axis=0) * (delta_b ** (beta - alpha))
    p_density = np.nan_to_num(p_density, nan=0.0, posinf=0.0, neginf=0.0)

    # integrate the losses over the different core domains
    loss_def = {}
    for tag in ["core_leg", "core_plate"]:
        idx = np.flatnonzero(np.isin(idx_vm, data_voxel["domain_def"][tag]))
        loss_def[tag] = float(np.sum(p_density[idx]) * v_voxel)

    # peak flux density of the different voxels
    b_peak = np.max(np.abs(b_axis), axis=0)

    return loss_def, b_peak


def _get_copper_loss(spec, data_solution, sweep_list):
    """
    Sum the copper losses of the different harmonics (grouped by material).
    """

    # get the material groups
    (group_electric, _) = ptx_problem.get_material_group(spec)

    # sum the losses of the different harmonics
    loss_def = dict.fromkeys(group_electric, 0.0)
    for tag in sweep_list:
        material_losses = data_solution["data_sweep"][tag]["material_losses"]
        for name in group_electric:
            loss_def[name] += float(material_losses[name]["P_electric"])

    return loss_def


def _get_core_loss_complex(data_solution, sweep_list):
    """
    Sum the core losses obtained with the complex permeability model.
    """

    loss_def = {"core_leg": 0.0, "core_plate": 0.0}
    for tag in sweep_list:
        material_losses = data_solution["data_sweep"][tag]["material_losses"]
        for name in loss_def:
            loss_def[name] += float(material_losses[name]["P_magnetic"])

    return loss_def


def _get_component_loss(spec, data_solution, sweep_list):
    """
    Compute the losses of the lumped components (capacitors and switches).

    The lumped components are not part of the PEEC solution:
        - the terminal currents are extracted from the solution
        - the losses are computed with the equivalent series resistances
    """

    # init the results
    loss_cap = {}
    loss_switch = {}
    current_cap = {}
    current_switch = {}

    # the phasors are peak values (a factor one half is used for the power)
    for tag in spec["winding"]:
        esr = spec["capacitor"][tag]["esr"]
        r_on = spec["switch"][tag]["r_on"]
        n_cap = spec["capacitor"][tag]["n"]

        # losses of the capacitors (the current sharing is solved by the PEEC method)
        loss_cap[tag] = 0.0
        current_cap[tag] = np.zeros(n_cap, dtype=np.float64)
        for i in range(n_cap):
            for sweep in sweep_list:
                current = data_solution["data_sweep"][sweep]["source_values"]["%s_cap_%d" % (tag, i)]["I"]
                loss_cap[tag] += 0.5 * (abs(current) ** 2) * esr
                current_cap[tag][i] += 0.5 * (abs(current) ** 2)
        current_cap[tag] = np.sqrt(current_cap[tag])

        # conduction losses of the switching stage (series element)
        loss_switch[tag] = 0.0
        current_switch[tag] = 0.0
        for sweep in sweep_list:
            current = data_solution["data_sweep"][sweep]["source_values"]["%s_switch" % tag]["I"]
            loss_switch[tag] += 0.5 * (abs(current) ** 2) * r_on
            current_switch[tag] += 0.5 * (abs(current) ** 2)
        current_switch[tag] = float(np.sqrt(current_switch[tag]))

    return loss_cap, loss_switch, current_cap, current_switch


def _get_terminal(spec, layout, data_solution, sweep_list):
    """
    Extract the terminal quantities and the equivalent circuit parameters.
    """

    # extract the data
    tag_drive = spec["operating"]["drive"]

    # the fundamental is used for the equivalent circuit
    data_sweep = data_solution["data_sweep"][sweep_list[0]]
    freq = data_sweep["freq"]
    source_values = data_sweep["source_values"]

    # terminal quantities of the driven winding
    v_drive = complex(source_values["%s_switch" % tag_drive]["V"])
    i_drive = complex(source_values["%s_switch" % tag_drive]["I"])

    # the input power is summed over all the harmonics
    p_in = 0.0
    for tag in sweep_list:
        values = data_solution["data_sweep"][tag]["source_values"]["%s_switch" % tag_drive]
        p_in += 0.5 * float(np.real(complex(values["V"]) * np.conj(complex(values["I"]))))

    # impedance seen by the switching stage (loop impedance)
    z_loop = v_drive / i_drive

    # magnetomotive force balance (the residual is the magnetizing excitation)
    mmf = 0.0
    for tag in spec["winding"]:
        current = complex(source_values["%s_switch" % tag]["I"])
        mmf += current * layout["winding_def"][tag]["n_turn_total"]

    # assemble the terminal data
    terminal = {
        "freq": freq,
        "v_drive": v_drive,
        "i_drive": i_drive,
        "z_loop": z_loop,
        "r_loop": float(np.real(z_loop)),
        "l_loop": float(np.imag(z_loop) / (2 * np.pi * freq)),
        "mmf_residual": abs(mmf),
        "mmf_drive": abs(i_drive * layout["winding_def"][tag_drive]["n_turn_total"]),
        "p_in": p_in,
    }

    return terminal


def _get_flux(spec, layout, data_voxel, data_solution, sweep_list, b_peak):
    """
    Extract the flux in the center leg and compare it with the applied volt-seconds.

    This comparison is a consistency check between the field simulation
    and the analytical expectation (imposed by the applied voltage waveform).
    """

    # extract the data
    a_c = spec["core"]["a_c"]
    b_c = spec["core"]["b_c"]
    n = data_voxel["n"]
    d = data_voxel["d"]
    c = data_voxel["c"]
    center = layout["center"]
    idx_vm = data_solution["data_init"]["idx_vm"]

    # the analytical flux is imposed by the applied volt-seconds
    (phi_target, b_target) = ptx_operating.get_flux_target(spec, layout)

    # get the coordinates of the magnetic voxels
    pts = _get_voxel_coordinate(n, d, c, idx_vm)

    # find the voxels located inside the center leg
    idx_leg = np.flatnonzero(np.isin(idx_vm, data_voxel["domain_def"]["core_leg"]))
    mask = np.abs(pts[idx_leg, 0]) <= (a_c / 2)
    mask = np.logical_and(mask, np.abs(pts[idx_leg, 1] - center[1]) <= (b_c / 2))
    idx_center = idx_leg[mask]

    # get the flux of the center leg (mid-plane of the PCB stack-up)
    z_all = np.unique(pts[idx_center, 2])
    z_mid = z_all[len(z_all) // 2]
    idx_plane = idx_center[pts[idx_center, 2] == z_mid]

    # integrate the flux density over the cross-section of the center leg
    freq_vec = []
    phi_phasor = []
    for tag in sweep_list:
        data_sweep = data_solution["data_sweep"][tag]
        b_mat = np.asarray(data_sweep["field_values"]["B_m"]["var"])
        freq_vec.append(data_sweep["freq"])
        phi_phasor.append([np.sum(b_mat[idx_plane, 2]) * d[0] * d[1]])

    # the peak flux is obtained from the reconstructed waveform
    freq_vec = np.array(freq_vec, dtype=np.float64)
    phi_phasor = np.array(phi_phasor, dtype=np.complex128)
    (phi_wfm, _) = _get_waveform(freq_vec, phi_phasor, N_SAMPLE_PERIOD)
    phi_peak = float((np.max(phi_wfm) - np.min(phi_wfm)) / 2)

    # assemble the flux data
    #   - the maximum flux density is a local value (sensitive to the mesh)
    #   - the percentile is used for the saturation check (robust value)
    flux = {
        "phi_target": phi_target,
        "b_target": b_target,
        "phi_peec": phi_peak,
        "b_peec": phi_peak / (a_c * b_c),
        "b_max": float(np.max(b_peak)) if len(b_peak) > 0 else 0.0,
        "b_p99": float(np.percentile(b_peak, 99)) if len(b_peak) > 0 else 0.0,
        "ratio": phi_peak / phi_target if phi_target > 0 else np.nan,
    }

    return flux


def _get_voxel_coordinate(n, d, c, idx):
    """
    Get the coordinates of the voxel centers for the given voxel indices.
    """

    # cast the voxel data
    n = np.array(n, dtype=np.int64)
    d = np.array(d, dtype=np.float64)
    c = np.array(c, dtype=np.float64)

    # get the tensor indices
    idx_tensor = np.stack(np.unravel_index(np.asarray(idx), tuple(n), order="F"), axis=1)

    # get the coordinates (the center of the structure is the origin)
    return (c - (n * d) / 2) + d / 2 + d * idx_tensor


def get_loss(spec, layout, data_voxel, data_solution):
    """
    Extract the complete loss budget of a planar transformer design.
    """

    # check the solution
    if not data_solution["status"]:
        raise RuntimeError("invalid solver solution")

    # get the names of the harmonic sweeps
    sweep_list = [harmonic["tag"] for harmonic in ptx_operating.get_harmonic(spec)]

    # extract the different loss contributions
    loss_copper = _get_copper_loss(spec, data_solution, sweep_list)
    loss_complex = _get_core_loss_complex(data_solution, sweep_list)
    (loss_steinmetz, b_peak) = _get_core_loss_steinmetz(spec, data_voxel, data_solution, sweep_list)
    (loss_cap, loss_switch, current_cap, current_switch) = _get_component_loss(spec, data_solution, sweep_list)

    # extract the terminal quantities and the core flux
    terminal = _get_terminal(spec, layout, data_solution, sweep_list)
    flux = _get_flux(spec, layout, data_voxel, data_solution, sweep_list, b_peak)

    # sum the losses of the different physical functions
    p_winding = sum(loss_copper["%s_winding" % tag] for tag in spec["winding"])
    p_termination = sum(loss_copper["%s_termination" % tag] + loss_copper["%s_pad" % tag] for tag in spec["winding"])
    p_core = sum(loss_steinmetz.values())
    p_capacitor = sum(loss_cap.values())
    p_switch = sum(loss_switch.values())
    p_total = p_winding + p_termination + p_core + p_capacitor + p_switch

    # assemble the loss budget
    loss = {
        "p_winding": p_winding,
        "p_termination": p_termination,
        "p_core": p_core,
        "p_capacitor": p_capacitor,
        "p_switch": p_switch,
        "p_total": p_total,
        "loss_copper": loss_copper,
        "loss_core_steinmetz": loss_steinmetz,
        "loss_core_complex": loss_complex,
        "loss_capacitor": loss_cap,
        "loss_switch": loss_switch,
        "current_capacitor": {tag: value.tolist() for tag, value in current_cap.items()},
        "current_switch": current_switch,
        "terminal": terminal,
        "flux": flux,
    }

    return loss
