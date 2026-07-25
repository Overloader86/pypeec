"""
Test the planar transformer design toolkit (examples/planar_transformer).

Only the specification, the layout, and the mesher are tested.
The solver is not called (the runtime would be excessive for a test).

These tests are regression tests for the geometrical pitfalls of the
voxel discretization (unresolved clearances and shorted turns).
"""

__license__ = "Mozilla Public License Version 2.0"

import os.path
import sys
import unittest
import warnings

import scilogger
import scisave

# crash on warnings and ignore deprecation
warnings.filterwarnings("error")
warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=PendingDeprecationWarning)

# disable logging
scilogger.disable()

# get the path of the toolkit
PATH_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PATH_TOOLKIT = os.path.join(PATH_ROOT, "examples", "planar_transformer")

# make the toolkit importable
sys.path.insert(0, PATH_TOOLKIT)

from ptx import geometry as ptx_geometry  # noqa: E402
from ptx import layout as ptx_layout  # noqa: E402
from ptx import spec as ptx_spec  # noqa: E402
from ptx.spec import SpecError  # noqa: E402


def _get_data_spec():
    """
    Load the reference design specification.
    """

    return scisave.load_config(os.path.join(PATH_TOOLKIT, "config", "design.yaml"))


class TestPlanarTransformerSpec(unittest.TestCase):
    """
    Test the resolution and the checks of the design specification.
    """

    def test_reference(self):
        """
        The reference design should be feasible and fit inside the envelope.
        """

        spec = ptx_spec.get_spec(_get_data_spec())

        self.assertLessEqual(spec["stack"]["lz_used"], spec["envelope"]["lz"], msg="the height budget is exceeded")
        self.assertGreater(spec["stack"]["t_plate"], 0.0, msg="the core plates are vanishing")
        self.assertGreater(spec["core"]["w_out"], 0.0, msg="the outer legs are vanishing")

    def test_unresolved_clearance(self):
        """
        A clearance that is not resolved by the voxels should be rejected.

        An unresolved clearance is merging the adjacent turns during the
        voxelization (the winding is silently shorted).
        """

        data_spec = _get_data_spec()
        data_spec["pcb"]["gap_trace"] = 0.5 * data_spec["mesh"]["dx"]

        with self.assertRaises(SpecError):
            ptx_spec.get_spec(data_spec)

    def test_height_budget(self):
        """
        A design without any remaining height for the core plates should be rejected.
        """

        data_spec = _get_data_spec()
        data_spec["pcb"]["n_cu"] = 16

        with self.assertRaises(SpecError):
            ptx_spec.get_spec(data_spec)

    def test_odd_layer_count(self):
        """
        A series winding with an odd number of layers should be rejected.

        With an odd number of layers, one external terminal is buried
        at the inner radius and cannot be routed out.
        """

        data_spec = _get_data_spec()
        data_spec["winding"]["pri"]["layer"] = [0]
        data_spec["winding"]["sec"]["layer"] = [1, 2, 3]
        data_spec["winding"]["sec"]["connection"] = "series"

        spec = ptx_spec.get_spec(data_spec)
        with self.assertRaises(SpecError):
            ptx_layout.get_layout(spec)


class TestPlanarTransformerLayout(unittest.TestCase):
    """
    Test the layout derived from the design specification.
    """

    def setUp(self):
        """
        Resolve the reference design.
        """

        self.spec = ptx_spec.get_spec(_get_data_spec())
        self.layout = ptx_layout.get_layout(self.spec)

    def test_radial_build(self):
        """
        The turns should fill the winding window without overlapping.

        A spiral contains one more trace than the number of turns
        (the spiral starts and ends at the same perimeter position).
        """

        gap_trace = self.spec["pcb"]["gap_trace"]

        for tag, winding in self.layout["winding_def"].items():
            n_turn = self.spec["winding"][tag]["n_turn"]
            w_trace = winding["w_trace"]

            # the traces should be resolved by the voxel structure
            self.assertGreaterEqual(w_trace, 1.5 * self.spec["mesh"]["dx"], msg="unresolved trace: %s" % tag)

            # the radial build should match the winding window
            if winding["style"] == "ring":
                build = w_trace
            else:
                build = (n_turn + 1) * w_trace + n_turn * gap_trace
            self.assertAlmostEqual(build, self.layout["w_build"], msg="invalid radial build: %s" % tag)

            # the clearance between the turns should be preserved
            if winding["style"] == "spiral":
                self.assertAlmostEqual(winding["pitch"] - w_trace, gap_trace, msg="invalid inter-turn clearance: %s" % tag)

    def test_turn_count(self):
        """
        The number of turns should match the specification.
        """

        for tag, winding in self.layout["winding_def"].items():
            n_turn = self.spec["winding"][tag]["n_turn"]
            n_layer = len(self.spec["winding"][tag]["layer"])

            if winding["style"] == "ring":
                # a ring is slightly shorter than a complete turn (terminal notch)
                self.assertLess(winding["n_turn_total"], 1.0, msg="invalid turn count: %s" % tag)
                self.assertGreater(winding["n_turn_total"], 0.8, msg="invalid turn count: %s" % tag)
            else:
                # the layers are chained in series (plus the terminal breakout)
                self.assertAlmostEqual(winding["n_turn_total"], n_layer * n_turn, delta=0.2, msg="invalid turn count: %s" % tag)

    def test_ring_notch(self):
        """
        The notch of a ring winding should not be closed by the trace ends.

        The traces are buffered with round caps. Without the corresponding
        correction, the ring is a shorted turn cancelling the core flux.
        """

        gap_trace = self.spec["pcb"]["gap_trace"]

        for tag, winding in self.layout["winding_def"].items():
            if winding["style"] != "ring":
                continue

            # the copper of the ring is the polyline expanded by half a trace width
            for coord in winding["path_def"].values():
                start = coord[0]
                end = coord[-1]
                distance = ((start[0] - end[0]) ** 2 + (start[1] - end[1]) ** 2) ** 0.5
                self.assertGreaterEqual(distance, gap_trace, msg="the ring notch is closed: %s" % tag)


class TestPlanarTransformerLoss(unittest.TestCase):
    """
    Test the core loss model used for the post-processing.
    """

    def test_steinmetz_sinusoidal(self):
        """
        The iGSE model should reproduce the Steinmetz equation for a sinusoidal flux.

        This is the definition of the iGSE normalization coefficient.
        """

        import numpy as np

        from ptx import loss as ptx_loss

        # Steinmetz parameters and sinusoidal excitation
        (k, alpha, beta) = (0.9, 1.45, 2.60)
        (freq, b_peak) = (500e3, 0.1)

        # reconstruct the waveform of a single voxel
        freq_vec = np.array([freq])
        phasor_mat = np.array([[[b_peak, 0.0, 0.0]]], dtype=complex)
        (b_vec, db_vec) = ptx_loss._get_waveform(freq_vec, phasor_mat, 4096)

        # evaluate the iGSE model
        axis = ptx_loss._get_principal_axis(b_vec)
        b_axis = np.einsum("tvi,vi->tv", b_vec, axis)
        db_axis = np.einsum("tvi,vi->tv", db_vec, axis)
        delta_b = np.max(b_axis, axis=0) - np.min(b_axis, axis=0)
        k_i = ptx_loss._get_steinmetz_coefficient(k, alpha, beta)
        p_igse = k_i * np.mean(np.abs(db_axis) ** alpha, axis=0) * (delta_b ** (beta - alpha))

        # compare with the Steinmetz equation
        p_steinmetz = k * (freq**alpha) * (b_peak**beta)
        self.assertAlmostEqual(float(p_igse[0]) / p_steinmetz, 1.0, places=4, msg="invalid iGSE normalization")


class TestPlanarTransformerMesher(unittest.TestCase):
    """
    Test the voxel structure created for the reference design.
    """

    def test_mesher(self):
        """
        The voxel structure should contain three insulated connected components.

        The components are the core, the primary circuit, and the secondary circuit.
        A different number of components indicates a short circuit or a broken
        connection (unresolved vias or clearances).
        """

        import pypeec

        spec = ptx_spec.get_spec(_get_data_spec())
        layout = ptx_layout.get_layout(spec)
        data_geometry = ptx_geometry.get_geometry(spec, layout)

        # the mesher is checking the integrity of the structure
        data_voxel = pypeec.run_mesher_data(data_geometry)

        # the core and the two windings are insulated from each other
        self.assertEqual(len(data_voxel["component_def"]), 3, msg="invalid number of connected components")

        # all the domains should contain voxels
        for tag, idx in data_voxel["domain_def"].items():
            self.assertGreater(len(idx), 0, msg="empty domain: %s" % tag)


if __name__ == "__main__":
    unittest.main()
