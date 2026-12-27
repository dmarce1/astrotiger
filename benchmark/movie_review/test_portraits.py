"""Scalar, grid and recording checks for the two solver portraits."""

from pathlib import Path
import tempfile
import unittest

import numpy as np

import gresho
import puncture
from make_puncture import instrument
from adaptive import revision


class PortraitTests(unittest.TestCase):
    def test_stationary_profile(self):
        r = np.array([0., .1, .2, .3, .4, .7])
        np.testing.assert_allclose(gresho.exact(r), [0, .5, 1., .5, 0, 0])

    def test_leaf_weight_and_sign(self):
        # Replace four fine cells in one quadrant by a single coarse value.
        level = np.ones((4, 4), dtype=np.uint8)
        level[:2, :2] = 0
        y, x = (np.indices(level.shape) + .5)/4 - .5
        x[:2, :2] = y[:2, :2] = -.25
        r, v, area, cut = gresho.leaves(np.array([-y, x]), level, 1)
        np.testing.assert_allclose(v, r, atol=1.e-15)
        self.assertEqual(len(v), 13)
        self.assertEqual(area.sum(), 1)
        self.assertEqual(area[0], .25)
        self.assertTrue(np.all(np.diff(r[cut]) > 0))
        self.assertEqual(cut.sum(), 2)

    def test_paths_use_both_frames_and_wrap(self):
        velocity = np.ones((2, 8, 8))
        velocity[1] *= -1
        pos = np.array([[.96], [.125]])
        step = gresho.advect(pos, velocity*0, velocity, .125)
        np.testing.assert_allclose(step, [[.0225], [.0625]])
        y, x = (np.indices((16, 16)) + .5)/16 - .5
        velocity = np.array([-y, x])
        pos = np.array([[.75], [.5]])
        step = gresho.advect(pos, velocity, velocity, .01)
        np.testing.assert_allclose(step, .5+.25*np.array([[np.cos(.01)], [np.sin(.01)]]),
                                   rtol=0, atol=1.e-12)

    def test_hybrid_mesh_and_reference(self):
        z, r, core = puncture.geometry(12)
        self.assertAlmostEqual(z, 1/14)
        self.assertEqual(core.sum(), 42**2)
        self.assertEqual(core.shape, (84, 84))
        self.assertAlmostEqual(r.min(), np.sqrt(3)/14)
        self.assertAlmostEqual(puncture.analytic(.5), .25)
        grid = np.asarray(puncture.overlay(core))
        self.assertEqual(grid[9, 6, 3], 0)  # no false FD line in DG
        self.assertGreater(grid[9, 42, 3], 0)
        self.assertGreater(grid[250, 246, 3], 0)
        self.assertEqual(grid[250, 247, 3], 0)
        self.assertLess(grid[..., 3].max(), 255)
        with self.assertRaises(ValueError):
            puncture.geometry(6)

    def test_puncture_input(self):
        _, r, core = puncture.geometry(4)
        lapse = puncture.analytic(r)
        row = dict(t="0", step="0", min_lapse=lapse.min(), max_abs_K=0)
        data = np.stack([lapse, np.zeros_like(r), np.where(core, 7, 4)])
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)
            binary = path/"puncture.0.xy.bin"

            def write(t):
                binary.write_bytes(np.array([t], dtype="<f8").tobytes()+data.astype("<f8").tobytes())

            write(0.)
            np.testing.assert_array_equal(puncture.read(path, row, core), lapse)
            write(.5)
            with self.assertRaisesRegex(ValueError, "timestamp"):
                puncture.read(path, row, core)
            data[2, 0, 0] = 7
            write(0.)
            with self.assertRaisesRegex(ValueError, "recorded mesh"):
                puncture.read(path, row, core)

    def test_provenance(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            (base/"revision").write_text("unknown")
            with self.assertRaises(ValueError):
                revision(base/"g24")
            (base/"revision").write_text("01ab"*10+"\n")
            self.assertEqual(revision(base/"g24"), "01ab01ab")

    def test_capture_sites(self):
        source = (Path(__file__).resolve().parents[2]/"src/schwarzschild_puncture.cpp").read_text()
        patched = instrument(source)
        self.assertEqual(patched.count("capture(mesh, u, result);"), 2)
        with self.assertRaises(ValueError):
            instrument(source.replace("record(*history, result);", "", 1))


if __name__ == "__main__":
    unittest.main()
