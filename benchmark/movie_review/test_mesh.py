"""Checks for solver leaf provenance, matching movie pairs and analytical guides."""

import sys
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from PIL import Image

from adaptive import _overlay, _read, render
from build import HERE, assemble
from mesh_movies import geometry, layers, stamps
from radiation_comparisons import _chart, _cold_cells, shell_radius

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import physical_constants as pc


class MeshTests(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.folder = Path(workspace.name)

    def test_recorded_leaf_faces(self):
        field = np.ones((3, 4, 4), dtype="<f4")
        field[2, :2, :2] = 0
        row = dict(time="0.5", frame="1", level0=4, level1=12)
        path = self.folder/"test.1.xy.bin"

        def read():
            path.write_bytes(np.float64(.5).tobytes()+field.tobytes())
            return _read(self.folder, "test", row, 4, 1)

        _, level, counts = read()
        self.assertEqual(list(counts), [4, 12])
        overlay = np.asarray(_overlay(level, 1, np.arange(40)//10))
        # The coarse quadrant is lower left on screen. Its interior has no
        # false boundary at x=10. The upper half resolves each fine cell.
        self.assertEqual(overlay[35, 10, 3], overlay[35, 9, 3])
        self.assertGreater(overlay[5, 10, 3], overlay[5, 9, 3])
        self.assertGreater(overlay[35, 20, 3], overlay[5, 10, 3])
        self.assertLess(overlay[:, :, 3].max(), 255)
        field[2, 0, 0] = 1
        field[2, 3, 3] = 0
        with self.assertRaisesRegex(ValueError, "Misaligned"):
            read()
        field[2, 0, 0] = .5
        with self.assertRaisesRegex(ValueError, "Invalid"):
            read()

    def test_truncated_run(self):
        (self.folder/"current_sheet_amr.csv").write_text("time\n0\n1\n")
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            render(self.folder, "current_sheet_amr", self.folder, self.folder)
        with self.assertRaisesRegex(ValueError, "Unmatched times"):
            stamps(self.folder, "noh_corner", 2)

    def test_fixed_grid_coverage(self):
        for film in json.loads((HERE/"catalog.json").read_text())["movies"]:
            name = film["id"]
            if name.startswith("mms_"):
                with self.assertRaises(ValueError):
                    geometry(name)
                continue
            for x, y, w, h, nx, ny in geometry(name):
                self.assertTrue(x >= 0 and y >= 0 and w > 0 and h > 0 and nx > 0 and ny >= 0)
        blank = Image.new("RGB", (1280, 720))
        grid = next(layers(self.folder, "dark_matter_wave", 1280, 720, 2, [blank]))
        self.assertIsNone(grid.crop((715, 154, 1167, 606)).getbbox())
        self.assertIsNotNone(grid.crop((85, 154, 537, 606)).getbbox())

    def test_analytical_limits(self):
        for n, dim in [(144, 2), (64, 3)]:
            _, density = _cold_cells(n, dim, .6)
            np.testing.assert_allclose(density[:5], 4**dim)
            self.assertLess(density[-1], 4**dim)
            np.testing.assert_allclose(_cold_cells(n, dim, 0)[1], 1)
        times = np.linspace(0., .125, 31)
        r = shell_radius(times)
        self.assertEqual(r[0], 1.)
        self.assertTrue(np.all(np.diff(r) > 0.))
        u = np.sqrt(r-1.)
        length = 5*pc.PARSEC
        k = 2.e42*20 / (4*np.pi*length*pc.SPEED_OF_LIGHT)
        np.testing.assert_allclose(u*np.sqrt(r)+np.arcsinh(u), np.sqrt(2*k)*times/2.e5)
        with self.assertRaises(ValueError):
            _chart("sample", "", "", "", [0., 1.], [1., np.nan], [])

    def test_unmatched_timing_cannot_replace_a_review(self):
        folder = self.folder
        grid = folder/"mesh"
        grid.mkdir()
        name = "noh_corner"
        for d in (folder, grid):
            (d/(name+".mp4")).write_bytes(b"video")
            (d/(name+".png")).write_bytes(b"poster")
        (grid/(name+".json")).write_text('{"meshNote": "Grid"}')
        page = folder/"review.html"
        timing = dict(seconds=1., width=200, height=200, fps="9/1", frames=9)
        with patch("build.inspect", return_value=timing):
            assemble(page, [folder], mesh=grid)
        before = page.read_text()
        self.assertIn('id="grid-noh_corner"', before)
        for mismatch in [dict(frames=8), dict(fps="10/1"), dict(seconds=.9)]:
            with patch("build.inspect", side_effect=[timing, {**timing, **mismatch}]):
                with self.assertRaisesRegex(ValueError, "Timing mismatch"):
                    assemble(page, [folder], mesh=grid)
            self.assertEqual(before, page.read_text())


if __name__ == "__main__":
    unittest.main()
