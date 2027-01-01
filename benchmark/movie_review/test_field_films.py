"""Small, host-only checks for the review labels and the scientific plots."""
import json
import sys
import unittest
from pathlib import Path

import numpy as np
from PIL import Image

from build import review_titles
from field_films import linework, streamlines

sys.path.insert(0, str(Path(__file__).parent/"stars"))
from oscillation import envelope


class ReviewTests(unittest.TestCase):
    def test_titles(self):
        rows = [dict(id=k, title="Old", detail="grid", revision="retain this note")
                for k in ("bsk24_1_tov", "bsk24_2_head_on", "bsk24_4_remnant",
                          "black_hole_orbit", "black_hole_orbit_n112", "black_hole_head_on")]
        keys = [r["id"] for r in rows]
        review_titles(rows)
        once = json.dumps(rows)
        review_titles(rows)
        self.assertEqual(once, json.dumps(rows))
        self.assertEqual([r["id"] for r in rows], keys)
        self.assertTrue(all(r["revision"] == "retain this note" for r in rows))
        self.assertEqual(rows[0]["title"], "Old")
        self.assertEqual(rows[1]["title"], "neutron star - neutron star · Head-on collision")
        self.assertEqual(rows[2]["title"], "NS-NS · After contact")
        self.assertIn("BSk24", rows[2]["detail"])
        self.assertEqual(rows[3]["title"], "BH-BH orbital plunge")
        self.assertIn("N112", rows[4]["title"])
        self.assertEqual(rows[5]["title"], "BH-BH head on collision")

    def test_envelope(self):
        x = np.arange(200)
        y = 1 + .001*x + .01*np.sin(x*np.pi/10)
        a, b = envelope(x, y, 0)
        self.assertAlmostEqual(a["rms"], b["rms"])
        self.assertAlmostEqual(a["peak_to_peak"], b["peak_to_peak"])
        self.assertAlmostEqual(b["mean"]-a["mean"], 10.)
        y[100:] += .01*np.sin(x[100:]*np.pi/10)
        c, d = envelope(x, y, 0)
        self.assertAlmostEqual(c["rms"]*2, d["rms"])
        with self.assertRaises(ValueError):
            envelope(x, y, 160)

    def test_overlays(self):
        image = Image.new("RGB", (81, 81))
        l = np.ones((4, 4), dtype=int)
        l[:2] = 0
        linework(image, l, 1)
        self.assertNotEqual(image.getpixel((20, 10)), (0, 0, 0))
        self.assertEqual(image.getpixel((20, 60)), (0, 0, 0))
        l[0, 1] = 1
        with self.assertRaises(ValueError):
            linework(image, l, 1)
        with self.assertRaises(ValueError):
            streamlines(image, np.zeros_like(l), l)
        streamlines(image, np.ones_like(l), np.ones_like(l))


if __name__ == "__main__":
    unittest.main()
