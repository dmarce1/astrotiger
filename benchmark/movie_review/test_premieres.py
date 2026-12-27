"""Small offline checks for review assembly and movie data validation."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from build import HERE, assemble
from fold import _series
from gravity_films import history
from slices import encode
from wavefronts import records


class Gallery(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)

    def test_independent_decisions(self):
        catalog = json.loads((HERE / "catalog.json").read_text())
        ideas = {a["id"] for a in catalog["ideas"]}
        films = {f["idea"]: f["id"] for f in catalog["movies"] if "idea" in f}
        self.assertEqual(ideas - set(films), {"sedov_front", "jeans_pair", "alfven_turn"})
        self.assertTrue(set(films) <= ideas)
        self.assertFalse(set(films.values()) & ideas)
        self.assertEqual(len(films), len(set(films.values())))
        name = films["fold"]
        for ext in ("png", "mp4"):
            (self.d / f"{name}.{ext}").write_bytes(b"media")
        notes = self.d / "notes.json"
        notes.write_text(json.dumps({name: "Slow down </script>"}))
        picks = self.d / "picks.json"
        picks.write_text(json.dumps({"fold": "Make it"}))
        page = self.d / "review.html"
        with patch("build.inspect", return_value={}):
            assemble(page, [self.d], notes, picks)
            first = page.read_text()
            self.assertIn('"selection": "Make it"', first)
            self.assertIn(r"Slow down \u003c/script>", first)
            picks.write_text(json.dumps({"fold": "Revise"}))
            with self.assertRaises(ValueError):
                assemble(page, [self.d], notes, picks)
            self.assertEqual(first, page.read_text())

    def test_movie_time_checks(self):
        def consume(out, images):
            list(images)
        with patch("slices.encode_images", side_effect=consume):
            for times in ((.2, 1.), (0., .8), ()):
                with self.assertRaises(ValueError):
                    encode(None, ((t, None) for t in times), lambda t, frame: None, 1.)

    def test_wave_truncation(self):
        (self.d / "mach16.bin").write_bytes(b"")
        with self.assertRaises(ValueError):
            list(records(self.d, "mach", 16, 12, .2))

    def test_crossing_required(self):
        n = 8
        with (self.d / "fold.bin").open("wb") as stream:
            stream.write(b"ATFOLD01")
            np.array([8, n], dtype="<u4").tofile(stream)
            for t in [0., 5.8]:
                np.array([t, .1], dtype="<f8").tofile(stream)
                np.repeat(np.arange(n, dtype="<f4"), n).tofile(stream)
                np.zeros(n*n+n, dtype="<f4").tofile(stream)
        with self.assertRaisesRegex(ValueError, "reversal"):
            _series(self.d)

    def test_unfinished_binary_history(self):
        (self.d / "control.csv").write_text("step,time,n\n0,0,64\n1,0.01,64\n2,0.02,64\n")
        with self.assertRaises(ValueError):
            history(self.d, "control", 64, .04)


if __name__ == "__main__":
    unittest.main()
