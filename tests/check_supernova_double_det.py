"""DWD candidate selection checks with native tracer and binary histories."""

import csv
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.supernova.double_det import search
from tools.supernova.ejecta import HEADER


class CandidateChecks(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)

    def history(self, *, x=1., temperature=3.e8, seed=None, frames=2,
                internal=0., potential=0., **binary):
        if seed is None:
            seed = {2004: .625, 6012: 0., 8016: .375, 10020: 0.}
        with (self.directory / "tracers.bin").open("wb") as stream:
            stream.write(HEADER.pack(b"O2TRAC01", 1, len(seed), 1., 1., 1.))
            np.array(list(seed), dtype="<u8").tofile(stream)
            np.array([1., *seed.values()], dtype="<f8").tofile(stream)
            for t in range(frames):
                np.array([t, x, 0., 0., 0., 0., 0., 1.e6, temperature, internal, potential],
                         dtype="<f8").tofile(stream)
        row = dict(cycle=0, time_s=0, primary_mass_g=1., primary_x=0., primary_y=0., primary_z=0.,
                   secondary_mass_g=1., secondary_x=10., secondary_y=0., secondary_z=0.)
        with (self.directory / "binary.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(row))
            writer.writeheader()
            writer.writerow(row)
            for t in range(1, frames):
                writer.writerow(dict(row, cycle=t, time_s=t, **binary))

    def helium(self, *remaining):
        steps = [dict(he4=x, c12=0., o16=1.-x, ne20=0.) for x in remaining]
        with patch("tools.supernova.double_det.postprocess", side_effect=steps):
            return list(search(self.directory))

    def test_cold_seed_validation(self):
        for seed in ({8016: math.nan}, {8016: math.inf}, {8016: -.25, 6012: 1.25},
                     {8016: .25}, {8016: 1. + 2.**-39}):
            with self.subTest(seed=seed), patch("tools.supernova.double_det.postprocess") as burn:
                self.history(temperature=5.e7, seed=seed)
                with self.assertRaisesRegex(ValueError, "tracer 0"):
                    list(search(self.directory, freeze_cold=True))
                burn.assert_not_called()

    def test_cold_sparse_skip(self):
        # The second seed lies just inside the existing 1e-12 normalization tolerance.
        for seed in ({8016: 1.}, {8016: 1., 6012: 2.**-40}):
            with self.subTest(seed=seed), patch("tools.supernova.double_det.postprocess") as burn:
                self.history(temperature=math.nextafter(3.e8, 0.), seed=seed)
                self.assertEqual(list(search(self.directory)), [])
                burn.assert_not_called()

    def test_sample_energy_signs(self):
        for temperature in (5.e7, 3.e8):
            for internal, potential in ((-1., -2.), (1., 2.)):
                with self.subTest(T=temperature, u=internal, phi=potential):
                    self.history(temperature=temperature, internal=internal, potential=potential)
                    with self.assertRaisesRegex(ValueError, "sample"):
                        self.helium(.4)

    def test_inclusive_consumption(self):
        self.history()
        self.assertEqual(self.helium(math.nextafter(.5, math.inf)), [])
        self.assertEqual(len(self.helium(math.nextafter(.5, 0.))), 1)
        self.assertEqual(self.helium(.5), [
            ("he4", 0, 1., 0., 1., 1., 0., 0., 1., 1.e6, 3.e8, .625, .5, .125, 0.)])

    def test_first_candidate_in_sliding_window(self):
        self.history(frames=8)
        # The first five intervals end above threshold. At t=6 compare to t=1.
        rows = self.helium(.6, .59, .58, .57, .55, .47, .4)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0][3:5], (1., 6.))
        self.assertEqual(rows[0][11:13], (.6, .47))

    def test_star_selection(self):
        for x in (5., 9.):
            self.history(x=x)
            self.assertEqual(self.helium(.4), [])
        self.history(primary_mass_g=0.)
        self.assertEqual(self.helium(.4), [])
        self.history(x=9., secondary_mass_g=0.)
        self.assertEqual(len(self.helium(.4)), 1)

    def test_invalid_binary(self):
        for star in ("primary", "secondary"):
            for field, value in (("mass_g", -1.), ("mass_g", math.nan), ("mass_g", math.inf),
                                 ("x", math.nan), ("z", -math.inf)):
                with self.subTest(star=star, field=field, value=value):
                    self.history(x=9., **{f"{star}_{field}": value})
                    with self.assertRaisesRegex(ValueError, f"{star} .*cycle 1"):
                        self.helium(.4)

    def test_sparse_carbon_seed(self):
        self.history(temperature=1.5e9, seed={6012: 1.})
        burned = dict(he4=0., c12=.5, o16=.25, ne20=.25)
        with patch("tools.supernova.double_det.postprocess", return_value=burned):
            row, = search(self.directory)
        self.assertEqual(row[0], "c12")
        self.assertEqual(row[11:], (1., .5, .25, .25))

    def test_sparse_replay_without_fuel(self):
        self.history(seed={8016: 1.})
        self.assertEqual(list(search(self.directory)), [])


if __name__ == "__main__":
    unittest.main()
