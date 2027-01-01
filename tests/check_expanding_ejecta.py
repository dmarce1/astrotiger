"""Controlled free expansion, binding and two successive homology checks."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.supernova.ejecta import HEADER, History, remap
from tools.supernova.expansion import assess


binary = sys.argv.pop(1) if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else None


class Expansion(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)/"test.bin"
        self.options = dict(origin=[3.e7, 4.e7, -5.e7], bulk=[3.e6, -1.e6, 8.e6], explosion_s=7.)
        self.times = np.array([87., 97., 105., 107.])
        self.seeds = np.array([[2.e30, .2, .8], [1.e30, .9, .1], [1.e29, .5, .5]])
        self.rows = np.empty((len(self.times), 3, 10))
        for t, frame in zip(self.times, self.rows):
            age = t - 7
            frame[:, 3:6] = self.options["bulk"] + np.array([[0., 1.e9, 0.], [-8.e8, 0., 0.], [0.]*3])
            frame[:, :3] = self.options["origin"] + age*frame[:, 3:6]
            frame[:, 6] = (100/age)**3
            frame[:, 7:10] = 8.e6, 1.e14, -2.e14
            frame[-1, 6] = 8.e4

    def history(self):
        with self.path.open("wb") as stream:
            stream.write(HEADER.pack(b"O2TRAC01", 3, 2, 1.e6, 1.e8, 100.))
            np.array([8016, 28056], dtype="<u8").tofile(stream)
            self.seeds.astype("<f8").tofile(stream)
            for t, frame in zip(self.times, self.rows):
                np.array(t, dtype="<f8").tofile(stream)
                frame.astype("<f8").tofile(stream)
        return History(self.path)

    def test_matches_replay(self):
        self.rows[-1, 0, 4] += 1.e7
        h = self.history()
        result = assess(h, **self.options)
        json.dumps(result, allow_nan=False)
        self.assertTrue(result["passed_tighter"])
        a, b = result["intervals"]
        self.assertEqual([a["prior_age_s"], a["age_s"], b["prior_age_s"], b["age_s"]],
                         [80., 90., 90., 100.])
        self.assertEqual(b["fastest_id"], 0)
        model = remap(h.times, h, [0., 9.e8, 2.e9], **self.options, freeze_cold=True)
        for name, value in b["metrics"].items():
            self.assertAlmostEqual(value, model.diagnostics[name])
        for name in ("unbound_g", "bound_g", "kinetic_erg", "vmax_cm_s"):
            self.assertAlmostEqual(b[name]/model.diagnostics[name], 1.)
        self.assertAlmostEqual(model.bound_g["ni56"]/5.e28, 1.)

    def test_large_epoch(self):
        epoch = float(2**50)
        self.options["explosion_s"] = epoch
        self.times = epoch + np.array([1., 2., 2.5, 2.75])
        a, b = assess(self.history(), **self.options)["intervals"]
        # Rounded absolute cutoff is 2.5, but the gap would only be 0.25.
        self.assertEqual([a["prior_age_s"], a["age_s"], b["prior_age_s"], b["age_s"]],
                         [1., 2., 2., 2.75])

    def test_fixed_width_epoch(self):
        # The epoch fits float32 exactly, but the individual sample times do not.
        epoch = np.float32(2.**32)
        self.times += float(epoch) - self.options["explosion_s"]
        self.options["explosion_s"] = epoch
        h = self.history()
        with self.subTest(operation="assess"):
            a, b = assess(h, **self.options)["intervals"]
            self.assertEqual((a["prior_age_s"], a["age_s"], b["age_s"]), (80., 90., 100.))
        with self.subTest(operation="remap"):
            model = remap(h.times, h, [0., 9.e8, 2.e9], **self.options, freeze_cold=True)
            self.assertEqual((model.diagnostics["prior_age_s"], model.age_s), (90., 100.))

    def at_energy_ratio(self, ratio):
        # One unbound tracer and powers of two keep the measured ratio exact.
        speed = 2.**29
        self.times = np.array([1., 2., 4.])
        self.seeds[:, 0] = 1.
        self.rows = np.zeros((3, 3, 10))
        self.rows[:, :, 6] = [[64.], [8.], [1.]]
        self.rows[:, :, 7] = 1.e6
        self.rows[:, 0, 0] = speed*self.times
        self.rows[:, 0, 3] = speed
        self.rows[:, 0, 8] = .5*speed**2*ratio
        self.rows[:, 1:, 9] = -1.
        return self.history()

    def test_assess_tolerance(self):
        limit = 2.**-4
        options = dict(origin=[0.]*3, bulk=[0.]*3, explosion_s=0.)
        for boundary in (limit, limit/2):
            for ratio in (boundary, float(np.nextafter(boundary, np.inf))):
                h = self.at_energy_ratio(ratio)
                reference = assess(h, tolerance=limit, **options)
                self.assertEqual(reference["intervals"][-1]["metrics"]["internal_to_kinetic"], ratio)
                self.assertIs(reference["passed"], ratio <= limit)
                self.assertIs(reference["passed_tighter"], ratio <= limit/2)
                for dtype in (np.float16, np.float32, np.float64):
                    result = assess(h, tolerance=dtype(limit), **options)
                    with self.subTest(ratio=ratio, dtype=dtype):
                        self.assertEqual(result, reference)
                    with self.subTest(json=ratio, dtype=dtype):
                        self.assertEqual(json.dumps(result, allow_nan=False), json.dumps(reference, allow_nan=False))

    def test_remap_tolerance(self):
        limit = 2.**-4
        for ratio in (limit, float(np.nextafter(limit, np.inf))):
            h = self.at_energy_ratio(ratio)
            for dtype in (float, np.float16, np.float32, np.float64):
                with self.subTest(ratio=ratio, dtype=dtype):
                    args = (h.times, h, [0., 2.**29])
                    if ratio == limit:
                        model = remap(*args, tolerance=dtype(limit), freeze_cold=True)
                        self.assertEqual(model.diagnostics["internal_to_kinetic"], ratio)
                    else:
                        with self.assertRaisesRegex(ValueError, "free expansion"):
                            remap(*args, tolerance=dtype(limit), freeze_cold=True)

    def test_single_precision_budget(self):
        # Each mass and specific energy fits in float32, but their product does not.
        seeds = self.seeds.astype(np.float32)
        seeds[:, 1:] = .5
        rows = self.rows.astype(np.float32)
        reference = assess(SimpleNamespace(times=self.times, seeds=seeds.astype(float),
                                           rows=rows.astype(float)), **self.options)
        for data in (rows, rows.astype(float)):
            with self.subTest(row_dtype=data.dtype):
                actual = assess(SimpleNamespace(times=self.times, seeds=seeds, rows=data),
                                **self.options)
                self.assertEqual(json.dumps(actual, allow_nan=False), json.dumps(reference))

    def test_single_precision_seeds(self):
        seeds = self.seeds.astype(np.float32)
        seeds[:, 1:] = .5
        seeds[0, 1:] = 1., 2.**-26  # Sums to one only if rounded in float32.
        h = SimpleNamespace(times=self.times, seeds=seeds, rows=self.rows)
        with self.assertRaisesRegex(ValueError, "seed mass or composition"):
            assess(h, **self.options)

    def test_single_precision_dilution(self):
        times = np.array([1., 2., 6.])
        rows = np.zeros((3, 1, 10), dtype=np.float32)
        rows[:, 0, 0], rows[:, 0, 3] = times * 2.**26, 2.**26
        rows[:, 0, 6], rows[:, 0, 7] = [21.6, 2.7, .1], 1.e6
        h = SimpleNamespace(times=times, seeds=np.array([[1., 1.]]), rows=rows)
        options = dict(explosion_s=0., origin=[0.]*3, bulk=[0.]*3, tolerance=1.e-10)
        # The represented densities do not obey the exact factor of 27.
        result = assess(h, **options)
        h.rows = rows.astype(float)
        reference = assess(h, **options)
        self.assertFalse(reference["passed"])
        self.assertEqual(result, reference)

    def test_single_precision_time(self):
        # Rounding the explosion time to the sample dtype erases the first age.
        epoch = 1. - 2.**-26
        times = np.array([1., 2., 4.], dtype=np.float32)
        ages = times.astype(float) - epoch
        rows = np.zeros((3, 1, 10))
        rows[:, 0, 0], rows[:, 0, 3] = ages * 2.**26, 2.**26
        rows[:, 0, 6], rows[:, 0, 7] = ages**-3, 1.e6
        h = SimpleNamespace(times=times, seeds=np.array([[1., 1.]]), rows=rows)
        result = assess(h, explosion_s=epoch, origin=[0.]*3, bulk=[0.]*3)
        self.assertTrue(result["passed_tighter"])
        self.assertEqual(result["intervals"][0]["prior_age_s"], ages[0])

    def test_first_interval_can_fail(self):
        self.rows[0, :2, 6] /= 1.04
        result = assess(self.history(), **self.options)
        self.assertTrue(result["passed"])
        self.assertFalse(result["passed_tighter"])
        self.assertAlmostEqual(result["intervals"][0]["metrics"]["density_scaling_error"], .04)
        self.rows[0, 0, 3] += 3.e8
        self.assertFalse(assess(self.history(), **self.options)["passed"])

    def test_ambiguous_binding_roundoff(self):
        # One bound tracer can become unbound when thermal energy is included.
        # Cover either large term cancelling gravity, and exact zero energy.
        self.seeds[:, 0] = 1.
        speed = 2.**28
        binding = 0.5*speed**2
        for v, thermal, ambiguous in ((1., binding, True), (0., binding, False),
                                      (1., np.nextafter(binding, 0.), False),
                                      (speed, .5, True), (speed, 0., False),
                                      (4., binding - 8., False)):
            self.rows[:, 2, 3] = self.options["bulk"][0] + v
            self.rows[:, 2, 8:] = thermal, -binding
            h = self.history()
            expected = 1./3 if ambiguous else 0.
            with self.subTest(method="assess", v=v, thermal=thermal):
                result = assess(h, **self.options)
                self.assertEqual(result["passed"], not ambiguous)
                for interval in result["intervals"]:
                    self.assertEqual(interval["metrics"]["ambiguous_fraction"], expected)
            with self.subTest(method="remap", v=v, thermal=thermal):
                args = (h.times, h, [0., 2.e9])
                model = remap(*args, **self.options, tolerance=.5, freeze_cold=True)
                self.assertEqual(model.diagnostics["ambiguous_fraction"], expected)
                if ambiguous:
                    with self.assertRaisesRegex(ValueError, "free expansion"):
                        remap(*args, **self.options, freeze_cold=True)

    def test_binding_and_energy(self):
        self.rows[0, 2, 3] += 1.e8
        self.rows[1, 2, 8] = 3.e14
        result = assess(self.history(), **self.options)
        for name in "changed_binding_fraction", "ambiguous_fraction":
            self.assertAlmostEqual(result["intervals"][0]["metrics"][name], 1./31)
        self.assertFalse(result["passed_tighter"])
        self.rows[-1, 0, 8] = 2.e17
        self.assertFalse(assess(self.history(), **self.options)["passed"])
        self.rows[-1, 0, 8:] = 1.e14, -1.e17
        self.assertFalse(assess(self.history(), **self.options)["passed"])

    def test_reject(self):
        for col, value in [(1, -1.e11), (4, np.inf), (6, 0.), (7, -1.), (8, -1.), (9, 1.)]:
            before = self.rows[-1, 0, col]
            self.rows[-1, 0, col] = value
            with self.subTest(col=col), self.assertRaises(ValueError):
                assess(self.history(), **self.options)
            self.rows[-1, 0, col] = before
        with self.assertRaises(ValueError):
            assess(self.history(), **self.options, intervals=3)
        self.seeds[1, 1] = .6
        with self.assertRaises(ValueError):
            assess(self.history(), **self.options)

    @unittest.skipUnless(binary, "pass the native test executable to exercise the solver")
    def test_native(self):
        out = self.path.parent/"native"
        subprocess.run([binary, str(out)], check=True)
        for left, right in (("shock", "restart"), ("growing", "resumed")):
            self.assertEqual((out/(left+".bin")).read_bytes(), (out/(right+".bin")).read_bytes())
        options = dict(explosion_s=0., origin=[0.]*3, bulk=[0.]*3)
        for name, reference in (("growing", "fixed"), ("shock", "control")):
            h, ctrl = (History(out/(s+".bin")) for s in (name, reference))
            np.testing.assert_array_equal(h.times, ctrl.times)
            np.testing.assert_array_equal(h.seeds, ctrl.seeds)
            self.assertEqual(h.units, (1.e6, 1.e8, 40.))
            self.assertEqual(h.rows.shape[1:], (3, 10))
            self.assertTrue(np.isfinite(h.rows).all())
            self.assertTrue((h.rows[:, :, 7] > 0).all())
            # Compare positions and velocities in absolute physical units
            # near zero. Compare density, T, e and full Phi separately.
            np.testing.assert_allclose(h.rows[:, :, :6], ctrl.rows[:, :, :6], rtol=.001, atol=1.e3)
            np.testing.assert_allclose(h.rows[:, :, 6:9], ctrl.rows[:, :, 6:9], rtol=.001)
            np.testing.assert_allclose(h.rows[:, :, 9], ctrl.rows[:, :, 9], rtol=.05)
            if name == "growing":
                np.testing.assert_allclose(h.times, [.60, .70, .90, 1.05, 1.25])
                np.testing.assert_allclose(h.rows[:, 0, 0], 2.e9*h.times)
                self.assertGreater(h.rows[-1, 0, 0], 2.e9)
                for run in h, ctrl:
                    result = assess(run, **options)
                    print(json.dumps(result, allow_nan=False))
                    self.assertTrue(result["passed_tighter"])
                    for item in result["intervals"]:
                        self.assertEqual(item["bound_g"], 1.e31)
                        self.assertAlmostEqual(item["unbound_g"]/3.e30, 1.)
            else:
                np.testing.assert_allclose(h.times, [0., 1.e-4, 2.e-4])


if __name__ == "__main__":
    unittest.main()
