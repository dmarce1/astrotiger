"""End-to-end transfer checks. Pass the native tracer test executable."""

import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.supernova.ejecta import Ejecta, History, Trace, remap, replay
from tools.supernova.example import SUN, fixture, write
from tools.supernova.transport import C, line_847


class Pipeline(unittest.TestCase):
    def test_native(self):
        with tempfile.TemporaryDirectory() as scratch:
            subprocess.run([str(binary), scratch], check=True)
            path = Path(scratch)
            direct = path/"direct.bin"
            self.assertEqual(direct.read_bytes(), (path/"resumed.bin").read_bytes())
            with self.assertRaises(ValueError):
                History(path/"partial.bin")
            sample = History(direct)
            self.assertEqual(sample.units, (2.e7, 2.e8, 1.e-6))
            np.testing.assert_allclose(sample.times, [0., 1.e-8, 2.e-8], rtol=1.e-15)
            self.assertEqual(sample.rows.shape, (3, 8, 10))
            for i, particle in enumerate(sample):
                self.assertEqual(i, particle.id)
                self.assertEqual(particle.mass, 1.e13)
                self.assertAlmostEqual(particle.initial["he4"], .98)
                self.assertAlmostEqual(particle.initial["c12"], .02)
                r = particle.rows
                np.testing.assert_allclose(r[:, 0], (50 if i >= 4 else -50) + np.arange(3))
                np.testing.assert_allclose(r[:, 3], 1.e8)
                np.testing.assert_allclose(r[:, 6], 1.e7)
                self.assertAlmostEqual(r[0, 7] / 1.e9, 1., places=10)
                # docs/NUCLEAR.md reference, first 10 ns of actual aprox13 burn.
                self.assertAlmostEqual(r[1, 7] - r[0, 7], 105339., delta=3.)
                self.assertAlmostEqual((r[1, 8]-r[0, 8])/7.77745e12, 1., delta=2.e-5)
                self.assertAlmostEqual(r[2, 9]/4.e16, -.25-i/128)
            # After refinement the first tracer is in fine cell (1,1,1).
            self.assertAlmostEqual(sample.rows[1, 0, 9]/4.e16, -.25-21/128)
            y = replay(sample.times, next(iter(sample)))
            self.assertLess(y["he4"], .98)
            self.assertAlmostEqual(math.fsum(y.values()), 1.)
            print("OctoII aprox13 to sn160 X(He4)", y["he4"])
            expansion = History(path/"expansion.bin")
            for k, tracer in enumerate(expansion, 1):
                self.assertAlmostEqual(tracer.mass/5.e31, k)
                self.assertAlmostEqual(tracer.initial["ni56"], k/10)
            model = remap(expansion.times, expansion, [0., 1.e9])
            self.assertAlmostEqual(model.masses[0]/1.e33, 1.8)
            self.assertAlmostEqual(model.yields_g["ni56"]/1.e33, 1.02)
            self.assertAlmostEqual(model.diagnostics["kinetic_erg"]/1.e51, .675)
            self.assertGreater(write(path/"native", model).luminosity, 0.)

    def test_example(self):
        times, traces, edges = fixture()
        model = remap(times, traces, edges)
        d = model.diagnostics
        self.assertAlmostEqual(d["bound_g"]/SUN, .05)
        self.assertAlmostEqual(d["unbound_g"]/SUN, 1.35)
        self.assertAlmostEqual(d["kinetic_erg"]/d["binned_kinetic_erg"], 1.)
        self.assertAlmostEqual(d["rms_velocity_residual"], 0.)
        self.assertAlmostEqual(d["density_scaling_error"], 0.)
        self.assertAlmostEqual(sum(model.bound_g.values())/SUN, .05)
        self.assertAlmostEqual(sum(model.yields_g.values())/SUN, 1.35)
        self.assertGreater(model.yields_g["ni56"]/SUN, .05)
        self.assertGreater(model.isotopes[0]["ni56"], model.isotopes[2]["ni56"])
        for name, x in model.yields_g.items():
            self.assertTrue(math.isclose(sum(s[name] for s in model.isotopes), x, rel_tol=1.e-13))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"example"
            peak = write(path, model, artis=True)
            self.assertGreater(peak.luminosity, 0.)
            self.assertGreater(peak.day, 1.)
            with (path/"continuum.csv").open() as f:
                self.assertGreater(float(next(csv.DictReader(f))["erg_s_angstrom"]), 0.)
            with (path/"co56.csv").open() as f:
                self.assertGreater(sum(float(r["photons_s"]) for r in csv.DictReader(f)), 0.)
            self.assertTrue((path/"artis/model.txt").is_file())
            self.assertEqual(json.loads((path/"ejecta.json").read_text())["edges"], edges)
            print(f"Ejecta {d['unbound_g']/SUN:.6g} Msun, Ni56 {model.yields_g['ni56']/SUN:.8g}, "
                  f"K {d['kinetic_erg']:.8g} erg, peak {peak.day:g} d {peak.luminosity:.8g} erg/s")

    def test_co56_band(self):
        original = range(740, 957, 2)
        for speed, name in ((5.e9, "ni56"), (math.nextafter(C, 0.), "co56"),
                            (3.e9, "co56"), (5.e9, "fe56")):
            with self.subTest(speed=speed, name=name), tempfile.TemporaryDirectory() as tmp:
                edges, masses, shells = [0., speed], [SUN], [{name: SUN}]
                if speed == 3.e9:
                    # Neither a fast nonradioactive shell nor vacuum extends the band.
                    edges.extend([5.e9, 6.e9])
                    masses.extend([SUN, 0.])
                    shells.extend([{"fe56": SUN}, {}])
                profile = edges, masses, shells
                path = Path(tmp)/"export"
                write(path, Ejecta(100., *profile, {}, {}, {}))
                with (path/"co56.csv").open() as f:
                    rows = list(csv.DictReader(f))
                for day in (10., 30., 60., 100., 200.):
                    bins = [(float(r["lower_keV"]), float(r["upper_keV"]), float(r["photons_s"]))
                            for r in rows if float(r["day"]) == day]
                    common = [b for b in bins if 740 <= b[0] and b[1] <= 956]
                    flux = line_847(*profile, day, original)
                    self.assertEqual(common, list(zip(original, original[1:], flux)))
                    total = math.fsum(y for _, _, y in bins)
                    full, = line_847(*profile, day, [1.e-20, 1694.])
                    self.assertTrue(math.isclose(total, full, rel_tol=1.e-12), (day, total, full))
                    if speed == 3.e9 or name == "fe56":
                        self.assertEqual(len(bins), len(original)-1)
                    else:
                        self.assertGreater(bins[0][0], 0.)
                        self.assertGreater(total, math.fsum(flux))

    def test_homology_and_frame(self):
        times = np.array([80., 100.])
        bulk, origin = np.array([1.e6, 0., 2.e7]), np.array([3.e8, 4.e7, 5.e6])
        rows = np.zeros((2, 10))
        rows[:, 3:6] = bulk + [0., 1.e9, 0.]
        rows[:, :3] = origin + times[:, None]*rows[:, 3:6]
        rows[:, 6] = (100./times)**3
        rows[:, 7] = 1.e7
        rows[:, 8:] = 1.e14, -1.e13

        def check(r, **kwargs):
            tr = Trace(0, SUN, {"o16": 1.}, r)
            return remap(times, [tr], [0., 1.e9], origin=origin, bulk=bulk, **kwargs)

        self.assertEqual(check(rows).masses, [SUN])
        for index, value in [((1, 1), -1.e11), ((1, 0), 1.e11), ((1, 4), 2.e9),
                             ((0, 4), 1.e8), ((1, 8), 1.e17), ((1, 9), 1.e14),
                             ((1, 9), -1.e19), ((1, 9), -1.e17), ((1, 6), 5.)]:
            bad = rows.copy()
            bad[index] = value
            with self.subTest(index=index, value=value), self.assertRaises(ValueError):
                check(bad)
        with self.assertRaises(ValueError):
            check(rows, explosion_s=80.)

    def test_late_interval_offset(self):
        epoch = float(2**50)
        cases = [([0., 1.], None), ([2.5, 2.75], None),
                 ([2., 2.5, 2.75], 2.), ([2.25, 2.5], 2.25)]
        for ages, expected in cases:
            with self.subTest(ages=ages):
                rows = np.zeros((len(ages), 10))
                rows[:, 0] = np.array(ages)*1.e9
                rows[:, 3] = 1.e9
                rows[:, 6] = [(ages[-1]/a)**3 if a else 1. for a in ages]
                rows[:, 7] = 1.e6
                trace = Trace(0, 1., {"o16": 1.}, rows)
                args = (epoch + np.array(ages), [trace], [0., 1.e9])
                if expected is not None:
                    model = remap(*args, explosion_s=epoch, freeze_cold=True)
                    self.assertEqual(model.diagnostics["prior_age_s"], expected)
                else:
                    with self.assertRaisesRegex(ValueError, "positive expansion ages"):
                        remap(*args, explosion_s=epoch, freeze_cold=True)

    def test_fixed_width_tracer_mass(self):
        speed = 2.**29
        rows = np.zeros((2, 10))
        rows[:, 0], rows[:, 3] = [speed, 2*speed], speed
        rows[:, 6], rows[:, 7] = [8., 1.], 1.e6
        trace = Trace(0, np.float32(2.**72), {"o16": 1.}, rows)
        args = ([1., 2.], [trace], [0., speed])
        with self.subTest(case="homologous"):
            model = remap(*args, freeze_cold=True)
            self.assertEqual(float(model.diagnostics["kinetic_erg"]), 2.**129)
            self.assertEqual(model.diagnostics["rms_speed_cm_s"], speed)

        # A finite position error divided by infinite kinetic energy looked like zero.
        rows[:, 0] -= speed/4
        with self.assertRaisesRegex(ValueError, "free expansion"):
            remap(*args, freeze_cold=True)

    def test_fixed_width_binding(self):
        # Internal energy cancels the potential. The positive kinetic term
        # disappears if the sum rounds back to the precision of the row.
        rows = np.zeros((2, 10), dtype=np.float32)
        rows[:, 6], rows[:, 7] = [8., 1.], 1.e6
        rows[:, 0], rows[:, 3] = [2.**26, 2.**27], 2.**26
        bound = rows.copy()
        bound[:, 0], bound[:, 3] = [2.**14, 2.**15], 2.**14
        bound[:, 8:] = 2.**56, -2.**56
        for dtype in (float, np.float32):
            with self.subTest(dtype=dtype):
                traces = [Trace(i, 1., {"o16": 1.}, r.astype(dtype)) for i, r in enumerate((rows, bound))]
                args = ([1., 2.], traces, [0., 2.**26])
                model = remap(*args, tolerance=.75, freeze_cold=True)
                self.assertEqual(model.diagnostics["ambiguous_fraction"], .5)
                with self.assertRaisesRegex(ValueError, "free expansion"):
                    remap(*args, freeze_cold=True)

    def test_fixed_width_dilution(self):
        # All samples are exact in float32, but the intermediate 1/27 is not.
        speed = 2.**26
        rows = np.zeros((2, 10), dtype=np.float32)
        rows[:, 0], rows[:, 3] = [speed, 3*speed], speed
        rows[:, 6], rows[:, 7] = [27., 1.], 1.e6
        for dtype in (float, np.float32):
            with self.subTest(dtype=dtype):
                trace = Trace(0, 1., {"o16": 1.}, rows.astype(dtype))
                model = remap([1., 3.], [trace], [0., speed], tolerance=1.e-10, freeze_cold=True)
                self.assertEqual(model.diagnostics["density_scaling_error"], 0.)

    def test_thin_shell_energy(self):
        rows = np.zeros((2, 10))
        rows[:, 0], rows[:, 3] = [1.e9, 2.e9], 1.e9
        rows[:, 6], rows[:, 7] = [8., 1.], 1.e6
        trace = Trace(0, 1., {"o16": 1.}, rows)
        edges = [0., 1.e9, math.nextafter(1.e9, math.inf)]
        model = remap([1., 2.], [trace], edges, freeze_cold=True)
        energy = model.diagnostics["binned_kinetic_erg"]
        self.assertGreaterEqual(energy, 0.5*edges[1]**2)
        self.assertLessEqual(energy, 0.5*edges[2]**2)

    def test_tracer_convergence(self):
        # Uniform density with X(Ni56)=(v/vmax)^2. Compare the total
        # and inner shell with the integrals of 3 x^4 over x in (0,1).
        times = np.array([80., 100.])
        errors = []
        for n in (4, 8, 16):
            traces = []
            for i in range(n):
                a, b = i/n, (i+1)/n
                mid = (a+b)/2
                rows = np.zeros((2, 10))
                rows[:, 0] = times*mid*1.e9
                rows[:, 3] = mid*1.e9
                rows[:, 6] = (100./times)**3
                rows[:, 7] = 1.e7
                rows[:, 8:] = 1.e12, -1.e10
                x = {"ni56": mid**2, "o16": 1.-mid**2}
                traces.append(Trace(i, (b**3-a**3)*SUN, x, rows))
            model = remap(times, traces, [0., 5.e8, 1.e9])
            errors.append((abs(model.yields_g["ni56"]/SUN-.6),
                           abs(model.isotopes[0]["ni56"]/SUN-.6/32)))
        for series in zip(*errors):
            self.assertLess(series[1], series[0]/3.5)
            self.assertLess(series[2], series[1]/3.5)
        print("Integrated and inner Ni56 errors (Msun)", errors)


if __name__ == "__main__":
    binary = Path(sys.argv.pop(1)).resolve()
    unittest.main()
