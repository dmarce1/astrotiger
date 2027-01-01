"""Check the ARTIS v2026.11.9 interface without a transport run or atomic data."""

import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.supernova.artis import export
from tools.supernova.transport import C

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


def reference(directory):
    # ARTIS docs/ownmodel.md, section 2. The reference uses this solar mass.
    speeds = [i * 7.5e7 for i in range(21)]
    weights = [(i**3 - (i-1)**3) * math.exp(-(i-.5)/4) for i in range(1, 21)]
    masses = [pc.SOLAR_MASS * w / sum(weights) for w in weights]
    composition = []
    for i, mass in enumerate(masses):
        nickel = .7 * mass if i < 8 else 0.
        composition.append(dict(ni56=nickel, fe56=mass-nickel))
    export(directory, speeds, masses, composition, 1.)


class Artis(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name) / "model"

    def read(self):
        lines = (self.directory / "model.txt").read_text().splitlines()
        names = lines[2].split()
        self.assertEqual(names[:8], ["#inputcellid", "vel_r_max_kmps", "logrho",
                                     "X_Fegroup", "X_Ni56", "X_Co56", "X_Fe52", "X_Cr48"])
        self.assertEqual(len(names), len(set(names)))
        elements = (self.directory / "abundances.txt").read_text().splitlines()
        self.assertEqual(len(elements), int(lines[0]))
        self.assertEqual(len(lines), len(elements) + 3)
        inner = 0.
        for i, (line, abundances) in enumerate(zip(lines[3:], elements)):
            fields = [float(x) for x in line.split()]
            self.assertEqual(len(fields), len(names))
            self.assertEqual(fields[0], i)
            elemental = [float(x) for x in abundances.split()]
            self.assertEqual(elemental[0], i)
            outer = fields[1] * 1.e5 * float(lines[1]) * pc.DAY
            self.assertGreater(outer, inner)
            rho = 10**fields[2] if fields[2] > -90 else 0.
            mass = 4*math.pi/3 * (outer**3-inner**3) * rho
            self.assertAlmostEqual(sum(elemental[1:]), float(mass > 0))
            self.assertAlmostEqual(sum(fields[4:]), float(mass > 0))
            self.assertAlmostEqual(fields[3], sum(elemental[22:29]))
            yield mass, dict(zip(names, fields)), elemental
            inner = outer

    def test_published_profile(self):
        reference(self.directory)
        rows = list(self.read())
        self.assertEqual(len(rows), 20)
        self.assertEqual(rows[-1][1]["vel_r_max_kmps"], 15000.)
        self.assertAlmostEqual(sum(m for m, _, _ in rows) / pc.SOLAR_MASS, 1., places=13)
        nickel = sum(m*r["X_Ni56"] for m, r, _ in rows) / pc.SOLAR_MASS
        self.assertAlmostEqual(nickel, .260, delta=.0005)
        for i, (_, r, x) in enumerate(rows):
            self.assertAlmostEqual(x[28], .7 if i < 8 else 0.)
            self.assertAlmostEqual(x[26], 1.-x[28])
            self.assertAlmostEqual(r["X_Ni56"], x[28])
        with self.assertRaises(FileExistsError):
            reference(self.directory)

    def test_mixed_shells(self):
        shells = [dict(co56=1., ni56=2., ni58=3., c12=4.), {}, dict(he4=1., ge64=1.)]
        export(self.directory, [0, 1.e8, 4.e8, 8.e8], [10., 0., 2.], shells)
        (mass, r, x), empty, outer = self.read()
        self.assertAlmostEqual(mass, 10.)
        self.assertAlmostEqual(r["X_Fegroup"], .6)
        self.assertEqual(x[28], r["X_Ni56"] + r["X_Ni58"])
        self.assertEqual(x[27], .1)
        self.assertEqual(x[6], .4)
        self.assertEqual(empty[0], 0.)
        self.assertAlmostEqual(outer[0], 2.)
        self.assertEqual(outer[2][32], .5)
        self.assertEqual(outer[2][2], .5)

    def test_fixed_width_fractions(self):
        # All input masses are exactly representable, but the fractions are not.
        shell = dict(ni56=np.float32(2.**109), fe56=np.float32(2.**110))
        export(self.directory, [0., 1.e9], [3. * 2.**109], [shell])
        (_, row, elements), = self.read()
        self.assertEqual((row["X_Ni56"], row["X_Fe56"]), (1/3, 2/3))
        self.assertEqual((elements[28], elements[26]), (1/3, 2/3))
        self.assertEqual(row["X_Fegroup"], 1.)

    def test_fixed_width_neutron_limit(self):
        # Rounding either side to float32 can hide a value just above the limit.
        for i, (mass, neutrons) in enumerate([
                (np.float32(1.), math.nextafter(1.e-12, math.inf)),
                (math.nextafter(1.e12, 0.), np.float32(1.))]):
            path = self.directory.with_name(f"excess-{i}")
            shell = dict(n=neutrons, h1=float(mass) - float(neutrons))
            with self.subTest(mass=mass):
                with self.assertRaisesRegex(ValueError, "free neutrons"):
                    export(path, [0., 1.e9], [mass], [shell])
                self.assertFalse(path.exists())

        with self.assertWarnsRegex(UserWarning, "trace free neutrons"):
            export(self.directory, [0., 1.e9], [np.float32(1.)], [dict(n=1.e-12, h1=1.-1.e-12)])
        self.assertEqual(next(self.read())[2][1], 1.)

    def test_velocity_round_trip(self):
        speed = math.nextafter(C, 0.)
        self.assertEqual((speed / 1.e5) * 1.e5, C)
        with self.assertRaisesRegex(ValueError, "velocity boundaries"):
            export(self.directory, [0., speed], [1.], [{"ni56": 1.}])
        self.assertFalse(self.directory.exists())

        valid = math.nextafter(speed, 0.)
        export(self.directory, [0., valid], [1.], [{"ni56": 1.}])
        (mass, row, _), = self.read()
        self.assertEqual(row["vel_r_max_kmps"] * 1.e5, valid)
        self.assertAlmostEqual(mass, 1.)

    def test_density_round_trip(self):
        # ARTIS stores density as binary32 after dilution to its start time.
        # Even starting at the model time cannot recover a rounded zero.
        speed = 1.e9
        volume = (4 * math.pi / 3) * (speed * pc.DAY)**3
        smallest = float(np.finfo(np.float32).smallest_subnormal)
        for fraction in (.25, .49999):
            mass = fraction * smallest * volume
            path = self.directory.with_name(f"tiny-{fraction}")
            with self.subTest(fraction=fraction):
                with self.assertRaisesRegex(ValueError, "empty"):
                    export(path, [0., speed], [mass], [{"ni56": mass}], 1.)
                self.assertFalse(path.exists())

        mass = .50001 * smallest * volume
        export(self.directory, [0., speed], [mass], [{"ni56": mass}], 1.)
        (_, row, _), = self.read()
        self.assertEqual(float(np.float32(10.**row["logrho"])), smallest)

    def test_thin_shell_mass(self):
        inner = 1.e9
        masses = [0., 1.]
        composition = [{}, {"ni56": 1.}]
        # The first width doubles on conversion to km/s and back. For the
        # second the edges survive, but ARTIS's cube subtraction loses mass.
        for n in (1, 2):
            path = self.directory.with_name(f"thin-{n}")
            outer = inner + n*math.ulp(inner)
            with self.subTest(n=n), self.assertRaisesRegex(ValueError, "shell mass"):
                export(path, [0., inner, outer], masses, composition, 1.)
            self.assertFalse(path.exists())

        export(self.directory, [0., inner, inner+1000.], masses, composition, 1.)
        self.assertAlmostEqual(list(self.read())[1][0], 1., delta=1.e-9)

    def test_input_limits(self):
        for mix, day in [({"ni56": 1.}, 0), ({"fe56": 1.}, math.inf), ({"fe56": 1.}, 1.e40),
                         ({"ni56": .7}, 1.), ({"n": 1.}, 1.), ({"ni65": 1.}, 1.)]:
            with self.assertRaises(ValueError):
                export(self.directory, [0, 1.e9], [1.], [mix], day)
            self.assertFalse(self.directory.exists())
        with self.assertWarnsRegex(UserWarning, "trace free neutrons"):
            export(self.directory, [0, 1.e9], [1.], [dict(n=1.e-14, h1=1.-1.e-14)])
        self.assertEqual(next(self.read())[2][1], 1.)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--write-reference":
        reference(sys.argv[2])
    else:
        unittest.main()
