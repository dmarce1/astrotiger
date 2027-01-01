"""Standalone sn160 tracer replay checks. See tools/supernova/NETWORK.md."""

import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.supernova.network import network, postprocess, replace_carbon


class ReplayChecks(unittest.TestCase):
    def test_tolerance_precision(self):
        cold = [(0., 1.e6, 1.e6), (1., 1.e6, 1.e6)]
        fuel = {"c12": .5, "o16": .5}
        # float32 rounds the lower limit down, float16 rounds the upper limit up.
        lower, upper = np.float32(1.e-11), np.float16(1.e-4)
        for tol in (np.float16(0.), lower, upper):
            with self.subTest(invalid=tol), self.assertRaisesRegex(ValueError, "rtol"):
                postprocess(cold, fuel, rtol=tol, freeze_cold=True)
        for tol in (1.e-11, 1.e-4, np.nextafter(lower, np.float32(1.)),
                    np.nextafter(upper, np.float16(0.))):
            with self.subTest(valid=tol):
                result = postprocess(cold, fuel, rtol=tol, freeze_cold=True)
                self.assertEqual(result["c12"], .5)

    def test_published_fluxes(self):
        # https://pynucastro.github.io/pynucastro/alternate-rates.html
        # "Pure ReacLib" example, printed to eight significant digits.
        net = network()
        self.assertEqual(len(net.by_za), 160)
        self.assertEqual(net.by_za[28, 56], "ni56")
        y = net.molar(dict.fromkeys(("h1", "he4", "c12", "o16", "ne20", "na23", "mg24"), 1 / 7))
        flux = net.flux(y, net.coefficients(1.e6, 1.e9))
        expected = {
            "C12_He4_to_O16": 2.7441793e-3,
            "O16_He4_to_Ne20": 1.1385847,
            "Ne20_He4_to_Mg24": 4.1265513e-1,
            "Na23_p_to_Mg24": 6.9202360e5,
            "C12_C12_to_p_Na23": 1.1970613e-9,
            "C12_C12_to_He4_Ne20": 1.4808559e-9,
            "O16_C12_to_He4_Mg24": 5.5470507e-15,
            "Na23_p_to_He4_Ne20": 8.9374939e6,
            "He4_He4_He4_to_C12": 2.5845076e-3,
        }
        for name, value in expected.items():
            with self.subTest(name=name):
                self.assertAlmostEqual(flux[net.reactions[name]] / value, 1., delta=5.e-8)

    def test_integer_density(self):
        # The uint32 square wraps to zero, suppressing triple-alpha burning.
        net = network()
        rho = np.uint32(2**23)
        triple = net.reactions["He4_He4_He4_to_C12"]
        expected = net.coefficients(float(rho), 1.e9)[triple]
        self.assertGreater(expected, 0.)
        with self.subTest(case="coefficient"):
            self.assertEqual(net.coefficients(rho, 1.e9)[triple], expected)

        def burn(density):
            return postprocess([(0., density, 1.e9), (1.e-6, density, 1.e9)], {"he4": 1.})

        control = burn(float(rho))
        self.assertLess(control["he4"], 1.)
        self.assertEqual(burn(rho), control)

    def test_carbon_transfer_precision(self):
        for dtype in (np.float16, np.float32):
            with self.subTest(dtype=dtype):
                transfer = dtype(.1)
                initial = {"c12": dtype(.5), "o16": dtype(.5)}
                fuel = replace_carbon(initial, transfer)
                network().molar(fuel)
                self.assertEqual(float(fuel["c12"]), .5 - float(transfer))
                self.assertEqual(float(fuel["ne22"]), float(transfer))
                # Existing neon also needs to be added in replay precision.
                enriched = {"c12": .5, "o16": .375, "ne22": dtype(.125)}
                fuel = replace_carbon(enriched, transfer)
                self.assertEqual(float(fuel["ne22"]), .125 + float(transfer))

    def test_carbon_budget_precision(self):
        for dtype in (np.float16, np.float32):
            with self.subTest(dtype=dtype):
                initial = {"c12": dtype(.5), "o16": dtype(.5)}
                self.assertEqual(replace_carbon(initial, .5)["c12"], 0.)
                with self.assertRaises(ValueError):
                    replace_carbon(initial, math.nextafter(.5, 1.))

    def test_temperature_precision(self):
        temp = np.float32(825_000_000)
        net = network()
        # The stored temperature is exact. Its value divided by 1 GK is not.
        expected = net.coefficients(1.e7, float(temp))
        np.testing.assert_array_equal(net.coefficients(1.e7, temp), expected)

    def test_crossing_precision(self):
        from tools.supernova.network import _advance

        def replay(knots):
            with patch("tools.supernova.network._advance", wraps=_advance) as step:
                result = postprocess(knots, {"o16": 1.}, freeze_cold=True)
                step.assert_called_once()
                args = step.call_args.args
                return float(args[5]), tuple(map(float, args[2])), result

        # Compare the actual hot duration and entry density at the 10 MK cutoff.
        for dtype in (np.float16, np.float32):
            with self.subTest(dtype=dtype):
                knots = [(dtype(.1), dtype(1.e4), np.float32(8.e6)),
                         (dtype(1.), dtype(2.e4), np.float32(1.1e7))]
                native = [tuple(map(float, knot)) for knot in knots]
                self.assertEqual(replay(knots), replay(native))

    def test_integer_history(self):
        fuel = {"o16": 1.}
        epoch = 2**62
        cold = [(np.uint64(epoch+i), 1.e7, 1.e6) for i in (0, 2, 1)]
        with self.assertRaisesRegex(ValueError, "strictly increasing"):
            postprocess(cold, fuel, freeze_cold=True)

    def test_unsigned_cooling(self):
        from scipy.integrate import solve_ivp

        epoch = 2**62
        knots = [(np.uint64(epoch), 1.e7, np.uint32(11_000_000)),
                 (np.uint64(epoch+1), 1.e7, np.uint32(9_000_000))]
        with patch("tools.supernova.network.solve_ivp", wraps=solve_ivp) as integrate:
            postprocess(knots, {"o16": 1.}, freeze_cold=True)
            integrate.assert_called_once()
            self.assertEqual(integrate.call_args.args[1], (0., .5))

    def test_inverse_and_jacobian(self):
        net = network()
        rates = net.coefficients(1.e7, 4.e9)
        for name in ("C12_to_3He4", "Ni56_to_He4_Fe52"):
            self.assertGreater(rates[net.reactions[name]], 0.)
        y = net.molar({"he4": .45, "c12": .25, "o16": .2, "ni56": .1})
        v = np.cos(np.arange(y.size)) / net.a
        d = net.jacobian(y, rates) @ v
        # Directional derivative includes species whose initial X is zero.
        fd = net.s @ (net.flux(y + 1.e-6 * v, rates) - net.flux(y - 1.e-6 * v, rates)) / 2.e-6
        self.assertLess(np.max(abs(fd - d)), 1.e-8 * np.max(abs(d)))

    def test_invalid(self):
        knot = (0., 1.e7, 1.e9)
        for last in (knot, (-1., 1.e6, 1.e8), (1., 1.e6, 9.e6), (1., 1.e6, 6.1e9),
                     (1., 0., 1.e9), (1., 1.1e8, 1.e9), (1., 1.e6, math.nan),
                     (math.inf, 1.e6, 1.e9)):
            with self.assertRaises(ValueError):
                postprocess([knot, last], {"c12": 1.})
        with self.assertRaises(ValueError):
            postprocess([knot], {"c12": 1.})
        for initial in ({"c12": .97}, {"c12": -.1, "o16": 1.1}, {"junk": 1.}, {"he4": math.nan}):
            with self.assertRaises(ValueError):
                postprocess([knot, (1., 1.e6, 1.e8)], initial)
        with self.assertRaises(ValueError):
            replace_carbon({"o16": 1.}, .025)

    def test_optional_freeze(self):
        x = {"he4": 1.}
        cold = [(0., 1.e7, 1.e6), (.01, 1.e7, 1.e6)]
        self.assertEqual(postprocess(cold, x, freeze_cold=True)["he4"], 1.)
        with self.assertRaises(ValueError):
            postprocess(cold[::-1], x, freeze_cold=True)
        with self.assertRaises(ValueError):
            postprocess([*cold, (.02, 1.e7, 6.1e9)], x, freeze_cold=True)
        # 5 MK -> 505 MK -> 5 MK, compare with the exact crossing times.
        path = [(0., 1.e7, 5.e6), (.01, 1.e7, 5.05e8), (.02, 1.e7, 5.e6)]
        trimmed = [(.0001, 1.e7, 1.e7), path[1], (.0199, 1.e7, 1.e7)]
        self.assertAlmostEqual(postprocess(path, x, freeze_cold=True)["he4"],
                               postprocess(trimmed, x)["he4"], delta=1.e-9)

    def test_crossing_density(self):
        from fractions import Fraction
        from tools.supernova.network import _advance

        cutoff = 1.e7
        cold = 1.e6 + math.ulp(cutoff)/2
        hot = math.nextafter(cutoff, math.inf)
        for start, end, index in ((cold, hot, 2), (5.e7, math.nextafter(cutoff, 0.), 3)):
            with self.subTest(start=start), patch(
                    "tools.supernova.network._advance", wraps=_advance) as step:
                # The crossing is so close to the last knot that its forward
                # fraction rounds to one. Check heating and cooling.
                knots = [(0., 1.e8, start), (1., 1.e-12, end)]
                postprocess(knots, {"o16": 1.}, freeze_cold=True)
                step.assert_called_once()
                remaining = (Fraction(end) - Fraction(cutoff)) / (Fraction(end) - Fraction(start))
                expected = float(Fraction(1.e-12) + remaining*(Fraction(1.e8) - Fraction(1.e-12)))
                density = step.call_args.args[index][1]
                self.assertAlmostEqual(density, expected, delta=2*math.ulp(expected))

    def test_offset_freeze(self):
        from scipy.integrate import solve_ivp

        epoch = float(2**52)
        for start, end in [(1.1e7, 9.e6), (9.e6, 1.1e7)]:
            with self.subTest(start=start), patch(
                    "tools.supernova.network.solve_ivp", wraps=solve_ivp) as integrate:
                knots = [(epoch, 1.e7, start), (epoch+1, 1.e7, end)]
                postprocess(knots, {"o16": 1.}, freeze_cold=True)
                integrate.assert_called_once()
                self.assertEqual(integrate.call_args.args[1], (0., 0.5))

    def test_synthesis_and_convergence(self):
        net = network()
        # Pakmor et al. 2012, section 3 initial mixture. Synthetic thermal
        # history spanning burn, expansion and freeze-out.
        fuel = replace_carbon({"c12": .5, "o16": .5}, .025)
        self.assertEqual(fuel, {"c12": .475, "o16": .5, "ne22": .025})
        ye = .5 - .025 / 22
        burn = [(0., 1.e7, 5.e9), (.05, 1.e7, 5.e9), (1., 8.e4, 1.e9)]
        burn.extend((t, 8.e4 / t**3, 1.e9 / t) for t in (2, 4, 10, 30, 100))
        x = postprocess(burn, fuel)
        fine = postprocess(burn, fuel, rtol=1.e-8)
        for result in (x, fine):
            self.assertGreaterEqual(min(result.values()), 0.)
            self.assertAlmostEqual(math.fsum(result.values()), 1., delta=1.e-13)
            self.assertAlmostEqual(net.z @ net.molar(result), ye, delta=1.e-9)
            self.assertGreater(result["ni56"], .01)
            self.assertGreater(result["fe54"] + result["ni58"], 1.e-4)
        l1 = math.fsum(abs(x[k] - fine[k]) for k in x)
        self.assertLess(l1, 1.e-5)
        print(f"sn160 X(56Ni)={fine['ni56']:.9g}, sum |delta X|={l1:.3g}")


if __name__ == "__main__":
    unittest.main()
