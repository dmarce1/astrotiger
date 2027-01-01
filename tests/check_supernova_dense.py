"""Standalone checks for docs/high_density_nucleosynthesis.md."""

import math
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.supernova.dense import _dense, _replay, _weak, inventory, replay
from tools.supernova.ejecta import History, Trace, remap
from tools.supernova.network import network, postprocess


CO = {"c12": .5, "o16": .5}
RHO = 1.1e8
TEMP = 5.5e9


def bath(rho=RHO, temp=TEMP, dt=.05):
    # A constant thermodynamic control. No time evolution inferred from Mehta.
    return [(0., rho, temp), (dt, rho, temp)]


def summarize(label, result):
    print(label, "Ye, q, nu, Ni56, IGE",
          *(f"{a:.11g}" for a in (result.ye, result.heating_erg_g, result.neutrinos_erg_g,
                                  result.x["ni56"], result.iron_group)), flush=True)


class DenseReplay(unittest.TestCase):
    def test_replay_tolerance_precision(self):
        cold = bath(1.e6, 1.e7, 1.)
        # Binary16 rounds the lower limit to zero and the upper limit up.
        upper = np.float16(1.e-4)
        for tol in (np.float16(0.), upper, math.nextafter(1.e-10, 0.),
                    math.nextafter(1.e-4, math.inf)):
            with self.subTest(invalid=tol), self.assertRaisesRegex(ValueError, "rtol"):
                replay(cold, CO, rtol=tol, freeze_cold=True)
        for tol in (1.e-10, 1.e-4, np.float16(2.**-24), np.nextafter(upper, np.float16(0.))):
            with self.subTest(valid=tol):
                result = replay(cold, CO, rtol=tol, freeze_cold=True)
                self.assertEqual(result.frozen_s, 1.)

    def test_neon_limit_precision(self):
        cold = bath(1.e6, 1.e7, 1.)
        # Compare the represented fraction, even for a normalized mixture.
        upper = np.float32(.025)
        for neon in (upper, np.nextafter(np.longdouble(.025), np.longdouble(1.))):
            fuel = {"ne22": neon, "c12": 1. - float(neon)}
            with self.subTest(invalid=neon), self.assertRaisesRegex(ValueError, "Ne22"):
                replay(cold, fuel, freeze_cold=True)
        for neon in (.025, np.nextafter(upper, np.float32(0.))):
            fuel = {"ne22": neon, "c12": 1. - float(neon)}
            with self.subTest(valid=neon):
                result = replay(cold, fuel, freeze_cold=True)
                self.assertEqual(result.frozen_s, 1.)
                self.assertAlmostEqual(result.x["ne22"], float(neon), places=16)

    def test_langanke(self):
        # Pynucastro's published 56Ni/56Co rate example, equal X=0.5.
        model = _dense()
        names = network().names
        select = [(names[i], names[j]) for i, j in zip(model.src, model.dst)]
        ni = select.index(("ni56", "co56"))
        co = select.index(("co56", "ni56"))
        rates, losses = _weak(model.table, 1.e7, 1.e9)
        self.assertAlmostEqual((rates[co]-rates[ni])/112., -7.240723730837865e-6, delta=1.e-16)
        self.assertAlmostEqual(losses[ni]/(10**-3.097 * .96485332), 1., delta=2.e-5)
        for d, t in ((9.99, 1.e9), (1.e12, 1.e7), (1.e7, 1.e6), (1.e7, math.nan)):
            with self.assertRaises(ValueError):
                _weak(model.table, d, t)

    def test_boundaries(self):
        for path in ([], [(0., RHO, TEMP)], bath(dt=0.), bath(dt=-1.), bath(dt=1.01),
                     bath(temp=2.e8, dt=101.),
                     bath(np.nextafter(RHO, np.inf)), bath(24.99), bath(0.), bath(math.nan),
                     bath(temp=np.nextafter(6.e9, np.inf)), bath(temp=0.), bath(temp=math.inf),
                     bath(dt=math.nan), bath(dt=math.inf), bath(temp=1.e7)):
            with self.subTest(path=path), self.assertRaises(ValueError):
                replay(path, CO)
        for initial in ({"c12": .9}, {"bad": 1.}, {"h1": 1.}, {"c12": -.1, "o16": 1.1},
                        {"c12": .9, "ne22": .1}):
            with self.assertRaises(ValueError):
                replay(bath(), initial)
        for kw in ({"max_step": 0.}, {"max_step": math.nan}, {"rtol": math.nan}, {"rtol": .1}):
            with self.assertRaises(ValueError):
                replay(bath(), CO, **kw)
        with self.assertRaises(ValueError):
            postprocess(bath(), CO)
        self.assertAlmostEqual(replay(bath(25., 1.e7), CO).x["c12"], .5)
        self.assertAlmostEqual(replay(bath(RHO, 6.e9, 1.e-9), CO).ye, .5, delta=1.e-7)

    def test_initial_cold_fuel(self):
        cold = bath(temp=1.e7, dt=100.)
        result = replay(cold, CO, freeze_cold=True)
        self.assertEqual((result.frozen_s, result.x["c12"], result.release_erg_g), (100., .5, 0.))
        outer = replay(bath(.004, 8.e6), {"he4": 1.}, freeze_cold=True)
        self.assertEqual((outer.frozen_s, outer.x["he4"]), (.05, 1.))
        for path in (cold[::-1], bath(RHO+1, 1.e6), bath(temp=0.), bath(temp=6.1e9),
                     bath(0., 1.e7), bath(.004, 3.e8), [(0., .004, 2.e8), (1., 50., 3.e8)],
                     [(0., RHO, 6.e8), (1., RHO, 1.e6)]):
            with self.assertRaises(ValueError):
                replay(path, CO, freeze_cold=True)
        with self.assertRaises(ValueError):
            replay(cold, {"he4": 1.}, freeze_cold=True)
        # Check the hottest frozen C/O state over the maximum allowed time.
        edge = replay(bath(temp=2.e8, dt=100.), CO)
        print("cold CO", edge.release_erg_g, edge.delta_ye)
        self.assertLess(abs(edge.release_erg_g), 1.e8)
        self.assertAlmostEqual(edge.ye, .5, delta=1.e-12)
        he = replay(bath(1.e7, 1.e8, 100.), {"he4": 1.})
        print("cold He", he.release_erg_g, 1.-he.x["he4"])
        self.assertLess(1.-he.x["he4"], 1.e-6)
        path = [(1., 1.e7, 1.e8), (1.01, RHO, 3.e8)]
        a = replay(path, CO, freeze_cold=True)
        b = replay([(1.005, 6.e7, 2.e8), path[-1]], CO)
        self.assertAlmostEqual(a.frozen_s, .005)
        self.assertAlmostEqual(a.x["c12"], b.x["c12"], delta=1.e-11)

    def test_hot_duration_at_freeze_boundary(self):
        from fractions import Fraction
        from unittest.mock import patch
        from tools.supernova.dense import _advance

        for fuel, cutoff in ((CO, 2.e8), ({"he4": 1.}, 1.e8)):
            # Both temperature differences round to the same double even
            # though the final temperature is strictly above the cutoff.
            start = 1.e7 + math.ulp(cutoff)/2
            end = math.nextafter(cutoff, math.inf)
            epoch = float(2**52)
            path = [(epoch, 1.e6, start), (epoch+1, 1.e6, end)]
            with self.subTest(cutoff=cutoff), patch(
                    "tools.supernova.dense._advance", wraps=_advance) as step:
                result = replay(path, fuel, freeze_cold=True)
                step.assert_called_once()
                duration = step.call_args.args[6]
                expected = float((Fraction(end)-Fraction(cutoff))/(Fraction(end)-Fraction(start)))
                self.assertAlmostEqual(duration, expected, delta=math.ulp(expected))
                self.assertAlmostEqual(result.frozen_s + duration, 1., delta=math.ulp(1.))

            path[-1] = (epoch+1, 1.e6, cutoff)
            with self.subTest(at_cutoff=cutoff), patch("tools.supernova.dense._advance") as step:
                self.assertEqual(replay(path, fuel, freeze_cold=True).frozen_s, 1.)
                step.assert_not_called()

    def test_cold_crossing_density_floor(self):
        from decimal import Decimal, localcontext

        floor = 25.
        above = math.nextafter(floor, math.inf)
        for fuel, cutoff in ((CO, 2.e8), ({"he4": 1.}, 1.e8)):
            start = 1.e7 + math.ulp(cutoff)/2
            end = math.nextafter(cutoff, math.inf)
            # The last knot is valid, but the burn begins slightly earlier.
            for a, b in ((1., floor), (1., above), (1., math.nextafter(above, math.inf)),
                         (floor, floor)):
                with self.subTest(cutoff=cutoff, start=a, end=b), localcontext() as ctx:
                    ctx.prec = 80
                    remaining = (Decimal(end) - Decimal(cutoff)) / (Decimal(end) - Decimal(start))
                    crossing = Decimal(b) + remaining*(Decimal(a) - Decimal(b))
                    path = [(0., a, start), (1., b, end)]
                    if crossing < floor:
                        with self.assertRaisesRegex(ValueError, "active density"):
                            replay(path, fuel, freeze_cold=True)
                    else:
                        self.assertAlmostEqual(replay(path, fuel, freeze_cold=True).ye, .5)

    def test_cold_helium_density_ceiling(self):
        # At half time, an excess of half an ulp rounds back to the ceiling.
        limit = 1.e7
        path = [(0., limit, 5.e7), (1.e-8, math.nextafter(limit, math.inf), 1.5e8)]
        with self.assertRaisesRegex(ValueError, "Cold helium"):
            replay(path, {"he4": 1.}, freeze_cold=True)
        path[0] = (0., math.nextafter(limit, 0.), 5.e7)
        self.assertEqual(replay(path, {"he4": 1.}, freeze_cold=True).frozen_s, 5.e-9)

    def test_unrepresentable_hot_duration(self):
        path = [(0., 1.e6, 1.e7), (math.ulp(0.), 1.e6, 3.e8)]
        with self.assertRaisesRegex(ValueError, "hot duration"):
            replay(path, CO, freeze_cold=True)

    def test_integer_clock(self):
        epoch = 2**62
        cold = [(np.uint64(epoch+i), 1.e6, 1.e6) for i in (0, 2, 1)]
        self.assertEqual(replay(cold[:2], CO, freeze_cold=True).frozen_s, 2.)
        with self.assertRaisesRegex(ValueError, "increasing times"):
            replay(cold, CO, freeze_cold=True)

    def test_unsigned_expansion(self):
        # At the 100 MK helium crossing the density has fallen to 6e6.
        path = [(0., np.uint32(8_000_000), 5.e7), (1., np.uint32(4_000_000), 1.5e8)]
        fuel = {"he4": 1.}
        result = replay(path, fuel, freeze_cold=True)
        control = replay([(.5, 6.e6, 1.e8), (1., 4.e6, 1.5e8)], fuel)
        self.assertEqual(result.frozen_s, .5)
        self.assertEqual(result.x, control.x)

    def test_compressed_fuel(self):
        # Same constant-density control, before a hot burn.
        path = bath(temp=6.e8)
        result = replay(path, CO)
        fine = replay(path, CO, max_step=.001)
        summarize("compressed CO", result)
        self.assertAlmostEqual(result.ye, .5, delta=1.e-10)
        self.assertLess(abs(result.heating_erg_g-fine.heating_erg_g), 1.e8)
        self.assertAlmostEqual(result.x["c12"], fine.x["c12"], delta=1.e-9)

    def test_remap_all_mass(self):
        times = np.array([8., 10.])
        traces = []
        for i in range(2):
            rows = np.zeros((2, 10))
            rows[:, 3] = 1.e8 if i else 0.
            rows[:, 0] = times*rows[:, 3]
            rows[:, 6] = RHO*(times[0]/times)**3
            rows[:, 7] = 1.e7
            rows[:, 9] = -1.e10
            traces.append(Trace(i, float(i+1), CO, rows))
        args = times, traces, [0., 2.e8]
        result = remap(*args, dense=True, freeze_cold=True)
        self.assertEqual(result.yields_g["c12"], 1.)
        self.assertEqual(result.bound_g["c12"], .5)
        self.assertAlmostEqual(sum(result.yields_g.values()) + sum(result.bound_g.values()), 3.)
        history = History.__new__(History)
        history.times, history.names = times, ("c12", "o16")
        history.seeds = np.array([[trace.mass, .5, .5] for trace in traces])
        history.rows = np.stack([trace.rows for trace in traces], axis=1)
        totals = inventory(history, freeze_cold=True)
        self.assertEqual((totals["tracers"], totals["mass_g"], totals["mean_ye"]), (2, 3., .5))
        self.assertEqual((totals["heating_erg"], totals["ni56_g"]), (0., 0.))
        history.rows[1, 1, 6] = 2.*RHO
        with self.assertRaisesRegex(ValueError, "Tracer 1"):
            inventory(history, freeze_cold=True)
        traces[0].rows[0, 6] += 1.
        with self.assertRaisesRegex(ValueError, "Tracer 0"):
            remap(*args, dense=True, freeze_cold=True)

    def test_convergence(self):
        result = replay(bath(), CO)
        fine = replay(bath(), CO, rtol=1.e-8)
        stepped = replay(bath(), CO, max_step=.0001)
        split = replay([(t, RHO, TEMP) for t in (0., .025, .05)], CO)
        for name, other in (("fine", fine), ("stepped", stepped), ("split", split)):
            l1 = math.fsum(abs(x-other.x[k]) for k, x in result.x.items())
            print(name, "L1, dYe, relative heat", l1, other.ye-result.ye,
                  other.heating_erg_g/result.heating_erg_g-1.)
            self.assertLess(l1, 1.e-5)
            self.assertAlmostEqual(result.ye, other.ye, delta=1.e-8)
            self.assertAlmostEqual(result.heating_erg_g/other.heating_erg_g, 1., delta=1.e-5)
        self.assertAlmostEqual(math.fsum(result.x.values()), 1., delta=1.e-13)
        self.assertGreaterEqual(min(result.x.values()), 0.)
        self.assertLess(result.delta_ye, 0.)
        self.assertGreater(result.neutrinos_erg_g, 0.)
        self.assertGreater(result.x["ni56"], .01)
        self.assertGreater(result.iron_group, result.x["ni56"])
        for name, value in (("dense", result), ("fine", fine), ("stepped", stepped),
                            ("fixed", _replay(bath(), CO, weak=False)),
                            ("no screening", _replay(bath(), CO, screening=False))):
            summarize(name, value)

    def test_kushnir_equilibrium(self):
        # Kushnir (2019), Tables 2 and 5, default CJ states (not shock inputs).
        # Hold Ye fixed as in this external equilibrium calculation.
        net = network()
        result = _replay(bath(5.0229e7, 5.866e9), CO, weak=False)
        abar = 1./net.molar(result.x).sum()
        print("CJ", result.release_erg_g, abar)
        self.assertAlmostEqual(result.ye, .5, delta=1.e-9)
        self.assertAlmostEqual(result.release_erg_g / 5.197e17, 1., delta=.02)
        self.assertAlmostEqual(abar / 17.07, 1., delta=.02)

    def test_hot_limit(self):
        edge = replay(bath(temp=6.e9, dt=1.), CO)
        summarize("hot limit", edge)
        self.assertLess(edge.ye, .5)
        self.assertGreater(edge.neutrinos_erg_g, 0.)
        self.assertAlmostEqual(math.fsum(edge.x.values()), 1., delta=1.e-13)

    def test_existing_cooling_control(self):
        # Exact knots and initial mixture from check_supernova_network.py.
        fuel = {"c12": .475, "o16": .5, "ne22": .025}
        burn = [(0., 1.e7, 5.e9), (.05, 1.e7, 5.e9), (1., 8.e4, 1.e9)]
        burn.extend((t, 8.e4 / t**3, 1.e9 / t) for t in (2, 4, 10, 30, 100))
        with self.assertRaisesRegex(ValueError, "t=30"):
            replay(burn, fuel, freeze_cold=True)
        # Named intermediate inventory, never substituted for the full path.
        first = replay(burn[:6], fuel)
        fine = replay(burn[:6], fuel, rtol=1.e-8)
        summarize("10 s", first)
        summarize("10 s fixed", _replay(burn[:6], fuel, weak=False))
        self.assertLess(math.fsum(abs(x-fine.x[k]) for k, x in first.x.items()), 1.e-5)
        self.assertGreater(first.x["ni56"], .01)


if __name__ == "__main__":
    unittest.main()
