"""Independent reference solutions for the spherical supernova postprocessor."""

import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc
from tools.supernova import transport as rt


SUN = pc.SOLAR_MASS
V = 1.e9
BALL = ([0, V], [SUN], [{"ni56": SUN}])


def escape(tau):
    # Noebauer & Sim (2019), Appendix A, homogeneous sphere.
    return 3/(4*tau) * (1 - 0.5/tau**2 + (1/tau + 0.5/tau**2)*math.exp(-2*tau))


class Transport(unittest.TestCase):
    def test_decay_and_closure(self):
        for p in rt.light_curve(*BALL, [1, 20, 80, 200]):
            n, c = math.exp(-p.day/8.76), math.exp(-p.day/111.4)
            # Wygoda, Elbaz & Katz (2019), Eqs. 11-12, rounded published coefficients.
            self.assertAlmostEqual(p.gamma/((6.45*n+1.38*c)*1e43), 1, delta=0.005)
            self.assertAlmostEqual(p.positrons/(4.64e41*(c-n)), 1, delta=0.005)
            self.assertAlmostEqual((p.ni56+p.co56+p.fe56)/SUN, 1)
            self.assertAlmostEqual((p.deposited+p.escaped)/(p.gamma+p.positrons), 1)
            accounted = p.work_erg + p.radiated_erg + p.stored_erg + p.escaped_erg
            self.assertAlmostEqual(accounted/p.generated_erg, 1, places=12)
            # Absolute generated energy from the integrated number of decays.
            total = (1.73*(SUN-p.ni56) + 3.69*p.fe56) * rt.MEV * rt.NUCLEI_PER_GRAM
            self.assertAlmostEqual(p.generated_erg/total, 1, delta=5e-5)
            self.assertGreater(min(p.radiated_erg, p.work_erg, p.stored_erg), 0)
        p, = rt.light_curve([0, V], [SUN], [{"co56": SUN}], [111.4], kappa_gamma=0)
        self.assertEqual(p.ni56, 0)
        self.assertAlmostEqual(p.co56/SUN, 1/math.e)
        self.assertEqual(p.deposited, p.positrons)
        self.assertEqual(p.escaped, p.gamma)

    def test_early_iron(self):
        from decimal import Decimal, localcontext

        # Resolve the stable daughter independently from the Bateman exponentials.
        limit = .01 * rt.TAU_NI / rt.DAY
        days = (1.e-16, 1.e-5 / rt.DAY, 1. / rt.DAY, 60. / rt.DAY,
                math.nextafter(limit, 0.), limit, math.nextafter(limit, math.inf), 1.)
        for seed in ({"ni56": SUN}, {"ni56": SUN, "co56": 1.e13, "fe56": .001}):
            curve = rt.light_curve([0., V], [math.fsum(seed.values())], [seed], days)
            with localcontext() as context:
                context.prec = 80
                ni, co = Decimal(rt.TAU_NI), Decimal(rt.TAU_CO)
                for day, epoch in zip(days, curve):
                    t = Decimal(day * rt.DAY)
                    n, c = (-t/ni).exp(), (-t/co).exp()
                    daughter = 1 - (co*c - ni*n) / (co - ni)
                    expected = (Decimal(seed.get("fe56", 0)) + Decimal(seed.get("co56", 0)) * (1 - c)
                                + Decimal(seed["ni56"]) * daughter)
                    with self.subTest(day=day, mixed="co56" in seed):
                        total = math.fsum((epoch.ni56, epoch.co56, epoch.fe56))
                        self.assertAlmostEqual(total / math.fsum(seed.values()), 1., places=14)
                        self.assertGreater(min(epoch.ni56, epoch.co56, epoch.fe56), 0.)
                        self.assertTrue(math.isclose(epoch.fe56, float(expected),
                                                     rel_tol=2.e-15 if day <= limit else 2.e-12))

    def test_gamma_transfer(self):
        for tau in (0.1, 1, 5):
            kappa = tau * (4*math.pi/3) * (V*rt.DAY)**2 / SUN
            p, = rt.light_curve(*BALL, [1], order=24, kappa_gamma=kappa)
            self.assertAlmostEqual(p.escaped/p.gamma, escape(tau), delta=2.e-8)
        # Same mass and density, radioactive material in inner vs outer half by mass.
        m = SUN/2
        grid = [0, V*0.5**(1/3), V]
        content = [{"ni56": m}, {"si28": m}]
        core, tail = rt.light_curve(grid, [m, m], content, [25, 100])
        outer, = rt.light_curve(grid, [m, m], content[::-1], [25])
        self.assertGreater(core.deposited, outer.deposited)
        self.assertLess(core.escaped/core.gamma, tail.escaped/tail.gamma)

    def test_diffusion_convergence(self):
        # Khatami & Kasen (2019), Eqs. 6-10. Integrate the uniform-sphere,
        # complete trapping solution independently with the integrating factor.
        d2 = 9 * 0.1 * SUN / (4 * math.pi**3 * rt.C * V) / rt.DAY**2
        day = 18

        def integrand(t):
            n, c = math.exp(-t/8.76), math.exp(-t/111.4)
            power = SUN * rt.MEV * rt.NUCLEI_PER_GRAM / rt.DAY * (
                1.73*n/8.76 + 3.69*(c-n)/(111.4-8.76))
            return t/d2 * power * math.exp((t*t-day*day)/(2*d2))

        h = day/8192
        exact = h*math.fsum(integrand((i+0.5)*h) for i in range(8192))
        errors = []
        for step in (0.5, 0.25, 0.125):
            p, = rt.light_curve(*BALL, [day], step_days=step, kappa_gamma=1e8)
            errors.append(abs(p.luminosity/exact - 1))
        self.assertLess(errors[-1], 5e-5)
        self.assertLess(errors[-1], errors[0]/10)

    def test_lucy_peak(self):
        # Lucy (2005), Fig. 2. Uniform density, initial nickel mass fraction
        # declines linearly in enclosed mass between 0.5 and 0.75 Msun.
        m = [0., 0.5, 0.5625, 0.625, 0.6875, 0.75, 1.39]
        grid = [V*(q/1.39)**(1/3) for q in m]
        mass = [(b-a)*SUN for a, b in zip(m, m[1:])]
        x = [1, 0.875, 0.625, 0.375, 0.125, 0]
        composition = [{"ni56": f*q, "si28": (1-f)*q} for f, q in zip(x, mass)]
        curve = rt.light_curve(grid, mass, composition, [i/8 for i in range(1, 241)])
        peak = max(curve, key=lambda e: e.luminosity)
        print(f"Lucy peak at 15.3 d, grey model at {peak.day:g} d, {peak.luminosity:.5g} erg/s")
        self.assertAlmostEqual(peak.day, 15.3, delta=2.5)
        self.assertAlmostEqual(peak.luminosity/peak.deposited, 1, delta=0.01)
        self.assertLess(curve[0].luminosity, 0.01*curve[0].deposited)
        self.assertGreater(curve[-1].luminosity, curve[-1].deposited)

    def test_continuum(self):
        bright, thin = rt.light_curve(*BALL, [14, 200])
        wave = [10**(1 + i/500) for i in range(3001)]
        spectral = rt.spectrum(bright, wave)
        total = math.fsum((b-a)*(s+t)/2 for a, b, s, t
                          in zip(wave, wave[1:], spectral, spectral[1:]))
        self.assertAlmostEqual(total/bright.luminosity, 1, delta=5e-6)
        maximum = wave[spectral.index(max(spectral))]
        # Wien's wavelength peak solves x = 5(1 - exp(-x)). Bracket it to 0.3%.
        x = pc.WAVENUMBER_TO_KELVIN * 1e8 / (maximum * bright.temperature)
        lo, hi = x * (1 - 0.003), x * (1 + 0.003)
        self.assertLessEqual(lo, -5 * math.expm1(-lo))
        self.assertGreaterEqual(hi, -5 * math.expm1(-hi))
        self.assertIsNone(thin.radius)
        with self.assertRaises(ValueError):
            rt.spectrum(thin, [5000])
        dark, = rt.light_curve([0, V], [SUN], [{"si28": SUN}], [5])
        self.assertEqual(rt.spectrum(dark, [5000]), [0])

    def test_planck_radiance(self):
        bright, = rt.light_curve(*BALL, [14])
        # Compare to surface area times hemispheric flux pi B_lambda, per Angstrom.
        waves = [1000, 5000, 20000]
        for wave, value in zip(waves, rt.spectrum(bright, waves)):
            with self.subTest(angstrom=wave):
                cm = wave * 1e-8
                x = pc.PLANCK * pc.SPEED_OF_LIGHT / (pc.BOLTZMANN * bright.temperature * cm)
                radiance = 2 * pc.PLANCK * pc.SPEED_OF_LIGHT_SQUARED / (cm**5 * math.expm1(x))
                expected = 4 * math.pi**2 * bright.radius**2 * radiance * 1e-8
                self.assertAlmostEqual(value / expected, 1, delta=1e-13)

    def test_847_profile(self):
        # Unscattered luminosity and approaching-side excess. Integrated
        # optically thin emission is parabolic in projected speed.
        day = 40
        p, = rt.light_curve(*BALL, [day])
        rate = p.co56 * rt.NUCLEI_PER_GRAM / rt.TAU_CO
        tau = 0.069*3*SUN/(4*math.pi*(V*day*rt.DAY)**2)
        red, blue = rt.line_847(*BALL, day, [750, 847, 950])
        self.assertGreater(blue, red)
        self.assertAlmostEqual((red+blue)/rate, escape(tau), delta=2.e-8)
        edges = [847*(1 + f*V/rt.C) for f in (-1, -0.5, 0, 0.5, 1)]
        bins = rt.line_847(*BALL, day, edges, kappa_line=0)
        for flux, expected in zip(bins, [5/32, 11/32, 11/32, 5/32]):
            self.assertAlmostEqual(flux/rate, expected, places=10)

    def test_847_adjacent_bins(self):
        # For a transparent uniform sphere the normalized profile is
        # 3/4 (1 - x**2) in x = v_z/V. Here x**2 is below 1e-28.
        grid = ([0., V], [SUN], [{"co56": SUN}])
        step = math.ulp(847.)
        edges = [847. + i*step for i in range(-2, 3)]
        rate = SUN * math.exp(-rt.DAY/rt.TAU_CO) * rt.NUCLEI_PER_GRAM / rt.TAU_CO
        expected = rate * .75 * (step/847.) * (rt.C/V)
        bins = rt.line_847(*grid, 1., edges, order=1, kappa_line=0.)
        for i, flux in enumerate(bins):
            with self.subTest(bin=i):
                self.assertAlmostEqual(flux/expected, 1., places=13)
        center, = rt.line_847(*grid, 1., edges[1::2], order=1, kappa_line=0.)
        self.assertAlmostEqual(center/expected, 2., places=13)

    def numpy(self):
        try:
            import numpy as np
        except ModuleNotFoundError:
            self.skipTest("NumPy unavailable")
        return np

    def test_fixed_width_shells(self):
        np = self.numpy()

        # (a*b)**2 overflows int64 even when a*a, a*b and b*b all fit.
        edges = [0., V, 2*V]
        masses = [0., SUN]
        composition = [{}, {"co56": SUN}]
        rho = rt.shell_densities(edges, masses, composition)
        curve = rt.light_curve(edges, masses, composition, [10])
        bins = [780, 847, 910]
        line = rt.line_847(edges, masses, composition, 40, bins)
        for dtype in (np.int64, np.int32, np.float32):
            with self.subTest(dtype=dtype), np.errstate(over="raise", invalid="raise"):
                grid = np.array(edges, dtype=dtype)
                moment = rt.shell_velocity_moment(grid, masses)
                self.assertAlmostEqual(moment / (SUN * V**2), 31/7, places=14)
                self.assertEqual(rt.shell_densities(grid, masses, composition), rho)
                self.assertEqual(rt.light_curve(grid, masses, composition, [10]), curve)
                self.assertEqual(rt.line_847(grid, masses, composition, 40, bins), line)

    def test_single_precision_observables(self):
        np = self.numpy()
        mass = np.float32(SUN)
        # Compare identical rounded inputs, changing only the scalar type.
        ball = ([0., V], [mass], [{"ni56": mass}])
        native = ([0., V], [float(mass)], [{"ni56": float(mass)}])
        bins = [800., 847., 900.]
        ref, = rt.light_curve(*native, [10.])
        line = rt.line_847(*native, 40., bins)
        with np.errstate(over="raise", invalid="raise"):
            with self.subTest(source="isotopes"):
                self.assertEqual(rt.light_curve(*ball, [10.]), [ref])
            with self.subTest(source="line isotope masses"):
                self.assertEqual(rt.line_847(*ball, 40., bins), line)
            with self.subTest(source="epochs"):
                self.assertEqual(rt.light_curve(*native, [np.float32(10.)]), [ref])
            with self.subTest(source="step and opacities"):
                params = dict(kappa_gamma=np.float32(0.025), kappa_optical=np.float32(0.1),
                              step_days=np.float32(0.7))
                expected = rt.light_curve(*native, [7.], **{k: float(v) for k, v in params.items()})
                self.assertEqual(rt.light_curve(*native, [7.], **params), expected)
            with self.subTest(source="continuum"):
                self.assertEqual(rt.spectrum(ref, [np.float32(5000.)]), rt.spectrum(ref, [5000.]))
            with self.subTest(source="line"):
                opacity = np.float32(0.069)
                measured = rt.line_847(*native, np.float32(40.), np.array(bins, dtype=np.float32),
                                       kappa_line=opacity)
                self.assertEqual(measured, rt.line_847(*native, 40., bins, kappa_line=float(opacity)))

    def test_adjacent_shell_edges(self):
        outer = math.nextafter(V, math.inf)
        grid = ([0., 2.e8, V, outer], [0., 0., SUN], [{}, {}, {"co56": SUN}])
        red, blue = rt.line_847(*grid, 1., [800, 847, 900], order=1, kappa_line=0.)
        rate = SUN * math.exp(-rt.DAY/rt.TAU_CO) * rt.NUCLEI_PER_GRAM / rt.TAU_CO
        for flux in (red, blue):
            self.assertAlmostEqual(flux/rate, 0.5, places=14)

        # Check raw path volumes before the per-shell source normalization.
        rho = rt.shell_densities(*grid)
        volume = math.fsum(area * length for _, area, _, length, _
                           in rt._segments(grid[0], rho, 4))
        # At adjacent radii the grazing annulus is O(sqrt(ulp(V)/V)).
        self.assertAlmostEqual(volume / (4*math.pi*V**2*(outer-V)), 1., delta=2.e-8)

    def test_invalid_inputs(self):
        for options in (dict(kappa_gamma=-1), dict(kappa_optical=0),
                        dict(step_days=0), dict(order=0)):
            with self.assertRaises(ValueError):
                rt.light_curve(*BALL, [1], **options)
        for days in ([0], [], [1, 1], [math.inf]):
            with self.assertRaises(ValueError):
                rt.light_curve(*BALL, days)
        for comp in ({"ni56": 0.1}, {"ni56": math.nan}, {"Ni56": 1}):
            with self.assertRaises(ValueError):
                rt.light_curve([0, V], [1], [comp], [1])
        with self.assertRaises(ValueError):
            rt.line_847(*BALL, 40, [800, 790])


if __name__ == "__main__":
    unittest.main()
