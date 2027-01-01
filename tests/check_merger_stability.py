"""Phase A instrument checks. The orbit and crossing fixtures do not evolve gas."""

import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.supernova.merger_stability import audit, read_rows, require_detached, residuals
from tools.supernova.merger_stability_history import Stream
from tools.supernova.merger_stability_profiles import G, SUN, Zone, inventory, remap, resolution_study

A = 2.88e9
GM = G * 1.6 * SUN
PERIOD = 2 * math.pi * math.sqrt(A**3 / GM)
SPEED = math.sqrt(GM / A)


def sample(i, time, r, v, boost=0.):
    row = dict(cycle=i, time_s=time, a_cm=abs(r), primary_mass_g=SUN, secondary_mass_g=.6 * SUN,
               driving=0, switched_s=0., L1_valid=1, point_mass_L1=0, L1_rho=1.e-5,
               escaped_g=0., escaped_erg=0., escaped_Jz=0., drive_work_erg=0., drive_dJz=0.,
               heat_erg=0., mass_g=1.6 * SUN, energy_erg=-1.e50, Jz=5.e50, mass_error_g=0.,
               energy_error_erg=0., Jz_error=0., He4_g=.02 * SUN, He_dominated_g=.015 * SUN,
               Ni56_g=0., cells=12, level=1, poisson_width=16, dx_min_cm=5.e8, dense_peak_K=1.e7,
               He_T_K=1.e7, CO_T_K=1.e7, L1_x=.15 * A, L1_y=0., L1_z=0.)
    for fuel in ('He', 'CO'):
        row.update({fuel + '_' + field: 0. for field in ('rho', 'X', 'r_cm', 'x', 'y', 'z')})
    for star, x in [('primary_', -.375), ('secondary_', .625)]:
        row.update({star + 'x': x*r.real + boost*time, star + 'y': x*r.imag, star + 'z': 0.,
                    star + 'vx': x*v.real + boost, star + 'vy': x*v.imag, star + 'vz': 0.})
    return row


def orbit(steps, boost=0.):
    """One isolated point-mass orbit by kick-drift-kick, no nuclear or drive terms."""
    dt = PERIOD / steps
    r, v = complex(A), 1j * SPEED
    for i in range(steps + 1):
        row = sample(i, i * dt, r, v, boost)
        e = .375 * SUN * (.5 * abs(v)**2 - GM / abs(r)) + .8 * SUN * boost**2
        j = .375 * SUN * (r.conjugate() * v).imag
        if not i:
            e0, j0 = e, j
        row.update(energy_erg=e, Jz=j, energy_error_erg=e - e0, Jz_error=j - j0)
        yield row
        v -= .5 * dt * GM * r / abs(r)**3
        r += dt * v
        v -= .5 * dt * GM * r / abs(r)**3


def switched(rate=100.):
    # A single circular impulse, equality at the next endpoint, then recede.
    f = math.sqrt(1 - rate * 1.e5 / A)
    for i, density in enumerate((1., 9999., 10000., 1.)):
        v = SPEED * (f if i else 1)
        row = sample(i, i, complex(A), 1j*v)
        row.update(L1_rho=density, driving=int(i < 2), switched_s=-1 if i < 2 else 2)
        row['drive_work_erg'] = .5 * .375 * SUN * (v*v - SPEED*SPEED)
        row['drive_dJz'] = .375 * SUN * A * (v - SPEED)
        row['energy_erg'] += row['drive_work_erg']
        row['Jz'] += row['drive_dJz']
        yield row


class Controls(unittest.TestCase):
    def test_input(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / 'binary.csv'
            for invalid in ('cycle,time_s\n0,nan\n', 'cycle,cycle\n0,0\n',
                            'cycle,time_s\n0,0\n2,3\n', 'cycle,time_s\n0\n'):
                path.write_text(invalid)
                with self.assertRaises(ValueError):
                    list(read_rows(path))

    def test_period(self):
        errors = []
        for n in (128, 256, 512):
            result = audit(orbit(n), 0., False)
            errors.append(result['max_relative_separation'])
            self.assertAlmostEqual(result['phase_turns'], 1., delta=.001)
            self.assertLess(result['max_axis_drift_cm'], 1.e-5)
            self.assertLess(result['max_osculating_e'], .002)
            self.assertLess(result['max_relative_errors']['energy_erg'], 2.e-6)
            self.assertLess(result['max_relative_errors']['Jz'], 1.e-13)
        for a, b in zip(errors, errors[1:]):
            self.assertAlmostEqual(a/b, 4., delta=.02)
        translated = audit(orbit(512, 3.e7), 0., True)
        self.assertAlmostEqual(translated['max_relative_separation'], errors[-1])
        self.assertAlmostEqual(translated['max_axis_drift_cm'] / PERIOD, 3.e7)
        require_detached(dict(translated, phase_turns=1.))
        for key, value in [('phase_turns', .99), ('drive_km_s', 50.), ('max_L1_rho', 1.e4),
                           ('missing_L1_samples', 1), ('fallback_samples', 1)]:
            with self.assertRaises(ValueError):
                require_detached({**translated, 'phase_turns': 1., key: value})
        print('Reduced one-period max |da/a| at 128/256/512 steps:', errors)

    def test_orbit_phase(self):
        def track(*points):
            return [sample(i, i, A * p, 1j * SPEED * p) for i, p in enumerate(points)]

        # 0, pi, -pi/2, 0 previously passed as a full turn despite the ambiguous first step.
        for points in ((1, -1, -1j, 1), (-1, 1)):
            with self.subTest(points=points), self.assertRaisesRegex(ValueError, 'phase'):
                audit(track(*points), 0., False)
        rows = track(1, 1j, -1, -1j, 1)
        for star in ('primary_', 'secondary_'):
            rows[0][star + 'z'] = rows[0][star + 'x']
            rows[0][star + 'x'] = 0.
        with self.subTest(projection=0), self.assertRaisesRegex(ValueError, 'phase'):
            audit(rows, 0., False)

        for sign in (-1, 1):
            wrapped = audit(track(-1 + sign * 1j, -1 - sign * 1j), 0., False)
            self.assertAlmostEqual(wrapped['phase_turns'], sign * .25)
            near = audit(track(1, complex(-1., sign * math.ulp(math.pi))), 0., False)
            self.assertTrue(.49 < sign * near['phase_turns'] < .5)

        rows = track(1, 1j, -1, -1j, 1)
        report = audit(rows, 0., False)
        self.assertEqual(report['phase_turns'], 1.)
        require_detached(report)
        cutoff = report['cutoff']
        require_detached(dict(report, max_L1_rho=math.nextafter(cutoff, 0.)))
        for density in (-1., cutoff):
            with self.subTest(density=density), self.assertRaises(ValueError):
                require_detached(dict(report, max_L1_rho=density))
        for value in (math.nan, math.inf):
            for key in ('phase_turns', 'max_L1_rho', 'cutoff'):
                with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                    require_detached({**report, key: value})
            rows[1]['L1_rho'] = value
            with self.subTest(density=value), self.assertRaisesRegex(ValueError, 'L1'):
                audit(rows, 0., False)

    def test_non_axis_half_turn(self):
        def phase(p, q):
            rows = [sample(i, i, A * r, 1j * SPEED * r) for i, r in enumerate((p, q))]
            return audit(rows, 0., False)['phase_turns']

        for sign in (-1, 1):
            # Independent atan2 roundings can wrap a half turn one ulp inside the limit.
            p = complex(1., sign * 5 * 2.**-54)
            for q in (-p, -2 * p):
                for a, b in ((p, q), (q, p)):
                    with self.subTest(a=a, b=b), self.assertRaisesRegex(ValueError, 'phase'):
                        phase(a, b)
            near = complex(-1., p.imag)
            self.assertTrue(.49 < sign * phase(p, near) < .5)
            self.assertTrue(.49 < -sign * phase(near, p) < .5)

    def test_latch(self):
        for rate in (50., 100.):
            rows = list(switched(rate))
            self.assertEqual(audit(rows, rate)['switch_cycle'], 2)
            for index, key, value in [(1, 'L1_valid', 0), (2, 'L1_rho', 9999.),
                                      (3, 'driving', 1), (2, 'drive_work_erg', 0.),
                                      (1, 'drive_dJz', -1.), (3, 'time_s', 2.)]:
                with self.subTest(index=index, key=key), self.assertRaises(ValueError):
                    bad = rows.copy()
                    bad[index] = {**rows[index], key: value}
                    audit(bad, rate)

    def test_budget(self):
        first = dict(mass_g=10., energy_erg=-100., Jz=50.)
        for sign in (-1, 1):
            row = dict(mass_g=10.5 - sign, escaped_g=sign, atmosphere_delta_g=.5,
                       energy_erg=-100 + 3 - 4 + 2 + 5*sign, heat_erg=3., drive_work_erg=-4.,
                       atmosphere_delta_erg=2., escaped_erg=-5*sign,
                       Jz=50 - 7 - 1 - sign, drive_dJz=-7., atmosphere_delta_Jz=-1.,
                       escaped_Jz=sign, Jz_error=0., mass_error_g=0., energy_error_erg=0., cycle=1)
            self.assertEqual(list(residuals(first, row)), [0., 0., 0.])
            row['escaped_erg'] = 0.
            with self.assertRaises(ValueError):
                list(residuals(first, row))
        rows = list(orbit(8))
        rows[-1]['heat_erg'] = 1.
        with self.assertRaises(ValueError):
            audit(rows, 0., False)

    def test_shell(self):
        star = [Zone(3.8, 10., 1.e7, 0.), Zone(4., 4., 8.e6, 1.)]
        fine = inventory(remap(star, .125))
        coarse = inventory(remap(remap(star, 1.), .125))
        self.assertAlmostEqual(fine['helium_g'], coarse['helium_g'])
        self.assertGreater(fine['rich_helium_g'], 0.)
        self.assertEqual(coarse['rich_helium_g'], 0.)
        self.assertEqual(fine['peak_K'], 1.e7)
        study = resolution_study(star, 16., (16, 32, 80))
        self.assertLess(study['radial_gravity'][-1]['max_shell_dg_over_g'], 1.e-12)
        self.assertGreater(study['radial_gravity'][0]['max_shell_dg_over_g'], 0.)

    def test_radial_grid(self):
        # A float32 grid must not round a nearby C/O interface onto its face.
        for offset in (2.**-26, 0., -2.**-26):
            boundary = 1. + offset
            star = [Zone(boundary, 1., 1.e7, 0.), Zone(2., 1., 8.e6, 1.)]
            core = 4 * math.pi / 3 * boundary**3
            helium = 4 * math.pi / 3 * (8. - boundary**3)
            for dx, phase in ((np.float32(1.), 0.), (2., np.float32(.5))):
                with self.subTest(offset=offset, phase=phase):
                    mapped = remap(star, dx, phase)
                    data = inventory(mapped)
                    self.assertTrue(math.isclose(data['helium_g'], helium, rel_tol=1.e-12))
                    self.assertTrue(math.isclose(data['mass_g'] - data['helium_g'], core, rel_tol=1.e-12))
                    self.assertEqual(mapped, remap(star, float(dx), float(phase)))

        with self.subTest(length=10.):
            star = [Zone(1., 1., 1.e7, 0.), Zone(2., 1., 8.e6, 1.)]
            study = resolution_study(star, np.float32(10.), (3,))
            self.assertEqual(float(study['radial_gravity'][0]['dx_cm']), 10. / 3)
            self.assertEqual(study, resolution_study(star, 10., (3,)))

    def test_radial_grid_scalars(self):
        star = [Zone(1., 1., 1.e7, 0.), Zone(2., 1., 8.e6, 1.)]
        for dx, phase in ((np.array(1.), 0.), (1., np.array(.5))):
            with self.subTest(dx=dx, phase=phase), self.assertRaisesRegex(ValueError, 'scalar'):
                remap(star, dx, phase)
        with self.assertRaisesRegex(ValueError, 'scalar'):
            resolution_study(star, np.array(10.), (3,))

    @unittest.skipUnless(np.finfo(np.longdouble).nmant > np.finfo(float).nmant,
                         'long double has no extra precision')
    def test_wide_radial_grid(self):
        star = [Zone(1., 1., 1.e7, 0.), Zone(2., 1., 8.e6, 1.)]
        below = np.nextafter(np.longdouble(1.), np.longdouble(0.))
        for dx, phase in ((below, 0.), (1., below)):
            with self.subTest(dx=dx, phase=phase):
                self.assertEqual(remap(star, dx, phase)[0].outer, below)
        length = np.nextafter(np.longdouble(4.), np.longdouble(5.))
        with self.subTest(length=length):
            study = resolution_study(star, length, (4,))
            self.assertEqual(study['radial_length_cm'], length)

    def test_stream_inputs(self):
        history = SimpleNamespace(seeds=np.array([[2., .5, .5]], dtype=np.float32),
                                  names=['he4', 'c12'], times=np.arange(4, dtype=np.float32),
                                  units=(1.e6, 1.e8, 80.), rows=np.zeros((4, 1, 10)))
        history.rows[:, 0, 6:8] = [1.e4, 1.e7]
        rows = list(switched())

        def check():
            return audit(rows, tracers=Stream(history, 4.e8, 5.e8))['stream']

        self.assertEqual(check()['primary_seed_He_g'], 1.)
        for cycle in (0, 3):
            for field, value in ((8, -1.), (9, 1.)):
                history.rows[cycle, 0, field] = value
                with self.subTest(cycle=cycle, field=field), self.assertRaisesRegex(ValueError, 'tracer'):
                    check()
                history.rows[cycle, 0, field] = 0.

        # Rounding the sum to float32 hides the excess mass fraction.
        history.seeds[0, 1:] = [1., 2.**-26]
        with self.subTest(field='seeds'), self.assertRaisesRegex(ValueError, 'seeds'):
            check()
        history.seeds[0, 1:] = [.5, .5]

        # Neither clock may round the other one to its own precision.
        later = math.nextafter(3., math.inf)
        for dtype, t, binary in ((np.float32, 3., later), (float, later, np.float32(3.))):
            history.times = np.array([0., 1., 2., t], dtype=dtype)
            rows[-1]['time_s'] = binary
            with self.subTest(clock=dtype), self.assertRaisesRegex(ValueError, 'clock'):
                check()

    def test_stream_seed_precision(self):
        # All inputs are exact in float32. The product and totals need more bits.
        m = 2**24
        seeds = np.array([[m - 1, .75, .25], [m, 1., 0.], [1., 1., 0.]], dtype=np.float32)
        history = SimpleNamespace(seeds=seeds, names=['he4', 'c12'], times=np.arange(4),
                                  units=(1.e6, 1.e8, 80.), rows=np.zeros((4, 3, 10)))
        history.rows[:, 0, 0] = -.375 * A
        history.rows[:, 1:, 0] = np.array([.625, .55, .45, -.3])[:, None] * A
        history.rows[:, 1:, 3] = -1.e8
        history.rows[:, :, 6:8] = [1.e4, 1.e7]
        result = audit(switched(), tracers=Stream(history, 4.e8, 5.e8))['stream']
        for key in ('primary_seed_He_g', 'primary_rich_seed_He_g'):
            with self.subTest(key=key):
                self.assertEqual(result[key], (m - 1) * .75)
        for key in ('initial_primary_seed_He_by_radius_g', 'final_primary_seed_He_by_radius_g'):
            with self.subTest(key=key):
                self.assertEqual(result[key], [(m - 1) * .75, 0., 0., 0., 0.])
        for key in ('crossed_g', 'first_crossings_after_release_g', 'arrived_g'):
            with self.subTest(key=key):
                self.assertEqual(result[key], m + 1)

    def test_stream_faces(self):
        history = SimpleNamespace(seeds=np.array([[2., 1.]]), names=['he4'], times=np.arange(4),
                                  units=(1.e6, 1.e8, 80.), rows=np.zeros((4, 1, 10)))
        history.rows[:, 0, 6:8] = [1.e4, 1.e7]
        half = 4.e9
        # The first float below the upper face still normalizes to 1.
        near = math.nextafter(half, 0.)
        inside = (-half, -near, math.nextafter(near, 0.))
        outside = (math.nextafter(-half, -math.inf), near, half, math.nextafter(half, math.inf))
        for cycle, axis in ((0, 0), (1, 1), (3, 2)):
            for x in inside + outside:
                history.rows[cycle, 0, axis] = x
                with self.subTest(cycle=cycle, x=x):
                    stream = Stream(history, 4.e8, 5.e8)
                    if x in inside:
                        audit(switched(), tracers=stream)
                    else:
                        with self.assertRaisesRegex(ValueError, 'tracer'):
                            audit(switched(), tracers=stream)
            history.rows[cycle, 0, axis] = 0.
        for seconds in (0., -1., math.nan, 1.e308):
            history.units = (1.e6, 1.e8, seconds)
            with self.subTest(seconds=seconds), self.assertRaisesRegex(ValueError, 'tracer'):
                audit(switched(), tracers=Stream(history, 4.e8, 5.e8))

    def test_stream_batch_boundary(self):
        n = 8193
        history = SimpleNamespace(seeds=np.ones((n, 2)), names=['he4'], times=[0.],
                                  units=(1.e6, 1.e8, 80.), rows=np.zeros((1, n, 10)))
        history.rows[0, :, 6:8] = [1.e4, 1.e7]
        row = next(switched())
        for index in (8191, 8192):
            history.rows[0, index, 1] = math.nextafter(4.e9, 0.)
            with self.subTest(index=index), self.assertRaisesRegex(ValueError, 'tracer'):
                Stream(history, 4.e8, 5.e8).observe(0, row, None)
            history.rows[0, index, 1] = 0.

    def test_stream(self):
        history = SimpleNamespace(seeds=np.array([[2., 1.]]), names=['he4'], times=np.arange(4),
                                  units=(1.e6, 1.e8, 80.), rows=np.zeros((4, 1, 10)))
        history.rows[:, 0, 0] = [.625*A, .55*A, .45*A, -.3*A]
        history.rows[:, 0, 3] = -1.e8
        history.rows[:, 0, 6:8] = [1.e4, 1.e7]
        history.rows[3, 0, 7] *= 1.3
        result = audit(switched(), tracers=Stream(history, 4.e8, 5.e8))['stream']
        self.assertEqual(result['first_crossings_after_release_g'], 2.)
        self.assertEqual(result['sphere_entry_candidate']['cycle'], 3)
        self.assertEqual(result['max_tracer_rise_K'], 3.e6)
        self.assertEqual(result['hot_state']['initial_rho_T'], [1.e4, 1.e7])
        self.assertEqual(result['hot_state']['rho_T'], [1.e4, 1.3e7])
        self.assertEqual(sum(result['final_primary_seed_He_by_radius_g']), 0.)
        history.rows[:, 0, 0] = -.375 * A
        history.rows[-1, 0, 0] += 5.e8
        history.rows[:, 0, 7] = 1.e7
        result = audit(switched(), tracers=Stream(history, 4.e8, 5.e8))['stream']
        self.assertEqual(result['primary_rich_seed_He_g'], 2.)
        self.assertEqual(result['initial_primary_seed_He_by_radius_g'], [2., 0., 0., 0., 0.])
        self.assertEqual(result['final_primary_seed_He_by_radius_g'], [0., 0., 2., 0., 0.])
        self.assertIsNone(result['sphere_entry_candidate'])
        self.assertEqual(result['max_tracer_rise_K'], 0.)
        history.times[-1] = 4
        with self.assertRaises(ValueError):
            audit(switched(), tracers=Stream(history, 4.e8, 5.e8))


class Restart(unittest.TestCase):
    def test_checkpoint(self):
        import h5py
        from tools.supernova.merger_stability_history import checkpoint
        with TemporaryDirectory() as directory:
            root = Path(directory)
            for name in ('binary.csv', 'tracers.bin'):
                (root / name).touch()

            def check(report, **overrides):
                with h5py.File(root / 'restart.h5', 'w') as f:
                    f['rho'] = np.zeros((1, report['cells']))
                    f.attrs.update(cycle=report['steps'], time=float(report['time_s']), dwd_length_cm=1.e8,
                                   dwd_driving=float(report['driving']), dwd_switch_time=float(report['switched_s']),
                                   dwd_binary_bytes=0., dwd_tracer_bytes=0., dwd_l1_cutoff=report['cutoff'],
                                   dwd_drive_cm_s=-1.e5 * report['drive_km_s'], dwd_regression=1.,
                                   dwd_initial_mass=1.6 * SUN / 1.e30, dwd_atmosphere=0.,
                                   dwd_initial_energy=report['initial_energy_erg'] / 1.e46,
                                   dwd_initial_J=report['initial_Jz'] / 1.e46,
                                   dwd_heat=0., dwd_escaped_mass=0., dwd_escaped_energy=0., dwd_escaped_J=0.,
                                   dwd_drive_work=report['final']['drive_work_erg'] / 1.e46,
                                   dwd_drive_dJ=report['final']['drive_dJz'] / 1.e46)
                    f.attrs.update(overrides)
                return checkpoint(root, report)

            report = audit(switched())
            reference = dict(dwd_Double_Det_version=1.)
            comparison = dict(dwd_Double_Det_version=2., dwd_burning=1.)
            limited = dict(dwd_Double_Det_version=3., dwd_burning=1., dwd_rotation_limiter=1.)
            self.assertEqual(check(report, **reference), 0.)
            slow = audit(switched(50.), 50.)
            lowered = audit(switched(), cutoff=9999.5)
            for mode in (comparison, limited):
                for control in (report, slow, lowered, audit(orbit(8), 0.), audit(list(switched())[:2])):
                    self.assertEqual(check(control, **mode), 0.)
                passive = {**mode, 'dwd_burning': 0.}
                self.assertEqual(check(audit(orbit(8), 0., False), **passive), 0.)
                with self.assertRaises(ValueError):
                    check(report, **passive)

            for key, value in [('dwd_drive_dJ', 0.), ('dwd_drive_cm_s', 0.), ('dwd_burning', 1.),
                               ('dwd_atmosphere', .1), ('dwd_switch_time', 3.), ('dwd_binary_bytes', 4.),
                               ('dwd_driving', np.array([0.])), ('dwd_l1_cutoff', np.float32(1.e4)),
                               ('dwd_escaped_mass', math.nan), ('dwd_tracer_bytes', 0)]:
                with self.subTest(field=key), self.assertRaises(ValueError):
                    check(report, **reference, **{key: value})

            for mode in ({}, dict(dwd_Double_Det_version=4.), dict(dwd_Double_Det_version=math.inf),
                         dict(dwd_Double_Det_version=2.), dict(dwd_Double_Det_version=3., dwd_rotation_limiter=1.),
                         dict(dwd_Double_Det_version=3., dwd_burning=1.), dict(comparison, dwd_burning=2.),
                         dict(reference, dwd_burning=0.), dict(reference, dwd_rotation_limiter=1.),
                         dict(comparison, dwd_rotation_limiter=0.), dict(limited, dwd_rotation_limiter=0.)):
                with self.subTest(mode=mode), self.assertRaises(ValueError):
                    check(report, **mode)
            for control, mode in ((slow, reference), (lowered, reference),
                                  (lowered, dict(comparison, dwd_regression=0.)),
                                  (audit(orbit(8), 0., cutoff=1.), comparison)):
                with self.subTest(drive=control['drive_km_s'], cutoff=control['cutoff'], mode=mode):
                    with self.assertRaises(ValueError):
                        check(control, **mode)

    def test_compare(self):
        import h5py
        from tools.supernova.merger_stability_history import compare
        with TemporaryDirectory() as a, TemporaryDirectory() as b:
            a, b = Path(a), Path(b)
            for root in (a, b):
                for name in ('primary.data', 'secondary.data', 'binary.csv', 'tracers.bin'):
                    (root / name).write_bytes(b'abc')
                with h5py.File(root / 'restart.h5', 'w') as f:
                    f.attrs['cycle'] = 1
                    f['rho'] = np.zeros((2, 4))
                    f['species_modes'] = np.ones((2, 3, 6))
            compare(a, b)
            with h5py.File(b / 'restart.h5', 'r+') as f:
                f['species_modes'][1, 2, 5] = 0.
            with self.assertRaisesRegex(ValueError, 'species_modes'):
                compare(a, b)
            with h5py.File(b / 'restart.h5', 'r+') as f:
                f['species_modes'][1, 2, 5] = 1.
                f.attrs['cycle'] = 2
            with self.assertRaisesRegex(ValueError, 'cycle'):
                compare(a, b)
            (b / 'tracers.bin').write_bytes(b'abd')
            with self.assertRaisesRegex(ValueError, 'tracers.bin'):
                compare(a, b)


if __name__ == '__main__':
    unittest.main()
