"""Run with python3 -B tests/check_orbital_budget.py from the project root."""

from math import fsum
import os
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from tools.supernova import merger_stability_history, merger_stability_profiles
from tools.supernova.orbital_budget import (dense_neighbour, diagnose, grid_moments, mixing_budget,
                                           rotation_enabled, surface)
from tools.supernova.validation import digest


class Budgets(unittest.TestCase):
    def setUp(self):
        # Unit cell width, zero bulk flow except at (x,y,z) = (.5,-.5,.5).
        f = self.enterContext(h5py.File('fixture.h5', 'w', driver='core', backing_store=False))
        self.f = f
        f.attrs.update(dwd_length_cm=2., order=3, base_width=2, block_size=2, patch_count=1,
                       refinement_ratio=2, max_level=1, helmholtz_density_unit=1.e6,
                       helmholtz_velocity_unit=1.e8)
        f['patches'] = [[0, 0, 0, 0, 2, 2, 2]]
        for name in ('rho', 'eg', 's_x', 's_y', 's_z'):
            f[name] = np.zeros((10, 8))
        f['rho'][0] = 1.
        f['s_x'][0, 5], f['s_y'][0, 5] = 2., 3.
        f['eg'][0, 5] = 7.5
        f['s_y'][3, 5], f['s_x'][2, 5] = .75, -.15
        f['rho'][3, 5], f['rho'][2, 5] = .20, .15
        f['s_y'][1, 5] = 8.  # Wrong axis. Must have no effect.
        f['s_x'][4:, 5] = 9.
        f['species_composition'] = np.frombuffer(b'C-12,He-4', dtype=np.uint8)
        f['species'] = np.repeat([[.25], [.75]], 8, axis=1)

    def test_rotation_metadata(self):
        for version in (1, 2):
            attrs = dict(dwd_Double_Det_version=version)
            self.assertFalse(rotation_enabled(attrs))
            attrs['dwd_rotation_limiter'] = 1
            with self.assertRaises(ValueError):
                rotation_enabled(attrs)
        attrs = dict(dwd_Double_Det_version=3, dwd_burning=0)
        for flag in (None, 0, 2):
            with self.assertRaises(ValueError):
                rotation_enabled(dict(attrs, dwd_rotation_limiter=flag))
        self.assertTrue(rotation_enabled(dict(attrs, dwd_rotation_limiter=1)))

    def test_angular_split(self):
        g, (i, h, center) = grid_moments(self.f, [.1, -.5, .25])
        self.assertEqual((i, h), (5, 1.))
        np.testing.assert_equal(center, [.5, -.5, .5])
        self.assertEqual(g['mass_g'], 8.e6)
        self.assertEqual(g['mean_Jz'], 2.5e14)
        self.assertAlmostEqual(g['linear_Jz'] / 1.e14, .15)
        self.assertAlmostEqual(g['bulk_linear_Jz'] / 1.e14, .05)
        self.assertAlmostEqual(g['relative_linear_Jz'] / 1.e14, .10)

    def set_leaves(self, rows, *, base=2, block=1, ratio=2):
        f = self.f
        f.attrs.update(base_width=base, block_size=block, patch_count=len(rows),
                       refinement_ratio=ratio, max_level=max(row[0] for row in rows))
        for field in ('patches', 'rho', 's_x', 's_y'):
            del f[field]
        f['patches'] = rows
        for name in ('rho', 's_x', 's_y'):
            f.create_dataset(name, (10, len(rows) * block**3), dtype='f8')
        f['rho'][0] = 1.
        return f

    def test_refined_width_and_orientation(self):
        # Replace a coarse cell by eight half-width children.
        rows = [[0, *p, *(np.add(p, 1))] for p in np.ndindex(2, 2, 2) if any(p)]
        rows += [[1, *p, *(np.add(p, 1))] for p in np.ndindex(2, 2, 2)]
        f = self.set_leaves(rows)
        f['s_x'][2, 7] = 3.
        g, (i, h, _) = grid_moments(f, [-.5, -.75, -.75])
        self.assertEqual((i, h), (11, .5))
        self.assertEqual(g['mass_g'], 8.e6)
        self.assertAlmostEqual(g['linear_Jz'] / 1.e14, -1. / 32)
        f['patches'][7] = rows[8]
        with self.assertRaisesRegex(ValueError, 'Overlapping'):
            grid_moments(f, [-.75, -.75, -.25])

    def test_duplicate_across_batches(self):
        # Each read covers 16 of the 64 patches. The tracer is in neither bad patch.
        corners = (np.multiply(i, 8) for i in np.ndindex(4, 4, 4))
        rows = [[0, *p, *(p + 8)] for p in corners]
        f = self.set_leaves(rows, base=32, block=8)
        self.assertEqual(grid_moments(f)[0]['mass_g'], 8.e6)
        f['patches'][-1] = rows[0]
        for position in (None, [.25, .25, .25]):
            with self.subTest(position=position), self.assertRaisesRegex(ValueError, 'Overlapping'):
                grid_moments(f, position)

    def test_refined_parent_overlap(self):
        # Interleaved coarse and fine rows. The file index must survive validation.
        rows = [[0, *p, *(np.add(p, 1))] for p in np.ndindex(2, 2, 2) if any(p)]
        rows += [[1, *p, *(np.add(p, 1))] for p in np.ndindex(3, 3, 3)]
        f = self.set_leaves(rows[::2] + rows[1::2], ratio=3)
        g, (i, h, _) = grid_moments(f, [-.5, -.5, -.5])
        self.assertEqual((i, h), (10, 1. / 3))
        self.assertAlmostEqual(g['mass_g'], 8.e6)
        f['patches'][0] = [0, 0, 0, 0, 1, 1, 1]
        with self.assertRaisesRegex(ValueError, 'Overlapping'):
            grid_moments(f)

    def test_tiny_coverage_hole(self):
        # At width 32768 one missing corner is below the floating volume tolerance.
        rows = [[0, *p, *(np.add(p, 1))] for p in np.ndindex(8, 8, 8) if any(p)]
        rows += [[level, *p, *(np.add(p, 1))] for level in range(1, 13)
                 for p in np.ndindex(2, 2, 2) if any(p)]
        with self.assertRaisesRegex(ValueError, 'Incomplete'):
            grid_moments(self.set_leaves(rows, base=8))

    def test_fractional_patch(self):
        with self.assertRaises(ValueError):
            grid_moments(self.set_leaves([[0, .5, 0, 0, 2.5, 2, 2]], block=2))

    def test_mesh_integer_bounds(self):
        f = self.f
        for key, bad in [('base_width', 2.5), ('max_level', 65536), ('refinement_ratio', 32768)]:
            original = f.attrs[key]
            f.attrs[key] = bad
            with self.subTest(key=key), self.assertRaises(ValueError):
                grid_moments(f)
            f.attrs[key] = original
        for value in (65536, 2**63):
            rows = np.array([[0, value, 0, 0, value + 2, 2, 2]], dtype=np.uint64)
            with self.subTest(value=value), self.assertRaises(ValueError):
                grid_moments(self.set_leaves(rows, block=2))

    def test_tracer_box_units(self):
        f = self.set_leaves([[0, 0, 0, 0, 8, 8, 8]], base=8, block=8)
        nominal = 8000000001.
        f.attrs.update(dwd_length_cm=nominal, max_level=1)
        # One ulp shorter after conversion to seconds and back in hydroUnits.
        length = np.nextafter(nominal, 0.)
        _, (i, h, center) = grid_moments(f, [-nominal / 4, 0., 0.])
        self.assertEqual(i, (1 * 8 + 4) * 8 + 4)
        self.assertEqual(h, length / 8)
        np.testing.assert_equal(center, np.array([1.5, 4.5, 4.5]) * h - length / 2)

    def test_tracer_finest_index(self):
        # At x=2/3 the binary64 normalized coordinate times 6 rounds to 5,
        # but times 18 gives just under 15. The writer coarsens 14 to 4.
        rows = [[0, *p, *(np.add(p, 1))] for p in np.ndindex(2, 2, 2) if p != (1, 1, 1)]
        corners = (np.add(p, 3) for p in np.ndindex(3, 3, 3))
        rows += [[1, *p, *(p + 1)] for p in corners]
        f = self.set_leaves(rows, ratio=3)
        f.attrs['max_level'] = 2  # No level 2 leaves yet.
        x = 2. / 3
        with self.subTest(mesh='coarse'):
            self.assertEqual(grid_moments(f, [x] * 3)[1][0], 20)
        # Refine (4,4,4). Independent per-level rounding can match two leaves.
        del rows[20]
        children = (np.add(p, 12) for p in np.ndindex(3, 3, 3))
        rows += [[2, *p, *(p + 1)] for p in children]
        f = self.set_leaves(rows, ratio=3)
        for point, index in ((np.nextafter(x, 0.), 59), (x, 59), (np.nextafter(x, 1.), 32)):
            with self.subTest(point=point):
                self.assertEqual(grid_moments(f, [point] * 3)[1][0], index)

    def test_tracer_domain(self):
        self.assertEqual(grid_moments(self.f, [-1.] * 3)[1][0], 0)
        self.assertEqual(grid_moments(self.f, [0.] * 3)[1][0], 7)
        for position in ([1., 0., 0.], [-1.01, 0., 0.], [np.nan, 0., 0.], [0.]):
            with self.subTest(position=position), self.assertRaises(ValueError):
                grid_moments(self.f, position)

    def test_closed_mixture(self):
        # Mix equal masses with specific energies 1 and 4 and relative speed 2.
        first = np.array([0., 0., 0., 0., 0., 0., 1., 1., 1.])
        last = np.array([0., 0., 0., 1., 0., 0., 2., 3., 3.])
        donor = np.array([1., 0., 0., 2., 0., 0., 5., 4., 4.])
        a, b = np.eye(2)
        budget = mixing_budget(first, last, donor, a, (a + b) / 2, b)
        self.assertEqual(budget['net_added_X'], b.tolist())
        self.assertEqual(budget['relative_kinetic_erg_cm3'], 1.)
        self.assertEqual(budget['remainder_erg_cm3'], 0.)
        last[8] += .25
        self.assertEqual(mixing_budget(first, last, donor, a, (a + b) / 2, b)['remainder_erg_cm3'], .5)
        self.assertIsNone(mixing_budget(first, first, donor, a, a, b))

    def test_small_density_gain(self):
        # For rho0=1 and rho1=1+d the signed gain per gram is q1 + (q1-q0)/d.
        d = 2.0**-52
        first = np.zeros(9)
        first[6], first[8] = 1., 3. * 2**52
        last = first.copy()
        last[6] += d
        x = np.array([.75, .25])
        for change in (0, 1):
            y = x + np.array([-d, d]) * change
            last[8] = first[8] - 2 * change
            budget = mixing_budget(first, last, first, x, y, x)
            with self.subTest(change=change, field='composition'):
                self.assertEqual(budget['net_added_X'], [y[0] - change, y[1] + change])
            with self.subTest(change=change, field='energy'):
                self.assertEqual(budget['net_added_e_erg_g'], last[8] - change * 2**53)

    def test_fast_tracer_energy(self):
        # Binary fractions keep the kinetic products exact with or without FMA.
        rho = 2.**-30
        f = self.f
        f['rho'][0, 5] = rho
        f['species'][:, 5] = [.25 * rho, .75 * rho]
        rows = np.zeros((2, 1, 10))
        rows[:, 0, :3] = [.5, -.5, .5]
        rows[:, 0, 6:8] = [1.e6 * rho, 5.e4]
        history = SimpleNamespace(names=['he4', 'c12'], rows=rows,
                                  seeds=np.array([[1.e6 * rho, .75, .25]]))
        _, cell = grid_moments(f, rows[-1, 0, :3])
        # In the second case the y term only survives after subtracting x.
        for velocity, total, thermal in (
                ((8., 8., 12.), 136 + 17 / 32768, 17 / 32768),
                ((16., 2.**-23, 0.), 128 + 2.**-12, 2.**-12 - 2.**-47)):
            for axis, v in zip('xyz', velocity):
                f['s_' + axis][0, 5] = rho * v
            f['eg'][0, 5] = rho * total
            rows[:, 0, 3:6] = np.array(velocity) * 1.e8
            target = thermal * 1.e16
            for offset in (0., -.125, .125):
                with self.subTest(velocity=velocity, offset=offset):
                    rows[-1, 0, 8] = target + offset
                    result = surface(f, cell, history, 0)
                    self.assertEqual(result['final_rho_T_e'][2], target + offset)
            # Converting to CGS first incorrectly adds 94 erg/g in the first case.
            for offset in (-94., 94.):
                rows[-1, 0, 8] = target + offset
                with self.subTest(velocity=velocity, offset=offset), self.assertRaisesRegex(
                        ValueError, 'checkpoint mean'):
                    surface(f, cell, history, 0)

    def test_cell_identity(self):
        rows = np.zeros((2, 4, 10))
        rows[0, :, 6] = [1.e6, 2.e6, 3.e6, 4.e6]
        rows[0, :, :3] = [[.5, -.5, .5], [-.5, -.5, .5], [-.5, .5, .5], [.5, .5, .5]]
        rows[1, 0, :3] = rows[0, 0, :3]
        rows[1, 0, 3:9] = [2.e8, 3.e8, 0., 1.e6, 1.e7, 1.e16]
        history = SimpleNamespace(names=['he4', 'c12'], rows=rows, seeds=np.array(
            [[1.e6, 1., 0.], [2.e6, 0., 1.], [3.e6, 1., 0.], [8.e6, 1., 0.]]))
        self.assertEqual(dense_neighbour(history, 0, 1.), 1)  # Skip diagonal and larger cell.
        _, cell = grid_moments(self.f, rows[-1, 0, :3])
        result = surface(self.f, cell, history, 0)
        self.assertEqual(result['final_cell_X'], [.75, .25])
        rows[0, 0, 0] -= 1.
        self.assertNotIn('mixing', surface(self.f, cell, history, 0))
        self.f['eg'][0, 5] += .01
        with self.assertRaisesRegex(ValueError, 'checkpoint mean'):
            surface(self.f, cell, history, 0)

    @unittest.skipUnless(os.getenv('OCTOII_VALIDATION_ARCHIVE'), 'optional S8 historical archive')
    def test_historical(self):
        root = Path(os.environ['OCTOII_VALIDATION_ARCHIVE']) / 'Release'
        manifest = root / 'Release.saved.sha'
        self.assertEqual(digest(manifest), '4800bd03c0a4080a92412b72173c285ecbfb97089acd168102ad777c722c1291')
        hashes = {name: sha for sha, name in map(str.split, manifest.read_text().splitlines())}
        for name, drive, burning in [('passive_one', 0., False), ('passive', 0., False),
                                     ('active', 0., True), ('reference', 100., True)]:
            case = root / 'cases' / name
            for filename in ('binary.csv', 'restart.h5', 'tracers.bin', 'primary.data', 'secondary.data'):
                path = case / filename
                self.assertEqual(digest(path), hashes[str(path.relative_to(root))])
            # These hash-pinned profiles predate the shared solar mass. Decode
            # the original file unit independently in each star. Never use
            # this adaptation to validate new solver outputs.
            units = []
            for profile in ('primary.data', 'secondary.data'):
                radius = 0.
                masses = []
                for line in reversed((case / profile).read_text().splitlines()[1:]):
                    _, outer, enclosed, rho, *_ = map(float, line.split())
                    masses.append(rho * merger_stability_profiles.volume(radius, outer))
                    radius = outer
                units.append(fsum(masses) / enclosed)
            self.assertAlmostEqual(units[0] / units[1], 1., places=14)
            with (patch.object(merger_stability_profiles, 'SUN', units[0]),
                  patch.object(merger_stability_history, 'SUN', units[0])):
                report = diagnose(case, drive, burning)
            sample = report['endpoint_sample']
            self.assertTrue(sample['matched_seed_volume'])
            self.assertEqual(report['heat_erg'], 0.)
            if name == 'passive_one':
                self.assertAlmostEqual(report['peak_rise_K'] / 1.e6, 19.815713, places=6)
                continue
            self.assertAlmostEqual(report['peak_rise_K'] / 1.e6, 35.226502, places=6)
            self.assertAlmostEqual(report['residual_Jz'] / 1.e44, -1.63227839)
            self.assertAlmostEqual(report['grid']['linear_Jz'] / 1.e44, -2.43957881)
            self.assertAlmostEqual(report['grid']['bulk_linear_Jz'] / 1.e44, -3.36913039)
            self.assertAlmostEqual(report['grid']['below_1_g_cm3_linear_Jz'] / 1.e42, -1.0450765)
            if drive:
                self.assertAlmostEqual(report['max_error_over_drive'], 8.04558, places=5)
            else:
                self.assertIsNone(report['max_error_over_drive'])
                self.assertEqual((sample['id'], sample['neighbour_id']), (11, 12))
                self.assertAlmostEqual(sample['final_cell_X'][0], .91943264)
                self.assertAlmostEqual(sample['mixing']['net_added_X'][1], .49148683)


if __name__ == '__main__':
    unittest.main()
