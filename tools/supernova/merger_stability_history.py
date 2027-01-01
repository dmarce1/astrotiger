"""Bounded-memory tracer and restart checks for Phase A."""

from itertools import product
from math import isclose, isfinite

import numpy as np

from .merger_stability_profiles import SUN


class Stream:
    """Track original donor seeds across the moving L1 plane and a primary sphere."""

    def __init__(self, history, base, radius):
        self.history = history
        self.radius = radius
        self.edges = np.array([base, .5 * (base + radius), radius, radius + (radius - base)])
        self.radial = np.zeros((2, len(self.edges) + 1))
        self.state = np.zeros(len(history.seeds), dtype=np.uint8)
        self.he = history.names.index('he4') + 1
        self.seed_he = self.seed_rich_he = 0.
        self.first = self.crossing = None
        self.transferred = self.free = self.arrived = 0.
        self.peak_rise = 0.
        self.hot_id = self.hot_cycle = None
        self.hot_state = None

    def bin_helium(self, frame, primary, sample, seeds, state):
        mask = state == 0
        r = sample[mask, :3] - primary
        bins = np.searchsorted(self.edges, np.sqrt(np.einsum('ij,ij->i', r, r)))
        mass = np.multiply(seeds[mask, 0], seeds[mask, self.he], dtype=float)
        self.radial[frame] += np.bincount(bins, weights=mass, minlength=len(self.edges) + 1)

    @staticmethod
    def _clock_value(t):
        # Compare represented times without narrowing to float32 or losing integer ticks.
        return t.item() if isinstance(t, np.generic) else t

    def observe(self, cycle, row, switch):
        h = self.history
        if (cycle >= len(h.times)
                or self._clock_value(h.times[cycle]) != self._clock_value(row['time_s'])):
            raise ValueError('Tracer clock differs from accepted binary history')
        if not cycle and not row['L1_valid']:
            raise ValueError('Need initial L1 for donor tags')
        primary, secondary, saddle, velocity = (
            np.array([row[k + d] for d in 'xyz'])
            for k in ('primary_', 'secondary_', 'L1_', 'primary_v'))
        axis = secondary - primary
        length = float(h.units[1]) * float(h.units[2])
        if not isfinite(length) or length <= 0:
            raise ValueError('Invalid tracer box length')
        for start in range(0, len(self.state), 8192):
            sl = slice(start, start + 8192)
            state, seeds, sample = self.state[sl], h.seeds[sl], h.rows[cycle, sl]
            # Match captureHydro's half-open normalized box. The transform
            # is monotone, so only the two extrema need to be normalized.
            position = sample[:, :3]
            if (not np.isfinite(sample).all() or np.any(sample[:, 6:8] <= 0)
                    or np.any(sample[:, 8] < 0) or np.any(sample[:, 9] > 0)
                    or float(position.min()) / length + .5 < 0
                    or float(position.max()) / length + .5 >= 1):
                raise ValueError('Invalid or escaped tracer')
            if not cycle:
                if (not np.isfinite(seeds).all() or np.any(seeds[:, 0] <= 0)
                        or np.any(seeds[:, 1:] < 0)
                        or np.any(abs(seeds[:, 1:].sum(axis=1, dtype=float) - 1.) > 1.e-12)):
                    raise ValueError('Invalid tracer seeds')
                state[:] = (sample[:, :3] - saddle) @ axis > 0
                he = np.multiply(seeds[:, 0], seeds[:, self.he], dtype=float)
                self.seed_he += float(he[state == 0].sum())
                rich = (state == 0) & (sample[:, 6] >= 1.) & (seeds[:, self.he] > .5)
                self.seed_rich_he += float(he[rich].sum())
                self.bin_helium(0, primary, sample, seeds, state)
                continue
            if cycle == len(h.times) - 1:
                self.bin_helium(1, primary, sample, seeds, state)
            rise = sample[:, 7] - h.rows[0, sl, 7]
            j = int(rise.argmax())
            if rise[j] > self.peak_rise:
                self.peak_rise, self.hot_id, self.hot_cycle = float(rise[j]), start + j, cycle
                self.hot_state = dict(initial_rho_T=h.rows[0, start + j, 6:8].tolist(),
                                      rho_T=sample[j, 6:8].tolist(),
                                      position_cm=sample[j, :3].tolist(),
                                      seed_X_He=float(seeds[j, self.he]))
            if row['L1_valid']:
                crossed = (state == 1) & ((sample[:, :3] - saddle) @ axis <= 0)
                dm = float(seeds[crossed, 0].sum(dtype=float))
                self.transferred += dm
                if dm and self.crossing is None:
                    self.crossing = cycle
                if switch is not None and cycle > switch['cycle']:
                    self.free += dm
                state[crossed] = 2
            pending = np.flatnonzero(state == 2)
            if not pending.size:
                continue
            r = sample[pending, :3] - primary
            v = sample[pending, 3:6] - velocity
            inside = (np.einsum('ij,ij->i', r, r) <= self.radius**2)
            hit = pending[inside & (np.einsum('ij,ij->i', r, v) < 0)]
            if hit.size:
                state[hit] = 3
                self.arrived += float(seeds[hit, 0].sum(dtype=float))
                if self.first is None:
                    j = int(hit[0])
                    self.first = dict(cycle=cycle, id=start + j, time_s=row['time_s'],
                                      speed_cm_s=float(np.linalg.norm(sample[j, 3:6] - velocity)),
                                      position_cm=sample[j, :3].tolist(),
                                      previous_rho_T=h.rows[cycle - 1, start + j, 6:8].tolist(),
                                      rho_T=sample[j, 6:8].tolist(),
                                      seed_X=dict(zip(h.names, seeds[j, 1:].tolist())))

    def finish(self, count):
        if count != len(self.history.times):
            raise ValueError('Extra tracer frames')
        if count == 1:
            self.radial[1] = self.radial[0]
        return dict(primary_seed_He_g=self.seed_he, primary_rich_seed_He_g=self.seed_rich_he,
                    primary_bin_edges_cm=self.edges.tolist(),
                    initial_primary_seed_He_by_radius_g=self.radial[0].tolist(),
                    final_primary_seed_He_by_radius_g=self.radial[1].tolist(),
                    first_crossing_cycle=self.crossing, crossed_g=self.transferred,
                    first_crossings_after_release_g=self.free, arrived_g=self.arrived,
                    sphere_entry_candidate=self.first, max_tracer_rise_K=self.peak_rise,
                    hot_id=self.hot_id, hot_cycle=self.hot_cycle, hot_state=self.hot_state)


def checkpoint(directory, report):
    """Require a complete published prefix and check the initial floor inventory."""
    import h5py
    with h5py.File(directory / 'restart.h5', 'r') as f:
        a = f.attrs

        def scalar(key):
            value = a.get('dwd_' + key)
            if not isinstance(value, np.float64) or not isfinite(value):
                raise ValueError(f'Invalid or missing dwd_{key} scalar')
            return float(value)

        # Audit the markers the writer emits, including absence in older formats.
        version = scalar('Double_Det_version')
        if (version not in (1, 2, 3) or ('dwd_burning' in a) != (version != 1)
                or ('dwd_rotation_limiter' in a) != (version == 3)
                or (version == 3 and scalar('rotation_limiter') != 1)):
            raise ValueError('Inconsistent Double_Det restart version or mode')
        burning = 1 if version == 1 else scalar('burning')
        drive, cutoff = scalar('drive_cm_s'), scalar('l1_cutoff')
        if (burning not in (0, 1) or burning != report['burning']
                or not -1.e7 <= drive <= 0 or drive != -1.e5 * report['drive_km_s']
                or (version == 1 and drive != -1.e7) or cutoff != report['cutoff']):
            raise ValueError('Restart settings differ from requested control')
        if cutoff != 1.e4:
            if version == 1 or drive == 0 or not 0 < cutoff < 1.e4 or scalar('regression') != 1:
                raise ValueError('Invalid regression cutoff in restart')

        length = scalar('length_cm')
        for key, name in (('binary_bytes', 'binary.csv'), ('tracer_bytes', 'tracers.bin')):
            if scalar(key) != (directory / name).stat().st_size:
                raise ValueError(f'Unmatched {name} checkpoint prefix')
        if (length <= 0 or a['cycle'] != report['steps'] or a['time'] * (length / 1.e8) != report['time_s']
                or f['rho'].shape[-1] != report['cells']):
            raise ValueError('Stale grid or clock in restart')
        driving, switch = scalar('driving'), scalar('switch_time')
        if (driving not in (0, 1) or driving != report['driving']
                or (driving and switch != -1)
                or (not driving and switch * (length / 1.e8) != report['switched_s'])):
            raise ValueError('Different drive latch in restart')
        mass = 1.e6 * length**3
        energy, angular = mass * 1.e16, mass * 1.e8 * length
        for key, expected, unit in (
                ('initial_mass', report['initial_mass_g'], mass),
                ('initial_energy', report['initial_energy_erg'], energy),
                ('initial_J', report['initial_Jz'], angular),
                ('drive_work', report['final']['drive_work_erg'], energy),
                ('drive_dJ', report['final']['drive_dJz'], angular),
                ('heat', report['final']['heat_erg'], energy),
                ('escaped_mass', report['final']['escaped_g'], mass),
                ('escaped_energy', report['final']['escaped_erg'], energy),
                ('escaped_J', report['final']['escaped_Jz'], angular)):
            if not isclose(scalar(key) * unit, expected, rel_tol=2.e-15):
                raise ValueError(f'Restart budget differs in {key}')
        background = scalar('atmosphere') * mass
        if (not background >= 0 or not isclose(report['initial_mass_g'] - background,
                                                1.6 * SUN, rel_tol=1.e-8)
                or abs((report['initial_He_g'] - background) / SUN - .02) > 1.e-8):
            raise ValueError('Atmosphere-corrected inventory mismatch')
        return background


def compare(a, b):
    """Bitwise compare physical data, including correction modes. Ignore HDF5 packing."""
    import h5py
    if a.samefile(b):
        raise ValueError('Expected distinct runs')
    for name in ('primary.data', 'secondary.data', 'binary.csv', 'tracers.bin'):
        with (a / name).open('rb') as x, (b / name).open('rb') as y:
            while True:
                block = x.read(1 << 18)
                if block != y.read(1 << 18):
                    raise ValueError(f'Restart differs in {name}')
                if not block:
                    break

    def check(x, y):
        if set(x.attrs) != set(y.attrs):
            raise ValueError(f'Restart metadata differs in {x.name}')
        for k, v in x.attrs.items():
            u, w = np.asarray(v), np.asarray(y.attrs[k])
            if u.dtype != w.dtype or u.shape != w.shape or u.tobytes() != w.tobytes():
                raise ValueError(f'Restart differs in {x.name} attribute {k}')
        if isinstance(x, h5py.Group):
            if not isinstance(y, h5py.Group) or set(x) != set(y):
                raise ValueError(f'Restart group differs in {x.name}')
            for key in x:
                check(x[key], y[key])
            return
        if not isinstance(y, h5py.Dataset) or x.shape != y.shape or x.dtype != y.dtype:
            raise ValueError(f'Restart shape or type differs in {x.name}')
        if not x.shape:
            if x[()].tobytes() != y[()].tobytes():
                raise ValueError(f'Restart differs in {x.name}')
            return
        for index in product(*(range(n) for n in x.shape[:-1])):
            for start in range(0, x.shape[-1], 32768):
                sl = index + (slice(start, start + 32768),)
                if x[sl].tobytes() != y[sl].tobytes():
                    raise ValueError(f'Restart differs in {x.name} at {sl}')

    with h5py.File(a / 'restart.h5', 'r') as x, h5py.File(b / 'restart.h5', 'r') as y:
        check(x, y)
