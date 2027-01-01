"""Audit accepted Double_Det synchronizations. See docs/merger_stability.md."""

import argparse
import csv
import json
from math import atan2, dist, fsum, hypot, isclose, isfinite, pi, remainder, sqrt, ulp
from pathlib import Path

from .merger_stability_profiles import G, read_profile, resolution_study


def read_rows(path):
    with path.open(newline='') as f:
        reader = csv.DictReader(f, strict=True)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError('Empty or duplicate binary columns')
        for n, raw in enumerate(reader):
            if None in raw or None in raw.values():
                raise ValueError(f'Incomplete binary row {n}')
            row = {key: float(value) for key, value in raw.items()}
            if not all(map(isfinite, row.values())) or row['cycle'] != n:
                raise ValueError(f'Nonfinite or out-of-order binary row {n}')
            yield row


def vector(row, prefix):
    return tuple(row[prefix + d] for d in 'xyz')


def relative(row, prefix=''):
    return tuple(row['secondary_' + prefix + d] - row['primary_' + prefix + d] for d in 'xyz')


def orbit(row):
    r, v = relative(row), relative(row, 'v')
    a = hypot(*r)
    m, n = row['primary_mass_g'], row['secondary_mass_g']
    if min(a, m, n) <= 0 or not isclose(a, row['a_cm'], rel_tol=1.e-12):
        raise ValueError('Need two distinct measured components through first impact')
    if not (r[0] or r[1]):
        raise ValueError('Undefined orbital phase at zero projected separation')
    axis = tuple(row['primary_' + d] + n / (m + n) * x for d, x in zip('xyz', r))
    rv = fsum(x * u for x, u in zip(r, v))
    vv = fsum(u * u for u in v)
    gm = G * (m + n)
    eccentricity = hypot(*((vv / gm - 1 / a) * x - rv / gm * u for x, u in zip(r, v)))
    return axis, atan2(r[1], r[0]), eccentricity


def _antipodal(previous, row):
    # An exact half turn can round just inside the phase limit. Test the
    # projected determinant exactly without excluding nearby nonzero areas.
    def ratio(value):
        if hasattr(value, 'as_integer_ratio'):
            return value.as_integer_ratio()
        return int(value), 1  # NumPy integer scalar

    (x, xd), (y, yd) = map(ratio, relative(previous)[:2])
    (u, ud), (v, vd) = map(ratio, relative(row)[:2])
    return (x * u < 0 or y * v < 0) and x * v * yd * ud == y * u * xd * vd


def impulse(row, shrink):
    """Recover the expected source increments from *post*-impulse moments."""
    a = row['a_cm']
    q = -shrink / a
    if not -1 < q <= 0:
        raise ValueError('Invalid inspiral increment')
    m, n = row['primary_mass_g'], row['secondary_mass_g']
    mu = m * n / (m + n)
    r, v = relative(row), relative(row, 'v')
    w = fsum(x * u for x, u in zip(r, v)) / a**2
    transverse2 = fsum((u - x * w)**2 for x, u in zip(r, v))
    scale = sqrt(1 + q)
    work = .5 * mu * transverse2 * q / (1 + q)
    torque = mu * (r[0] * v[1] - r[1] * v[0]) * q / (scale * (1 + scale))
    return work, torque


# Signs are outward positive for boundary integrals and into the gas for sources.
BUDGET = (('mass_g', 'escaped_g', 'mass_error_g', ()),
          ('energy_erg', 'escaped_erg', 'energy_error_erg', ('heat_erg', 'drive_work_erg')),
          ('Jz', 'escaped_Jz', 'Jz_error', ('drive_dJz',)))
ATMOSPHERE = ('atmosphere_delta_g', 'atmosphere_delta_erg', 'atmosphere_delta_Jz')


def residuals(first, row):
    """Cumulative atmospheric corrections, if supplied, exclude the initial floor."""
    if any(k in row for k in ATMOSPHERE) and not all(k in row for k in ATMOSPHERE):
        raise ValueError('Incomplete atmospheric corrections')
    for (key, escaped, error, sources), atmosphere in zip(BUDGET, ATMOSPHERE):
        terms = [row[key], -first[key], row[escaped], -row.get(atmosphere, 0.)]
        terms.extend(-row[s] for s in sources)
        residual = fsum(terms)
        if abs(residual - row[error]) > 32 * ulp(max(map(abs, terms))):
            raise ValueError(f'Inconsistent {error} at cycle {row["cycle"]}')
        yield residual


def audit(rows, drive_km_s=100., burning=True, cutoff=1.e4, tracers=None):
    """One pass over accepted steps, with O(1) orbit and budget storage."""
    if not (0 <= drive_km_s < float('inf') and 0 < cutoff < float('inf')):
        raise ValueError('Invalid control settings')
    first = previous = switch = None
    angle = max_a = max_e = max_axis = max_loss = max_l1 = 0.
    errors = [0.] * 3
    regrids = fallback = missing = 0
    peaks = dict.fromkeys(('He_T_K', 'CO_T_K', 'dense_peak_K'), 0.)
    hot = {}
    for i, row in enumerate(rows):
        t = row['time_s']
        axis, phi, ecc = orbit(row)
        if row['cycle'] != i or any(row[k] not in (0, 1) for k in ('driving', 'L1_valid', 'point_mass_L1')):
            raise ValueError('Bad cycle or orbit flag')
        if not i:
            first = previous = row
            origin, last = axis, phi
            if t or any(row[k] for k in ('drive_work_erg', 'drive_dJz', 'heat_erg',
                                        'escaped_g', 'escaped_erg', 'escaped_Jz')) or any(
                                            row.get(k, 0) for k in ATMOSPHERE):
                raise ValueError('Expected fresh zero-time ledger')
        elif t <= previous['time_s'] or row['escaped_g'] < previous['escaped_g']:
            raise ValueError('Non-increasing time or inward diode flux')
        if not burning and row['heat_erg']:
            raise ValueError('Nonzero nuclear heat in passive control')
        if switch is None and drive_km_s:
            if not row['L1_valid'] or row['L1_rho'] < 0:
                raise ValueError('Lost L1 during driving')
            if row['L1_rho'] >= cutoff:
                switch = row
        driving = bool(drive_km_s and switch is None)
        expected_time = -1 if driving else switch['time_s'] if switch else 0.
        if driving != row['driving'] or row['switched_s'] != expected_time:
            raise ValueError(f'Incorrect L1 latch at cycle {i}')
        shrink = (t - previous['time_s']) * drive_km_s * 1.e5 if driving else 0.
        for k, expected in zip(('drive_work_erg', 'drive_dJz'), impulse(row, shrink)):
            actual = row[k] - previous[k]
            if (not shrink and actual) or not isclose(actual, expected, rel_tol=1.e-10,
                                                       abs_tol=32 * ulp(row[k])):
                raise ValueError(f'Wrong {k} at cycle {i}')
        for j, residual in enumerate(residuals(first, row)):
            errors[j] = max(errors[j], abs(residual))
        # Callers must sample more often than every half turn. Endpoints
        # alone cannot reveal extra revolutions between samples.
        step = remainder(phi - last, 2 * pi)
        if not -pi < step < pi or (abs(step) > pi / 2 and _antipodal(previous, row)):
            raise ValueError(f'Ambiguous orbital phase at cycle {i}')
        angle += step
        last = phi
        max_axis = max(max_axis, dist(axis, origin))
        max_a = max(max_a, abs(row['a_cm'] / first['a_cm'] - 1))
        max_e = max(max_e, ecc)
        max_loss = max(max_loss, first['secondary_mass_g'] - row['secondary_mass_g'])
        if row['L1_valid']:
            if not isfinite(row['L1_rho']) or row['L1_rho'] < 0:
                raise ValueError('Invalid L1 density')
            max_l1 = max(max_l1, row['L1_rho'])
        else:
            missing += 1
        fallback += int(row['point_mass_L1'])
        regrids += any(row[k] != previous[k] for k in ('cells', 'level', 'poisson_width'))
        for k in peaks:
            if row[k] > peaks[k]:
                peaks[k] = row[k]
                if k != 'dense_peak_K':
                    fuel = k.split('_')[0]
                    hot[fuel] = dict(cycle=i, time_s=t, temperature_K=row[k],
                                     **{col: row[fuel + '_' + col] for col in
                                        ('rho', 'X', 'r_cm', 'x', 'y', 'z')})
        if tracers is not None:
            tracers.observe(i, row, switch)
        previous = row
    if first is None:
        raise ValueError('No synchronizations')
    out = dict(steps=i, time_s=t, cells=int(row['cells']), driving=driving, switched_s=expected_time,
               drive_km_s=drive_km_s, burning=burning, cutoff=cutoff, initial_He_g=first['He4_g'],
               initial_mass_g=first['mass_g'], initial_energy_erg=first['energy_erg'],
               initial_Jz=first['Jz'], phase_turns=angle / (2 * pi), max_relative_separation=max_a,
               max_axis_drift_cm=max_axis, max_osculating_e=max_e, max_donor_loss_g=max_loss,
               max_L1_rho=max_l1, fallback_samples=fallback, missing_L1_samples=missing,
               observed_grid_changes=regrids, initial_a_cm=first['a_cm'],
               final_relative_separation=row['a_cm'] / first['a_cm'] - 1,
               initial_dx_cm=first['dx_min_cm'], initial_poisson_width=int(first['poisson_width']),
               peaks=peaks, peak_states=hot,
               initial_rich_He_fraction=first['He_dominated_g'] / first['He4_g'],
               switch_cycle=int(switch['cycle']) if switch else None,
               max_absolute_errors={b[0]: x for b, x in zip(BUDGET, errors)},
               max_relative_errors={b[0]: x / abs(first[b[0]]) if first[b[0]] else None
                                    for b, x in zip(BUDGET, errors)},
               final={k: row[k] for k in ('a_cm', 'mass_g', 'energy_erg', 'Jz', 'drive_work_erg',
                                          'drive_dJz', 'heat_erg', 'escaped_g', 'escaped_erg',
                                          'escaped_Jz', 'He4_g', 'He_dominated_g', 'Ni56_g')})
    if switch and t > switch['time_s']:
        out['post_switch_mean_donor_loss_g_s'] = (
            (switch['secondary_mass_g'] - row['secondary_mass_g']) / (t - switch['time_s']))
    if tracers is not None:
        out['stream'] = tracers.finish(i + 1)
    return out


def require_detached(report):
    if (report['drive_km_s'] or not 1 <= report['phase_turns'] < float('inf')
            or report['fallback_samples'] or report['missing_L1_samples']
            or not 0 <= report['max_L1_rho'] < report['cutoff'] < float('inf')):
        raise ValueError('Need at least one undriven turn with measured subthreshold L1 throughout')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--profiles-only', action='store_true')
    parser.add_argument('--radial-length-cm', type=float, default=8.e9,
                        help='box side for the independent radial projection sweeps')
    parser.add_argument('--drive-km-s', type=float, default=100.)
    parser.add_argument('--passive', action='store_true', help='expect no nuclear heat')
    parser.add_argument('--require-detached-orbit', action='store_true')
    parser.add_argument('--stream', action='store_true', help='read the O2TRAC01 history')
    parser.add_argument('--checkpoint', action='store_true')
    parser.add_argument('--peer', type=Path, help='continuous/restarted counterpart')
    args = parser.parse_args()
    if args.profiles_only and (args.stream or args.checkpoint or args.peer or args.require_detached_orbit):
        parser.error('Run checks require a binary history')
    root = args.directory
    result = {name: resolution_study(read_profile(root / f'{name}.data', mass), args.radial_length_cm)
              for name, mass in [('primary', 1.), ('secondary', .6)]}
    if not args.profiles_only:
        stream = None
        if args.stream:
            from .ejecta import History
            from .merger_stability_history import Stream
            shell = result['primary']['isolated']
            stream = Stream(History(root / 'tracers.bin'), shell['base_cm'], shell['radius_cm'])
        report = audit(read_rows(root / 'binary.csv'), args.drive_km_s, not args.passive, tracers=stream)
        if args.require_detached_orbit:
            require_detached(report)
        result['binary'] = report
        if args.checkpoint or args.peer:
            from .merger_stability_history import checkpoint, compare
            report['initial_atmosphere_g'] = checkpoint(root, report)
            if args.peer:
                compare(root, args.peer)
                report['restart_equal'] = True
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
