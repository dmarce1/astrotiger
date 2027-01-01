"""Split Double_Det endpoint moments and compare a surface cell with its initial neighbours."""

import argparse
import json
from math import isclose
from pathlib import Path

import h5py
import numpy as np

from .merger_stability import audit, read_rows, residuals
from .merger_stability_history import Stream, checkpoint
from .merger_stability_profiles import inventory, read_profile


def _check_coverage(leaves, root_width, ratio):
    """Collapse complete sibling groups without materializing the finest grid."""
    parents = np.empty((0, 3), dtype=leaves.dtype)
    for level in range(int(leaves[:, 0].max()), -1, -1):
        blocks = leaves[leaves[:, 0] == level, 1:]
        if len(parents):
            blocks = np.concatenate((blocks, parents))
        # A collision is either a repeated leaf or an ancestor of finer leaves.
        if len(np.unique(blocks, axis=0)) != len(blocks):
            raise ValueError('Overlapping checkpoint leaves')
        if level == 0:
            if len(blocks) != root_width**3:
                raise ValueError('Incomplete checkpoint coverage')
            return
        # Distinct blocks give at most ratio**3 children per parent.
        blocks //= ratio
        parents = np.unique(blocks, axis=0)
        if len(parents) * ratio**3 != len(blocks):
            raise ValueError('Incomplete checkpoint sibling group')


def grid_moments(f, position=None):
    """Use physical box-centred coordinates. Return the containing cell if requested."""
    a = f.attrs
    # configureHydro stores a time unit. Use the same reconstructed length
    # as seedLeaves, captureHydro and the native mass and angular scales.
    speed = float(a['helmholtz_velocity_unit'])
    if speed != 1.e8:
        raise ValueError('Invalid Double_Det velocity unit')
    length = speed * (float(a['dwd_length_cm']) / speed)

    def integer(name):
        value = a.get(name)
        if not isinstance(value, (int, np.integer)) or isinstance(value, bool):
            raise ValueError(f'Invalid integer {name}')
        return int(value)

    base, ratio, block = map(integer, ('base_width', 'refinement_ratio', 'block_size'))
    depth, count = integer('max_level'), integer('patch_count')
    # Double_Det uses fitsRefinement's 32768-cell limit. Bound every scale
    # before computing widths or narrowing level and block coordinates.
    if not (0 < block <= base <= 32768 and base % block == 0 and ratio >= 2 and depth >= 0):
        raise ValueError('Invalid checkpoint grid dimensions')
    widths_by_level = [base]
    for _ in range(depth):
        if widths_by_level[-1] > 32768 // ratio:
            raise ValueError('Invalid checkpoint refinement scale')
        widths_by_level.append(widths_by_level[-1] * ratio)
    widths_by_level = np.asarray(widths_by_level)
    patches, sx, sy, rho = (f[name] for name in ('patches', 's_x', 's_y', 'rho'))
    n = block**3
    total = n * len(patches)
    if (not 0 < length < float('inf') or not 0 < count <= (int(widths_by_level[-1]) // block)**3
            or patches.shape != (count, 7) or patches.dtype.kind not in 'iu'
            or rho.shape != (10, total) or sx.shape != rho.shape or sy.shape != rho.shape
            or a['order'] != 3 or a['helmholtz_density_unit'] != 1.e6):
        raise ValueError('Expected cubic Double_Det RK3 leaves in native units')
    if position is not None:
        # captureHydro locates once at the configured finest level, even if
        # unoccupied. ExchangePlanD::locate coarsens the resulting integer.
        unit = np.asarray(position, dtype=float) / length + .5
        if unit.shape != (3,) or not np.all((unit >= 0) & (unit < 1)):
            raise ValueError('Invalid or escaped tracer position')
        finest = widths_by_level[-1]
        index_by_level = (unit * finest).astype(np.int64) // (finest // widths_by_level)[:, None]
    # Box::flatten varies z fastest. Graded Legendre powers are 1,z,y,x,...
    local = np.arange(block, dtype=float) + .5
    per_batch = max(1, 8192 // n)
    leaves = np.empty((count, 4), dtype=np.uint16)
    cell = None
    sums = np.zeros(6, dtype=np.longdouble)
    for first in range(0, len(patches), per_batch):
        rows = patches[first:first + per_batch]
        if np.any(rows < 0) or np.any(rows > 32768):
            raise ValueError('Invalid patch coordinates')
        rows = rows.astype(np.int64, copy=False)
        levels, lo, hi = rows[:, 0], rows[:, 1:4], rows[:, 4:]
        if np.any(levels > depth):
            raise ValueError('Invalid refinement level')
        widths = widths_by_level[levels]
        if np.any(hi - lo != block) or np.any(hi > widths[:, None]) or np.any(lo % block):
            raise ValueError('Invalid patch box')
        batch = leaves[first:first + len(rows)]
        batch[:, 0] = levels
        batch[:, 1:] = lo // block
        h = length / widths
        volume = h**3
        sl = slice(first * n, (first + len(rows)) * n)
        x = (lo[:, 0, None] + local) * h[:, None] - .5 * length
        y = (lo[:, 1, None] + local) * h[:, None] - .5 * length
        shape = (-1, block, block, block)
        # Integrating x*s_y - y*s_x leaves only the two transverse linear modes.
        px, py, mass = sx[0, sl], sy[0, sl], rho[0, sl]
        if not np.all(mass > 0):
            raise ValueError('Invalid checkpoint density')
        means = (py.reshape(shape) * x[:, :, None, None]
                 - px.reshape(shape) * y[:, None, :, None])
        slopes = sy[3, sl] - sx[2, sl]
        bulk = (py * rho[3, sl] - px * rho[2, sl]) / mass
        if position is not None:
            ijk = index_by_level[levels]
            for p in np.flatnonzero(np.all((lo <= ijk) & (ijk < hi), axis=1)):
                if cell is not None:
                    raise ValueError('Overlapping leaves at tracer')
                j = ijk[p]
                index = (first + p) * n + np.ravel_multi_index(j - lo[p], (block,) * 3)
                cell = (int(index), float(h[p]), (j + .5) * h[p] - .5 * length)
        weight = volume * h / 6
        sums += (volume.sum() * n, volume @ mass.reshape(-1, n).sum(axis=1),
                 volume @ means.sum(axis=(1, 2, 3)),
                 weight @ slopes.reshape(-1, n).sum(axis=1),
                 weight @ bulk.reshape(-1, n).sum(axis=1),
                 weight @ np.where(mass < 1.e-6, slopes, 0.).reshape(-1, n).sum(axis=1))
    _check_coverage(leaves, base // block, ratio)
    if not np.isfinite(sums).all() or not isclose(sums[0], length**3, rel_tol=1.e-13):
        raise ValueError('Invalid checkpoint moments or volume')
    if position is not None and cell is None:
        raise ValueError('Missing tracer cell')
    return dict(mass_g=float(sums[1] * 1.e6), mean_Jz=float(sums[2] * 1.e14),
                linear_Jz=float(sums[3] * 1.e14), bulk_linear_Jz=float(sums[4] * 1.e14),
                relative_linear_Jz=float((sums[3] - sums[4]) * 1.e14),
                below_1_g_cm3_linear_Jz=float(sums[5] * 1.e14)), cell


def mixing_budget(initial, final, donor, x0, x1, xd):
    """Endpoint comparison with one initially adjacent cell. No flux inference."""
    v0, v1, vd = (s[3:6] for s in (initial, final, donor))
    r0, r1 = initial[6], final[6]
    e0, e1, ed = initial[8], final[8], donor[8]
    gain = r1 - r0
    if gain <= 0:
        return None
    # A tiny gain amplifies rounding of the two density products. Evaluate
    # their signed difference exactly for this one endpoint, then round once.
    from fractions import Fraction

    def exact(value):
        return Fraction(*value.as_integer_ratio())

    start, end = exact(r0), exact(r1)
    delta = end - start

    def added(before, after):
        if before == after:
            return float(after)
        return float((end * exact(after) - start * exact(before)) / delta)

    # The two parcels retain their specific internal energies. Dissipating
    # relative velocity while conserving total energy supplies the last term.
    contrast = gain * (ed - e0)
    kinetic = .5 * gain * (r0 / r1) * np.dot(vd - v0, vd - v0)
    observed = r1 * (e1 - e0)
    return dict(net_density_gain=gain,
                net_added_X=[added(a, b) for a, b in zip(x0, x1, strict=True)],
                donor_X=xd.tolist(), net_added_e_erg_g=added(e0, e1),
                donor_e_erg_g=ed, observed_excess_erg_cm3=observed,
                donor_contrast_erg_cm3=contrast, relative_kinetic_erg_cm3=kinetic,
                remainder_erg_cm3=observed - contrast - kinetic,
                velocity_residual_cm_s=(v1 - (r0 * v0 + gain * vd) / r1).tolist())


def dense_neighbour(history, j, h):
    """Densest face-adjacent equal-width seed, if one was retained."""
    origin = history.rows[0, j, :3]
    best, peak = None, 0.
    for start in range(0, len(history.seeds), 8192):
        sl = slice(start, start + 8192)
        rows = history.rows[0, sl]
        delta = np.abs(rows[:, :3] - origin) / h
        face = ((np.abs(delta.max(axis=1) - 1.) < 1.e-10)
                & (np.abs(delta.sum(axis=1) - 1.) < 1.e-10))
        same = np.abs(history.seeds[sl, 0] / (h**3 * rows[:, 6]) - 1.) < 1.e-12
        for i in np.flatnonzero(face & same):
            if rows[i, 6] > peak:
                best, peak = int(start + i), rows[i, 6]
    return best


def surface(f, cell, history, j):
    i, h, center = cell
    initial, final = history.rows[0, j], history.rows[-1, j]
    rho = float(f['rho'][0, i])
    momentum = np.array([f['s_' + axis][0, i] for axis in 'xyz'], dtype=float)
    v = momentum * (1.e8 / rho)
    # Match HelmholtzState::specificEnergy before scaling to CGS. Converting
    # the total and kinetic energies separately can swamp the thermal residual.
    internal = float(f['eg'][0, i])
    for s in momentum:
        internal -= .5 * s * (s / rho)
    e = (internal / rho) * 1.e16
    if (not isclose(1.e6 * rho, final[6], rel_tol=1.e-12)
            or not np.allclose(v, final[3:6], rtol=1.e-12, atol=1.e-7)
            or not isclose(e, final[8], rel_tol=1.e-11)):
        raise ValueError('Tracer disagrees with checkpoint mean')
    fields = bytes(f['species_composition'][:]).decode('ascii').split(',')
    names = [name.lower().replace('-', '') for name in fields]
    if sorted(names) != sorted(history.names) or f['species'].shape != (len(names), f['rho'].shape[1]):
        raise ValueError('Inconsistent isotopes')
    x0 = history.seeds[j, 1:]
    x1 = (f['species'][:, i] / rho)[[names.index(name) for name in history.names]]
    if not np.all(x1 >= 0) or not isclose(x1.sum(), 1., rel_tol=1.e-12):
        raise ValueError('Invalid tracer cell composition')
    matched = (np.max(np.abs(initial[:3] - center)) < h * 1.e-10
               and isclose(history.seeds[j, 0], initial[6] * h**3, rel_tol=1.e-12))
    result = dict(id=j, dx_cm=h, center_cm=center.tolist(), matched_seed_volume=bool(matched),
                  displacement_cm=(final[:3] - initial[:3]).tolist(), species=history.names,
                  seed_X=x0.tolist(), final_cell_X=x1.tolist(),
                  initial_rho_T_e=initial[6:9].tolist(), final_rho_T_e=final[6:9].tolist())
    if matched:
        k = dense_neighbour(history, j, h)
        if k is not None:
            donor = history.rows[0, k]
            result.update(neighbour_id=k, neighbour_rho_T_e=donor[6:9].tolist(),
                          mixing=mixing_budget(initial, final, donor, x0, x1, history.seeds[k, 1:]))
    return result


def rotation_enabled(attrs):
    version = attrs['dwd_Double_Det_version']
    flag = 'dwd_rotation_limiter'
    if version in (1, 2) and flag not in attrs:
        return False
    if version == 3 and attrs.get(flag) == 1 and 'dwd_burning' in attrs:
        return True
    raise ValueError('Unknown or inconsistent Double_Det limiter metadata')


def diagnose(root, drive_km_s, burning, tracer=None):
    from .ejecta import History

    history = History(root / 'tracers.bin')
    profile = read_profile(root / 'primary.data', 1.)
    stream = Stream(history, inventory(profile)['base_cm'], profile[-1].outer)
    first = last = None

    def rows():
        nonlocal first, last
        for row in read_rows(root / 'binary.csv'):
            if first is None:
                first = row
            last = row
            yield row

    report = audit(rows(), drive_km_s, burning, tracers=stream)
    checkpoint(root, report)
    j = report['stream']['hot_id'] if tracer is None else tracer
    if j is not None and not 0 <= j < len(history.seeds):
        raise ValueError('Unknown tracer')
    final = report['final']
    with h5py.File(root / 'restart.h5') as f:
        rotation = rotation_enabled(f.attrs)
        if history.units != (1.e6, 1.e8, f.attrs['dwd_length_cm'] / 1.e8):
            raise ValueError('Inconsistent units')
        grid, cell = grid_moments(f, None if j is None else history.rows[-1, j, :3])
        if (not isclose(grid['mass_g'], final['mass_g'], rel_tol=1.e-12)
                or not isclose(grid['mean_Jz'] + grid['linear_Jz'], final['Jz'], rel_tol=1.e-12)):
            raise ValueError('Checkpoint disagrees with binary totals')
        sample = None if j is None else surface(f, cell, history, j)
    mass_error, energy_error, angular_error = residuals(first, last)
    driven = final['drive_dJz']
    return dict(steps=report['steps'], time_s=report['time_s'], phase_turns=report['phase_turns'],
                drive_km_s=drive_km_s, burning=burning, rotation_limiter=rotation,
                heat_erg=final['heat_erg'],
                max_relative_errors=report['max_relative_errors'], grid=grid,
                initial_Jz=report['initial_Jz'], drive_dJz=driven, escaped_Jz=final['escaped_Jz'],
                atmosphere_delta_Jz=last.get('atmosphere_delta_Jz', 0.),
                residual_mass_g=mass_error, residual_energy_erg=energy_error, residual_Jz=angular_error,
                max_error_over_drive=report['max_absolute_errors']['Jz'] / abs(driven) if driven else None,
                peak_rise_K=report['stream']['max_tracer_rise_K'], peak_id=report['stream']['hot_id'],
                peak_cycle=report['stream']['hot_cycle'], endpoint_sample=sample)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--drive-km-s', type=float, required=True)
    parser.add_argument('--passive', action='store_true')
    parser.add_argument('--tracer', type=int, help='Inspect this ID at the endpoint instead of the peak ID')
    args = parser.parse_args()
    result = diagnose(args.directory, args.drive_km_s, not args.passive, args.tracer)
    print(json.dumps(result, allow_nan=False, indent=2))


if __name__ == '__main__':
    main()
