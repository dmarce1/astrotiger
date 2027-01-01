"""Read OctoII tracer files, replay nuclear histories and bin unbound ejecta."""

from bisect import bisect_right
from dataclasses import dataclass
from math import fsum, isclose, isfinite, sqrt
from pathlib import Path
from struct import Struct

import numpy as np

from .network import network, postprocess
from .transport import C, shell_densities, shell_velocity_moment

HEADER = Struct("<8sQQddd")


@dataclass
class Trace:
    id: int
    mass: float
    initial: dict
    # Each row is x[3], v[3], rho, T, specific internal energy and potential.
    rows: np.ndarray


class History:
    """Read-only file view. Materialize only one trajectory at a time."""

    def __init__(self, filename):
        path = Path(filename)
        size = path.stat().st_size
        with path.open("rb") as stream:
            if size < HEADER.size:
                raise ValueError("Truncated header")
            magic, n, k, d, v, t = HEADER.unpack(stream.read(HEADER.size))
            if (magic != b"O2TRAC01" or not n or not 0 < k <= 160
                    or not all(0 < a < float("inf") for a in (d, v, t, v*t))):
                raise ValueError("Invalid tracer header")
            self.units = d, v, t
            numbers = np.fromfile(stream, dtype="<u8", count=k)
            if len(set(numbers)) != k:
                raise ValueError("Missing or duplicate isotope")
            try:
                self.names = [network().by_za[divmod(int(za), 1000)] for za in numbers]
            except KeyError as error:
                raise ValueError(f"Unsupported native (Z,A) {error}") from error
            start = stream.tell()

        offset = start + 8*n*(k + 1)
        frames, partial = divmod(size - offset, 8*(1 + 10*n))
        if frames < 2 or partial:
            raise ValueError("Require at least two complete tracer frames")
        self.seeds = np.memmap(path, dtype="<f8", mode="r", offset=start, shape=(n, k+1))
        data = np.memmap(path, dtype="<f8", mode="r", offset=offset, shape=(frames, 1 + 10*n))
        self.times = data[:, 0]
        if not np.isfinite(self.times).all() or np.any(np.diff(self.times) <= 0):
            raise ValueError("Invalid tracer clock")
        self.rows = data[:, 1:].reshape(frames, n, 10)

    def __iter__(self):
        for i, seed in enumerate(self.seeds):
            yield Trace(i, float(seed[0]), dict(zip(self.names, seed[1:].tolist())), self.rows[:, i])


@dataclass
class Ejecta:
    age_s: float
    edges: list
    masses: list
    isotopes: list
    yields_g: dict
    bound_g: dict
    diagnostics: dict


def samples(times, trace):
    """Validate one native trace and stream its thermodynamic knots in cgs."""
    rows = trace.rows
    if (not isfinite(trace.mass) or trace.mass <= 0 or rows.shape != (len(times), 10)
            or not np.isfinite(rows).all() or np.any(rows[:, 8] < 0) or np.any(rows[:, 9] > 0)):
        raise ValueError(f"Invalid mass or sample for ID {trace.id}")
    return zip(times, rows[:, 6], rows[:, 7])


def replay(times, trace, *, rtol=1.e-7, freeze_cold=False, dense=False):
    knots = samples(times, trace)
    if dense:
        from .dense import replay as burn
        try:
            return burn(knots, trace.initial, rtol, freeze_cold=freeze_cold).x
        except (RuntimeError, ValueError) as error:
            raise type(error)(f"Tracer {trace.id}: {error}") from error
    return postprocess(knots, trace.initial, rtol, freeze_cold=freeze_cold)


def _deposit(total, mass, x):
    for isotope, fraction in x.items():
        total[isotope] = total.get(isotope, 0.) + mass*fraction


def _thermally_unbound(kinetic, thermal, binding):
    # Test kinetic + thermal > binding without losing the smaller contribution.
    # Near cancellation, subtracting the larger term is exact (Sterbenz).
    # Neither ordering can turn a nonpositive balance into a positive one.
    return (thermal > binding - kinetic) | (kinetic > binding - thermal)


def remap(times, traces, edges, *, explosion_s=0., origin=(0., 0., 0.), bulk=(0., 0., 0.),
          tolerance=0.05, rtol=1.e-7, freeze_cold=False, dense=False):
    """Replay an ID-ordered stream. Positions relative to the explosion center
    at explosion_s and velocities in the remnant rest frame, all in cgs.
    """
    times = np.asarray(times, dtype=float)
    edges = [float(v) for v in edges]
    explosion_s = float(explosion_s)
    # Keep comparisons in double precision even for a single-precision limit.
    if isinstance(tolerance, (np.float16, np.float32, np.float64)):
        tolerance = float(tolerance)
    if (len(edges) < 2 or edges[0] != 0 or not all(0 <= a < b < C for a, b in zip(edges, edges[1:]))
            or not 0 < tolerance < 1 or not isfinite(explosion_s)):
        raise ValueError("Invalid velocity edges, age or homology tolerance")
    origin, bulk = (np.asarray(v, dtype=float) for v in (origin, bulk))
    if any(v.shape != (3,) or not np.isfinite(v).all() for v in (origin, bulk)):
        raise ValueError("Require a finite three-vector center and frame velocity")
    if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
            or np.any(np.diff(times) <= 0)):
        raise ValueError("Require a strictly increasing tracer clock")
    last = float(times[-1])
    age = last - explosion_s
    # Exclude the final sample and recheck the actual gap. The absolute
    # threshold can round up to a later sample on a large-offset clock.
    gap = age / 10.
    j = int(np.searchsorted(times[:-1], last - gap, side="right")) - 1
    if j >= 0 and last - float(times[j]) < gap:
        j -= 1
    prior = float(times[j]) - explosion_s if j >= 0 else 0.
    if not isfinite(age) or age <= 0 or prior <= 0:
        raise ValueError("Need positive expansion ages separated by at least 10% of the final age")

    masses = [0.] * (len(edges) - 1)
    shells = [{} for _ in masses]
    inventory, ejecta, bound = {}, {}, {}
    total = remnant = kinetic = internal = potential = 0.
    error = drift = dilution = uncertain = change = 0.
    vmax = 0.
    for i, trace in enumerate(traces):
        if i != trace.id:
            raise ValueError("Missing, duplicate or reordered tracer IDs")
        # A float32 mass can overflow in the energy sums and mask a failed check.
        m = float(trace.mass)
        x = replay(times, trace, rtol=rtol, freeze_cold=freeze_cold, dense=dense)
        total += m
        _deposit(inventory, m, x)
        row = trace.rows[-1]
        r = row[:3] - origin - age*bulk
        v = row[3:6] - bulk
        old = trace.rows[j]
        v0 = old[3:6] - bulk
        vv = float(v @ v)
        ke, binding = 0.5*vv, -float(row[9])
        escaped = ke > binding
        if escaped != (0.5*(v0 @ v0) + old[9] > 0):
            change += m
        if not escaped:
            remnant += m
            if _thermally_unbound(ke, float(row[8]), binding):
                uncertain += m
            _deposit(bound, m, x)
            continue
        speed = sqrt(vv)
        if v @ r <= 0 or speed > edges[-1]:
            raise ValueError(f"Unbound tracer {i} inward or outside velocity grid")
        b = min(bisect_right(edges, speed) - 1, len(masses) - 1)
        masses[b] += m
        _deposit(shells[b], m, x)
        _deposit(ejecta, m, x)
        vmax = max(vmax, speed)
        kinetic += 0.5*m*vv
        internal += m*float(row[8])
        potential -= m*float(row[9])
        dv = v - r/age
        error += m*float(dv @ dv)
        dv = v - v0
        drift += m*float(dv @ dv)
        dilution += m*abs((float(row[6])/float(old[6]))*(age/prior)**3 - 1.)

    mass = fsum(masses)
    if not kinetic or not mass:
        raise ValueError("No freely expanding ejecta")
    checks = dict(rms_velocity_residual=sqrt(error/(2*kinetic)),
                  rms_velocity_drift=sqrt(drift/(2*kinetic)), density_scaling_error=dilution/mass,
                  internal_to_kinetic=internal/kinetic, potential_to_kinetic=potential/kinetic,
                  changed_binding_fraction=change/total, ambiguous_fraction=uncertain/total)
    if not all(0 <= value <= tolerance for value in checks.values()):
        raise ValueError(f"Ejecta have not reached free expansion {checks}")
    if not isclose(mass + remnant, total, rel_tol=1.e-10):
        raise ArithmeticError("Remap lost mass")
    for isotope, amount in inventory.items():
        summed = fsum(shell.get(isotope, 0.) for shell in shells)
        if not (isclose(summed, ejecta[isotope], rel_tol=1.e-10)
                and isclose(summed + bound.get(isotope, 0.), amount, rel_tol=1.e-10)):
            raise ArithmeticError(f"Remap lost {isotope}")
    shell_densities(edges, masses, shells)
    # The velocity-bin average preserves mass, but changes the second moment.
    binned = 0.3 * shell_velocity_moment(edges, masses)
    checks.update(prior_age_s=prior, freeze_cold=freeze_cold, mass_g=total, unbound_g=mass, bound_g=remnant,
                  kinetic_erg=kinetic, binned_kinetic_erg=binned, vmax_cm_s=vmax,
                  rms_speed_cm_s=sqrt(2*kinetic/mass))
    if dense:
        checks["replay"] = "dense_sn160"
    return Ejecta(age, edges, masses, shells, ejecta, bound, checks)
