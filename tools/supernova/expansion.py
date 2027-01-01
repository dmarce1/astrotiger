"""Test successive O2TRAC01 intervals for free expansion without reaction replay."""

import argparse
import json
from math import isfinite, sqrt

import numpy as np

from .ejecta import History, _thermally_unbound


def _dot(a, b):
    return np.einsum("ij,ij->i", a, b)


def _interval(history, j, k, prior, age, origin, bulk):
    # Bound the temporary storage independently of the number of seeds.
    kinetic = internal = potential = error = drift = dilution = 0.
    unbound = bound = change = uncertain = 0.
    vmax2, fastest = 0., None
    for start in range(0, len(history.seeds), 8192):
        block = slice(start, start + 8192)
        old, new = history.rows[j, block], history.rows[k, block]
        for data in old, new:
            if (not np.isfinite(data).all() or np.any(data[:, 6:8] <= 0)
                    or np.any(data[:, 8] < 0) or np.any(data[:, 9] > 0)):
                raise ValueError("Invalid tracer thermodynamics, position or velocity")
        # In-memory float32 masses fit individually but can overflow in energy products.
        m = np.asarray(history.seeds[block, 0], dtype=float)
        v, v0 = new[:, 3:6] - bulk, old[:, 3:6] - bulk
        r = new[:, :3] - origin - age*bulk
        vv = _dot(v, v)
        # Keep the two specific energies strided as in a native double history.
        thermal, phi = np.asarray(new[:, 8:10], dtype=float).T
        ke, binding = 0.5*vv, -phi
        escaped = ke > binding
        if np.any(escaped & (_dot(v, r) <= 0)):
            raise ValueError("Mechanically unbound tracer is not outgoing")
        change += m[escaped != (0.5*_dot(v0, v0) + old[:, 9] > 0)].sum()
        uncertain += m[~escaped & _thermally_unbound(ke, thermal, binding)].sum()
        bound += m[~escaped].sum()
        if not escaped.any():
            continue
        i = np.argmax(np.where(escaped, vv, -1.))
        if vv[i] > vmax2:
            vmax2, fastest = vv[i], start + int(i)
        mass = m*escaped
        unbound += mass.sum()
        kinetic += 0.5*(mass @ vv)
        internal += mass @ thermal
        potential -= mass @ phi
        dv = v - r/age
        error += mass @ _dot(dv, dv)
        dv = v - v0
        drift += mass @ _dot(dv, dv)
        # A narrow density ratio can round a failed homology check to zero.
        ratio = np.divide(new[:, 6], old[:, 6], dtype=float)
        ratio *= (age/prior)**3
        ratio -= 1
        dilution += mass @ np.abs(ratio, out=ratio)
    if not kinetic or not unbound:
        raise ValueError("No freely expanding ejecta")
    checks = dict(rms_velocity_residual=sqrt(error/(2*kinetic)),
                  rms_velocity_drift=sqrt(drift/(2*kinetic)),
                  density_scaling_error=dilution/unbound,
                  internal_to_kinetic=internal/kinetic, potential_to_kinetic=potential/kinetic,
                  changed_binding_fraction=change/(unbound + bound),
                  ambiguous_fraction=uncertain/(unbound + bound))
    if not all(isfinite(x) for x in (*checks.values(), kinetic, unbound, bound)):
        raise ValueError("Nonfinite expansion budget")
    return dict(prior_age_s=prior, age_s=age, unbound_g=unbound, bound_g=bound,
                kinetic_erg=kinetic, vmax_cm_s=sqrt(vmax2), fastest_id=fastest, metrics=checks)


def assess(history, *, explosion_s, origin, bulk, intervals=2, tolerance=0.05):
    """Use disjoint late intervals ending at the last accepted sample."""
    explosion_s = float(explosion_s)
    # Keep comparisons in double precision even for a single-precision limit.
    if isinstance(tolerance, (np.float16, np.float32, np.float64)):
        tolerance = float(tolerance)
    if intervals < 2 or not 0 < tolerance < 1 or not isfinite(explosion_s):
        raise ValueError("Require two or more intervals and a valid epoch and tolerance")
    origin, bulk = (np.asarray(v, dtype=float) for v in (origin, bulk))
    if any(v.shape != (3,) or not np.isfinite(v).all() for v in (origin, bulk)):
        raise ValueError("Expected a finite center and frame velocity")
    # History already enforces strictly increasing finite times and whole
    # frames with one row per immutable ID. Validate the seed inventory once.
    for start in range(0, len(history.seeds), 8192):
        seeds = history.seeds[start:start+8192]
        x = seeds[:, 1:]
        if (not np.isfinite(seeds).all() or np.any(seeds[:, 0] <= 0)
                or np.any(x < 0) or np.any(np.abs(x.sum(axis=1, dtype=float) - 1.) > 1.e-12)):
            raise ValueError("Invalid seed mass or composition")
    times = history.times
    k = len(times) - 1
    results = []
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        for _ in range(intervals):
            last = float(times[k])
            age = last - explosion_s
            # Match remap's physical gap check on large absolute clocks.
            gap = age / 10.
            j = int(np.searchsorted(times[:k], last - gap, side="right")) - 1
            if j >= 0 and last - float(times[j]) < gap:
                j -= 1
            prior = float(times[j]) - explosion_s if j >= 0 else 0.
            if prior <= 0 or not isfinite(age):
                raise ValueError("Insufficient positive expansion ages separated by 10%")
            results.append(_interval(history, j, k, prior, age, origin, bulk))
            k = j
    worst = float(max(max(item["metrics"].values()) for item in results))
    return dict(intervals=results[::-1], tolerance=tolerance, passed=worst <= tolerance,
                tighter_tolerance=tolerance/2, passed_tighter=worst <= tolerance/2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history")
    parser.add_argument("--explosion-s", required=True, type=float)
    parser.add_argument("--origin", required=True, type=float, nargs=3, help="center at explosion in cm")
    parser.add_argument("--bulk", required=True, type=float, nargs=3, help="frame velocity in cm/s")
    parser.add_argument("--intervals", type=int, default=2)
    parser.add_argument("--tolerance", type=float, default=0.05)
    args = parser.parse_args()
    result = assess(History(args.history), explosion_s=args.explosion_s, origin=args.origin,
                    bulk=args.bulk, intervals=args.intervals, tolerance=args.tolerance)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0 if result["passed_tighter"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
