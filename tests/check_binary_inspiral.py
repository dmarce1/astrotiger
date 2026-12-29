"""Verify matched QC-0 histories and optionally check the finest 3D snapshots.

Run binary_inspiral N 23.52 N/2 [prefix] for each even N. Name histories N.csv.
Require lower final and time-RMS constraints at both refinements, and report
every nonmonotone epoch. This is an exterior, finite-time convergence test.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

METRICS = ("hamiltonian_rms", "momentum_rms", "reduction_rms")


def read(path):
    n = int(path.stem)
    with path.open(newline="") as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    if n < 12 or n % 2 or len(rows) != 49:
        raise ValueError(f"{path}: expected 49 matched epochs on even N")
    start, end = rows[0], rows[-1]
    if not (start["x"] == 1.17 and start["y"] == start["turns"] == 0
            and start["max_abs_theta"] == 0 and 1 < start["adm"] < 1.04
            and 0 <= start["elliptic_residual"] < 1.e-8 and start["sweeps"] > 0):
        raise ValueError(f"{path}: unexpected initial orbit or elliptic solution")
    angle = 0.
    for j, row in enumerate(rows):
        if not (all(map(math.isfinite, row.values())) and row["step"] == j*n//2
                and abs(row["t"]-.49*j) < 1.e-12 and row["adm"] == start["adm"]
                and row["elliptic_residual"] == start["elliptic_residual"]
                and min(row[key] for key in ("separation", "min_lapse", "min_phi")) > 0
                and all(row[key] >= 0 for key in METRICS)):
            raise ValueError(f"{path}: invalid data at sample {j}")
        x, y = row["x"], row["y"]
        angle += math.remainder(math.atan2(y, x) - angle, math.tau)
        if (abs(angle/math.tau - row["turns"]) > 1.e-10 or
                abs(2*math.hypot(x, y)-row["separation"]) > 1.e-12):
            raise ValueError(f"{path}: inconsistent phase or separation at {j}")
    if not (end["turns"] > .25 and end["separation"] < .5*start["separation"]):
        raise ValueError(f"{path}: check orbital motion")
    print(f"N={n} h={2.8/n:.8g} ADM={start['adm']:.11g} "
          f"residual={start['elliptic_residual']:.4g} turns={end['turns']:.7f} "
          f"separation={end['separation']:.7f} max_abs_theta={end['max_abs_theta']:.6g}")
    return n, rows


def verify(paths):
    runs = sorted((read(path) for path in paths), key=lambda r: r[0])
    if len(runs) < 3 or len(set(n for n, _ in runs)) != len(runs):
        raise ValueError("Need three distinct resolutions or more")
    errors = []
    for key in METRICS:
        previous = None
        for n, rows in runs:
            initial = rows[0][key]
            series = [r[key] for r in rows[1:]]
            final = series[-1]
            rms = math.sqrt(math.fsum(t*t for t in series)/len(series))
            print(f"{key} N={n} initial={initial:.9g} final={final:.9g} "
                  f"time_rms={rms:.9g}", end="")
            if previous is not None:
                m, first, last, avg, old = previous
                failed = [rows[i]["t"] for i, (a, b) in enumerate(zip(old, series), 1)
                          if b >= a]
                print(f" decreasing={len(series)-len(failed)}/{len(series)}", end="")
                if failed:
                    print(" exceptions=" + ",".join(f"{t:.2f}" for t in failed), end="")
                if not (0 < final < last and 0 < rms < avg and
                        (key == "reduction_rms" or 0 < initial < first)):
                    errors.append(f"{key} N={m} to {n}")
                else:
                    p = math.log(last/final)/math.log(n/m)
                    pt = math.log(avg/rms)/math.log(n/m)
                    print(f" p_final={p:.3f} p_time={pt:.3f}", end="")
            print()
            previous = n, initial, final, rms, series
    if errors:
        raise ValueError("Missing convergence for " + ", ".join(errors))
    return runs[-1]


def horizons(prefix, run):
    # Independent MOTS finder and angular error checks from Movies.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark/movie_review/mergers"))
    import numpy as np
    from horizon import Horizon
    from measure import Snapshot

    n, rows = run

    def read_frame(row):
        snap = Snapshot(f"{prefix}.{int(row['step'])}")
        if (not snap.orbit or snap.n != n or snap.h != 2.8/n or snap.L != 38
                or snap.t != row["t"] or snap.track[0] != row["x"] or snap.track[1] != row["y"]
                or not np.isfinite(snap.raw).all()):
            raise ValueError("Inconsistent snapshot")
        return snap

    start = read_frame(rows[0])
    mass = start.mass()
    if abs(mass-rows[0]["adm"]) > 1.e-6:
        raise ValueError("Initial mass integral mismatch")
    print(f"Snapshot ADM={mass:.11g}")
    center = np.zeros(3)
    common = Horizon(12, "binary")
    seed = 1.1
    found = []
    misses = 0
    for row in reversed(rows):
        snap = read_frame(row)
        solution = common.solve(lambda x: snap.fields(x, 6), center, seed,
                                [snap.track, -snap.track], limit=.02, tol=2.e-6, maxiter=80)
        if not solution or not solution["ok"]:
            print(f"common t={snap.t:g} unresolved")
            misses += 1
            if misses == 3:
                break
            seed = 1.1
            continue
        misses = 0
        seed = solution["a"]
        if not 0 < solution["area"] <= 1.01*16*math.pi*mass**2:
            raise ValueError("Common horizon failed area scale check")
        found.append((row, solution["area"]))
        print(f"common t={snap.t:g} area={solution['area']:.9g} "
              f"scaled_residual={solution['residual']:.6g} turns={row['turns']:.6g}")
    if len(found) < 3 or [p[0] for p in found[:3]] != rows[:-4:-1]:
        raise ValueError("Need at least three consecutive late detections")
    finer = Horizon(14, "binary")
    for row, area in (found[0], found[len(found)//2]):
        snap = read_frame(row)
        root = finer.solve(lambda x: snap.fields(x, 6), center, 1.25,
                           [snap.track, -snap.track], limit=.02, tol=2.e-6, maxiter=150)
        if not root or not root["ok"] or abs(root["area"]/area-1) > .003:
            raise ValueError("Failed higher-degree independent search")
        print(f"independent t={snap.t:g} area={root['area']:.9g} "
              f"scaled_residual={root['residual']:.6g}")
    print(f"Earliest accepted sample t={found[-1][0]['t']:g}, not a formation time")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("histories", type=Path, nargs="+")
    parser.add_argument("--snapshots", type=Path, help="Snapshot prefix from finest run")
    args = parser.parse_args()
    run = verify(args.histories)
    if args.snapshots:
        horizons(args.snapshots, run)
