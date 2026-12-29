"""Check a matched-time FO-CCZ4 head-on refinement sequence.

For each width N (a multiple of eight), use:
    binary_puncture N 8.4 16 .32 INTERVAL > N.csv
where INTERVAL is 7*N/8. Give the last run a snapshot prefix to also
check for a common marginally outer trapped surface with the Movies solver.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

METRICS = ("hamiltonian_rms", "momentum_rms", "reduction_rms")


def read(path):
    width = int(path.stem)
    with path.open(newline="") as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    if width < 16 or width % 8 or len(rows) != 11:
        raise ValueError(f"{path}: expected 11 matched epochs for N divisible by eight")
    for i, row in enumerate(rows):
        if (not all(map(math.isfinite, row.values())) or row["step"] != 7*width*i//8
                or abs(row["t"] - .84*i) > 1.e-12
                or min(row[q] for q in ("separation", "min_lapse", "min_phi")) <= 0
                or min(row[q] for q in METRICS) < 0):
            raise ValueError(f"{path}: invalid state at output {i}")
    if (rows[0]["separation"] != 1 or rows[0]["momentum_rms"] != 0
            or rows[0]["max_abs_K"] != 0 or rows[-1]["separation"] >= 1):
        raise ValueError(f"{path}: check initial data or puncture tracking")
    return width, rows


def verify(paths):
    runs = sorted((read(p) for p in paths), key=lambda pair: pair[0])
    if len(runs) < 3 or len({n for n, _ in runs}) != len(runs):
        raise ValueError("Need at least three distinct resolutions")
    for metric in METRICS:
        previous = None
        for n, rows in runs:
            norms = [r[metric] for r in rows[1:]]
            rms = math.sqrt(math.fsum(x*x for x in norms)/len(norms))
            final = norms[-1]
            print(f"{metric} N={n} final={final:.9g} time_rms={rms:.9g}", end="")
            if previous:
                old, old_final, old_rms, old_norms = previous
                if not (0 < final < old_final and 0 < rms < old_rms):
                    raise ValueError(f"{metric} did not converge for N={old} to {n}")
                pf = math.log(old_final/final) / math.log(n/old)
                pt = math.log(old_rms/rms) / math.log(n/old)
                better = sum(x < y for x, y in zip(norms, old_norms))
                print(f" p_final={pf:.3f} p_time={pt:.3f} decreasing={better}/10", end="")
            print()
            previous = (n, final, rms, norms)
    return runs[-1]


def horizons(prefix, run):
    # Read-only use of the independent movie surface finder. Keep all
    # thresholds and both angular grids from the reference analysis.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark/movie_review/mergers"))
    import numpy as np
    from horizon import Horizon
    from measure import Snapshot

    n, rows = run
    finder = Horizon(16, "head")
    seed = 1.1
    accepted = []
    for row in reversed(rows):
        snap = Snapshot(f"{prefix}.{int(row['step'])}")
        if (snap.orbit or snap.t != row["t"] or snap.h != 3./n
                or snap.track[0]*2 != row["separation"] or not np.isfinite(snap.raw).all()):
            raise ValueError("Snapshot and history disagree")
        root = finder.solve(lambda x: snap.fields(x, 6), np.zeros(3), seed,
                            [snap.track, -snap.track], limit=.02, maxiter=65)
        if root is None or not root["ok"]:
            print(f"common t={snap.t:g} unresolved")
            seed = 1.1
            continue
        seed = root["a"]
        accepted.append(snap.t)
        print(f"common t={snap.t:g} area={root['area']:.10g} "
              f"scaled_residual={root['residual']:.6g} area_delta={root['area_delta']:.6g}")
    if len(accepted) < 2 or accepted[0] != rows[-1]["t"]:
        raise ValueError("Need repeated detections including the last snapshot")
    print(f"Earliest accepted sample at t={min(accepted):g}, not a formation time")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("histories", type=Path, nargs="+")
    parser.add_argument("--snapshots", type=Path, help="Octant prefix for the finest run")
    args = parser.parse_args()
    finest = verify(args.histories)
    if args.snapshots:
        horizons(args.snapshots, finest)
