#!/usr/bin/env python3
"""Pair the two measurement files and write a portable, offline HTML report."""
import csv
import json
import math
import statistics as stat
import sys
from collections import defaultdict
from pathlib import Path


def key(row):
    return int(row["degree"]), int(row["order"]), float(row["z"]), row["method"]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def join(directory):
    accuracy = read(directory / "accuracy.csv")
    runs = read(directory / "timings.csv")
    index = {key(r): r for r in accuracy}
    times = defaultdict(dict)
    for row in runs:
        case = key(row)
        repeat = int(row["repeat"])
        expected = index[case]
        if (int(row["cells"]) != 128 or int(row["steps"]) != int(float(expected["steps"]))
                or not math.isclose(float(row["norm_squared"]), float(expected["norm_squared"]),
                                    rel_tol=2.e-10) or repeat in times[case]):
            raise ValueError(f"Unmatched run {case} {repeat}")
        times[case][repeat] = float(row["ns"])/(128*int(row["steps"]))
    if len(accuracy) != 288 or len(times) != 288:
        raise ValueError("Incomplete comparison")
    for case, row in index.items():
        values = times[case]
        if set(values) != set(range(8)) or min(values.values()) <= 0:
            raise ValueError(f"Missing timing {case}")
        lo, mid, hi = stat.quantiles(values.values(), n=4, method="inclusive")
        ratios = [times[(*case[:3], "imex")][i] / times[(*case[:3], "ader")][i]
                  for i in range(8)]
        row.update(q1=lo, ns=mid, q3=hi, speed=stat.median(ratios))
        row["headroom"] = 0.
        for factor in (.5, 1., 1.25, 1.5, 2., 3., 4.):
            field = "rho" if factor == 1 else f"rho_x{factor:g}"
            if float(row[field]) > 1 + 1.e-10:
                break
            row["headroom"] = factor
        for k in row:
            if k != "method":
                row[k] = float(row[k])
    return accuracy


def main():
    rows = join(Path(sys.argv[1]))
    fields = ("degree", "order", "z", "method", "l2", "startup_l2", "rate", "energy_l2",
              "flux_l2", "decay_ratio", "rho", "headroom", "gain1", "gain128", "ns",
              "q1", "q3", "speed", "steps", "chi", "flux_factor")
    compact = [{k: (float(f"{r[k]:.11g}") if k != "method" else r[k]) for k in fields}
               for r in rows]
    html = Path(__file__).with_name("comparison.html.in").read_text()
    Path(sys.argv[2]).write_text(html.replace("__SAMPLES__", json.dumps(compact, separators=(",", ":"))))
    print("Matched", len(rows), "cases with 8 repetitions each")


if __name__ == "__main__":
    main()
