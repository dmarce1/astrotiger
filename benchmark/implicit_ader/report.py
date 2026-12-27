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


def verify_slope(directory):
    # The odd angular slope at zero phase has transport eigenvalue -6 nu mu.
    gamma = 1 - math.sqrt(.5)
    b = math.sqrt(2.) / 4
    a = (3 + 2*math.sqrt(2.)) / 6
    mu = math.sqrt(5 + 2*math.sqrt(10/7)) / 3
    replay = read(directory / "replay.csv")
    if len(replay) != 19:
        raise ValueError("Incomplete P4 slope check")
    for row in replay:
        factor = float(row["step_scale"])
        z = factor * float(row["nominal_z"])
        d = 6 * .2 * factor * mu
        y1 = (1 - 2*gamma*d - gamma*z) / (1 + gamma*z)
        y2 = (1 - d*(1-a + a*y1) - b*z*(1+y1)) / (1 + gamma*z)
        amplification = y2 - d*((b-1+a) + (b-a)*y1 + gamma*y2)
        # Skip runs in which the slope has already decayed to roundoff.
        if float(row["imex512"]) > 1.e-8 and not math.isclose(
                abs(amplification), float(row["imex_last_factor"]), rel_tol=1.e-9):
            raise ValueError(f"Incorrect stiff slope factor at {z}")


def pack(source, target):
    # Store the eight raw elapsed times for each case together. Keep the
    # solution checksum only once after checking it is repeatable.
    grouped = {}
    for row in read(source):
        repeat = int(row.pop("repeat"))
        elapsed = row.pop("ns")
        if repeat not in range(8):
            raise ValueError("Out-of-range repeat")
        entry = grouped.setdefault(key(row), dict(row))
        if any(entry[k] != v for k, v in row.items()) or f"ns{repeat}" in entry:
            raise ValueError(f"Inconsistent repeated case {row}")
        entry[f"ns{repeat}"] = elapsed
    if len(grouped) != 288 or any(len(v) != 15 for v in grouped.values()):
        raise ValueError("Incomplete timings")
    with target.open("w") as out:
        cols = ["degree", "order", "z", "method", "cells", "steps",
                "norm_squared"] + [f"ns{i}" for i in range(8)]
        writer = csv.DictWriter(out, cols, lineterminator="\n")
        writer.writeheader()
        writer.writerows(grouped.values())


def join(directory):
    verify_slope(directory)
    accuracy = read(directory / "accuracy.csv")
    runs = read(directory / "timings.csv")
    index = {key(r): r for r in accuracy}
    times = defaultdict(dict)
    for row in runs:
        case = key(row)
        expected = index[case]
        if (int(row["cells"]) != 128 or int(row["steps"]) != int(float(expected["steps"]))
                or not math.isclose(float(row["norm_squared"]), float(expected["norm_squared"]),
                                    rel_tol=2.e-10) or case in times):
            raise ValueError(f"Unmatched run {case} {repeat}")
        for repeat in range(8):
            times[case][repeat] = float(row[f"ns{repeat}"])/(128*int(row["steps"]))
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
    if len(sys.argv) == 4 and sys.argv[1] == "--pack":
        pack(Path(sys.argv[2]), Path(sys.argv[3]))
        return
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
