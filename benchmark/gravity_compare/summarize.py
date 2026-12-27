"""Check matching trials and report medians per solve and paired time ratios."""

import argparse
from collections import defaultdict
import csv
from math import isfinite
from statistics import median
import sys


def summarize(source):
    groups = defaultdict(dict)
    for row in csv.DictReader(source):
        key = (row["boundary"], int(row["n"]), int(row["order"]))
        sample = (row["method"], int(row["round"]))
        if sample in groups[key] or int(row["batch"]) < 1:
            raise ValueError(f"Duplicate or untimed trial {key} {sample}")
        groups[key][sample] = row

    if not groups:
        raise ValueError("No samples")
    for (boundary, n, order), rows in groups.items():
        methods = {"periodic": ("fmm", "mg"),
                   "isolated": ("fmm", "mg_multipole", "mg_james")}[boundary]
        rounds = range(1, max(r for _, r in rows) + 1)
        if set(rows) != {(name, r) for name in methods for r in rounds}:
            raise ValueError(f"Incomplete sweep {boundary} {n} {order}")
        for r in rounds:
            for pos in range(len(methods)):
                name = methods[(pos + r - 1) % len(methods)]
                if int(rows[name, r]["position"]) != pos + 1:
                    raise ValueError("Incorrect solver rotation")
        for name in methods:
            group = [rows[name, r] for r in rounds]
            times = [float(row["solve_ms"]) for row in group]
            if not all(isfinite(t) and t > 0 for t in times):
                raise ValueError("Invalid duration")
            first = group[0]
            for k in ("phi_l2", "g_l2", "screen_cycles", "cycles", "screen_residual", "residual",
                      "setup_ms", "first_ms", "batch"):
                if any(row[k] != first[k] for row in group) or not isfinite(float(first[k])):
                    raise ValueError(f"Inconsistent or invalid field {k}")
            ratios = [float(rows["fmm", r]["solve_ms"]) / float(rows[name, r]["solve_ms"])
                      for r in rounds]
            yield (boundary, n, order, name, len(times), first["batch"], median(times),
                   min(times), max(times), median(ratios), first["phi_l2"], first["g_l2"],
                   first["screen_cycles"], first["cycles"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("samples", type=argparse.FileType("r"))
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("boundary", "n", "order", "method", "rounds", "batch", "median_ms",
                     "min_ms", "max_ms", "paired_fmm_over_method", "phi_l2", "g_l2",
                     "screen_cycles", "cycles"))
    for row in summarize(args.samples):
        writer.writerow([f"{x:.9g}" if isinstance(x, float) else x for x in row])


if __name__ == "__main__":
    main()
