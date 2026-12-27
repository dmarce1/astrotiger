#!/usr/bin/env python3
"""Summarize paired HPX MHD samples and validate work and traffic."""
import csv
from collections import defaultdict
from math import comb
from pathlib import Path
from statistics import median
import sys


def interval(values):
    # Equal-tail order statistics for a continuous population median.
    n = len(values)
    limits = [k for k in range(n // 2)
              if 2 * sum(comb(n, j) for j in range(k + 1)) <= .05 * 2**n]
    if not limits:
        return "", ""
    k = max(limits)
    ordered = sorted(values)
    return f"{ordered[k]:.4f}", f"{ordered[-1 - k]:.4f}"


def main(paths):
    groups = defaultdict(lambda: defaultdict(dict))
    for path in paths:
        with Path(path).open() as f:
            for row in csv.DictReader(f):
                trial = groups[int(row["sites"]), row["case"]][int(row["rep"])]
                if row["variant"] in trial:
                    raise ValueError("Duplicate run")
                trial[row["variant"]] = row
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["sites", "case", "reference", "candidate", "metric", "n",
                  "reference_median", "candidate_median", "reference_max", "candidate_max",
                  "median_change_pct", "low_pct", "high_pct", "faster_or_smaller"])
    for (sites, case), samples in sorted(groups.items()):
        if sorted(samples) != list(range(-1, len(samples) - 1)):
            raise ValueError("Nonconsecutive repetitions")
        work = set()
        for entry in samples.values():
            if entry.keys() != {"control", "early", "ready"}:
                raise ValueError("Incomplete matched triple")
            for run in entry.values():
                work.add(tuple(run[k] for k in ("stages", "bytes", "buffers", "remote_cells")))
        if len(work) != 1:
            raise ValueError("Inconsistent work")
        del samples[-1]
        for ref, candidate in (("control", "early"), ("control", "ready"), ("early", "ready")):
            for metric in ("terms_s", "problem_s", "console_kib"):
                left = [float(x[ref][metric]) for x in samples.values()]
                right = [float(x[candidate][metric]) for x in samples.values()]
                delta = [100 * (b / a - 1) for a, b in zip(left, right)]
                out.writerow([sites, case, ref, candidate, metric, len(left),
                              f"{median(left):.10g}", f"{median(right):.10g}",
                              max(left), max(right), f"{median(delta):.4f}",
                              *interval(delta), sum(x < 0 for x in delta)])


if __name__ == "__main__":
    main(sys.argv[1:])
