#!/usr/bin/env python3
"""Summarize alternating dg_bfp --time-storage CSVs, including every regression."""

import csv
import math
import statistics
import sys
from collections import defaultdict


def summarize(paths):
    methods = ("storage", "storage_pair")
    samples = defaultdict(list)
    for path in paths:
        with open(path, newline="") as src:
            rows = iter(csv.DictReader(src))
            for cells in (32, 64, 96, 4096, 65536):
                for dim in (2, 3):
                    for r in range(36 if cells == 4096 else 24):
                        pair = {}
                        for method in methods[::-1] if r % 2 else methods:
                            row = next(rows, None)
                            if not row or (int(row["dimension"]), int(row["cells"]),
                                           row["method"], int(row["round"])) != (dim, cells, method, r):
                                raise ValueError(f"{path}: missing or unordered timing near {dim}D {cells} {r}")
                            ns = float(row["ns_per_field_cell"])
                            if not math.isfinite(ns) or ns <= 0:
                                raise ValueError(f"{path}: invalid duration")
                            pair[method] = ns
                        samples[dim, cells].append(tuple(pair[m] for m in methods))
            if next(rows, None) is not None:
                raise ValueError(f"{path}: extra timing rows")
    out = csv.writer(sys.stdout)
    out.writerow(["dimension", "cells", "pairs", "storage_ns", "storage_pair_ns",
                  "change_pct", "pair_wins", "median_paired_change_pct",
                  "storage_q1", "storage_q3", "pair_q1", "pair_q3"])
    for (dim, cells), values in sorted(samples.items()):
        a, b = zip(*values)
        lo, old, hi = statistics.quantiles(a, method="inclusive")
        low, new, high = statistics.quantiles(b, method="inclusive")
        out.writerow([dim, cells, len(values), old, new, 100 * (new / old - 1),
                      sum(y < x for x, y in values),
                      statistics.median(100 * (y / x - 1) for x, y in values),
                      lo, hi, low, high])


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("Usage: summarize_storage.py timings.csv [timings2.csv ...]")
    summarize(sys.argv[1:])
