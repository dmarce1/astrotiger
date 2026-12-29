#!/usr/bin/env python3
"""Summarize CSV files produced by dg_bfp, with medians in ns per field cell."""

import csv
import statistics
import sys
from collections import defaultdict
from math import isfinite

def rows(path):
    with open(path, newline="") as src:
        yield from csv.DictReader(src)


def main(accuracy, timings):
    samples = defaultdict(dict)
    errors = {}
    for row in rows(accuracy):
        key = int(row["dimension"]), row["method"]
        if key in errors or int(row["cells"]) != 4096:
            raise ValueError("unexpected accuracy row")
        errors[key] = row["rms"], row["max_abs"]
    for row in rows(timings):
        key = int(row["dimension"]), int(row["cells"]), row["method"]
        r = int(row["round"])
        ns = float(row["ns_per_field_cell"])
        if r in samples[key] or not isfinite(ns) or ns <= 0:
            raise ValueError(f"invalid measurement for {key} at round {r}")
        samples[key][r] = ns
    writer = csv.writer(sys.stdout)
    writer.writerow(["dimension", "cells", "method", "median_ns", "p25_ns", "p75_ns",
                     "time_over_float", "time_over_double", "time_over_fused", "time_over_optimized",
                     "time_over_guarded", "time_over_specialized", "rms", "max_abs"])
    for dim in (2, 3):
        for cells in (64, 4096, 65536):
            method_rows = {}
            methods = ("float", "double", "storage", "separate", "fused", "optimized",
                       "guarded", "specialized", "streamed")
            for method in methods:
                data = samples.pop((dim, cells, method))
                if data.keys() != set(range(len(methods) * (4 if cells == 4096 else 2))):
                    raise ValueError("missing or extra rounds")
                method_rows[method] = statistics.quantiles(data.values(), method="inclusive")
            for method, (lo, mid, hi) in method_rows.items():
                error = errors.pop((dim, method)) if cells == 4096 else ("", "")
                writer.writerow([dim, cells, method, mid, lo, hi, mid / method_rows["float"][1],
                                 mid / method_rows["double"][1], mid / method_rows["fused"][1],
                                 mid / method_rows["optimized"][1],
                                 mid / method_rows["guarded"][1],
                                 mid / method_rows["specialized"][1], *error])
    if samples or errors:
        raise ValueError("unexpected data")


if __name__ == "__main__":
    main(*sys.argv[1:])
