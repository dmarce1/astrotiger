"""Time matched stellar evolutions on a single CPU, alternating which binary runs first."""

import argparse
from collections import defaultdict
import csv
import math
import os
from statistics import median
import sys

from nodal_gravity_compare import CASES, KEYS, METRICS, check_pair, run


def timed(binary, flux, initial, mode, options):
    row = run(binary, flux, initial, mode, **options)
    if int(row["field_solves"]) != int(row["stages"]) or int(row["fallbacks"]):
        raise ValueError(f"{binary} expected one field solve per stage without fallbacks")
    hydro, gravity, total = (float(row[k]) for k in ("hydro_s", "gravity_s", "advance_s"))
    if not (hydro > 0 and gravity > 0 and math.isfinite(total) and
            math.isclose(hydro + gravity, total, rel_tol=2e-12)):
        raise ValueError(f"{binary} invalid times {hydro}, {gravity}, {total}")
    return row


def compare_kernel(description, measure, *, phases, mode_column, counters, repeats, extra=()):
    """Alternate a single kernel inside the same SIMD binary and check the full final rows."""
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("binary")
    parser.add_argument("output", help="raw sample CSV, with the summary written to stdout")
    parser.add_argument("--repeats", type=int, default=repeats)
    args = parser.parse_args()
    if args.repeats < 2 or args.repeats % 2:
        parser.error("use a positive even repeat count for balanced order")
    if hasattr(os, "sched_getaffinity") and len(os.sched_getaffinity(0)) != 1:
        parser.error("pin the script to one CPU, for example with taskset")
    with open(args.output, "w", newline="") as stream:
        modes = ("scalar", "simd")
        cases = [(flux, initial, mode, {}) for initial, mode in CASES for flux in ("LLF", "HLLC")]
        cases.append(("HLLC", "spin", "auto", dict(side=16, duration=0.01, steps=1)))
        times = [f"{p}_s" for p in phases]
        fields = ["repeat", "first", mode_column, *KEYS, *METRICS, *extra, "simd_width",
                  "simd_elements", "field_solves", *counters, *times]
        exclude = set(times) | set(counters)
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        groups = defaultdict(list)
        for repeat in range(args.repeats + 1):
            suite = []
            for i, case in enumerate(cases):
                order = modes if (repeat + i) % 2 else modes[::-1]
                rows = {name: measure(args.binary, name, case) for name in order}
                a, b = rows["scalar"], rows["simd"]
                key = tuple(a[k] for k in ("M", "flux", "initial", "mode"))
                # Check the entire final solver row, including diagnostics omitted from the CSV.
                differences = [k for k in a if k not in exclude and a[k] != b[k]]
                if differences:
                    raise ValueError(f"Repeat {repeat} {key} changed columns {differences}")
                if repeat == 0:
                    continue  # Validate the warmup but exclude it from timings.
                for name in order:
                    writer.writerow({"repeat": repeat, "first": order[0], mode_column: name,
                                     **rows[name]})
                stream.flush()
                durations = [1000 * float(rows[name][p]) for p in times for name in modes]
                groups[key].append(durations)
                if key[0] == "8":
                    suite.append(durations)
            if repeat:
                # Sum each paired ten-case workload before computing median speedups.
                groups["8", "all", "all", "all"].append([sum(v) for v in zip(*suite)])
            label = f"repeat {repeat}" if repeat else "warmup"
            print("Completed", label, file=sys.stderr, flush=True)

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["M", "flux", "initial", "mode", "pairs"] +
                    [f"{s}_{p}_ms" for p in phases for s in modes] +
                    [f"{p}_speedup" for p in phases])
    for key, pairs in groups.items():
        ratios = [[x / y for x, y in zip(row[::2], row[1::2])] for row in pairs]
        metrics = [*zip(*pairs), *zip(*ratios)]
        writer.writerow([*key, len(pairs), *(f"{median(v):.6f}" for v in metrics)])


def samples(args):
    cases = [(flux, initial, mode, {}) for initial, mode in CASES for flux in ("LLF", "HLLC")]
    if args.large:
        cases.append(("HLLC", "spin", "auto", dict(side=16, duration=0.01, steps=1)))
    for trial in range(args.repeats + 1):
        for index, case in enumerate(cases):
            order = ("scalar", "simd") if (trial + index) % 2 else ("simd", "scalar")
            rows = {key: timed(getattr(args, key), *case) for key in order}
            result = check_pair(rows["scalar"], rows["simd"])
            if trial == 0:  # Validate both warmups, then discard their timings.
                continue
            for key in ("scalar", "simd"):
                for name in ("field_solves", "hydro_s", "gravity_s", "advance_s"):
                    result[f"{key}_{name}"] = rows[key][name]
            yield dict(repeat=trial, first=order[0], **result)
        label = "warmup" if trial == 0 else f"repeat {trial}"
        print(f"Completed {label}", file=sys.stderr, flush=True)


def report(rows):
    """Summarize each profile and the ten-case workload in milliseconds."""
    metrics = [f"{solver}_{phase}_s" for phase in ("hydro", "gravity", "advance")
               for solver in ("scalar", "simd")]
    cases = defaultdict(list)
    suite = defaultdict(list)
    for row in rows:
        key = tuple(row[k] for k in ("M", "flux", "initial", "mode"))
        times = [float(row[name]) * 1000 for name in metrics]
        cases[key].append(times)
        if row["M"] == "8":
            suite[row["repeat"]].append(times)
    # Keep measurements paired. Sum each full suite before taking medians.
    for trial, group in suite.items():
        if len(group) != 2 * len(CASES):
            raise ValueError(f"Incomplete 8³ workload in repeat {trial}")
        cases["8", "all", "all", "all"].append([sum(v) for v in zip(*group)])

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["M", "flux", "initial", "mode", "pairs"] +
                    [name[:-2] + "_ms" for name in metrics] +
                    ["hydro_speedup", "gravity_speedup", "advance_speedup",
                     "min_advance_speedup", "max_advance_speedup"])
    for key, pairs in cases.items():
        ratios = [[sample[i] / sample[i + 1] for sample in pairs] for i in (0, 2, 4)]
        values = [median(v) for v in zip(*pairs)] + [median(v) for v in ratios]
        values.extend((min(ratios[2]), max(ratios[2])))
        writer.writerow([*key, len(pairs), *(f"{value:.5f}" for value in values)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scalar")
    parser.add_argument("simd")
    parser.add_argument("output")
    parser.add_argument("--repeats", type=int, default=6)
    parser.add_argument("--large", action="store_true", help="also time the 16³ HLLC spin check")
    args = parser.parse_args()
    if args.repeats < 2 or args.repeats % 2:
        parser.error("use a positive even repeat count for balanced order")
    if hasattr(os, "sched_getaffinity") and len(os.sched_getaffinity(0)) != 1:
        parser.error("pin the script to one CPU, for example with taskset")
    with open(args.output, "w", newline="") as stream:
        writer = None
        for sample in samples(args):
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=sample.keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerow(sample)
            stream.flush()
    with open(args.output, newline="") as stream:
        report(csv.DictReader(stream))
