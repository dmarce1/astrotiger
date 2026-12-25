"""Time single-solve and independent Hermite transfer on the same stellar cases.

Pin this process to one CPU. Cases 0..9 are the five standard initial states,
LLF then HLLC for each. Case 10 is one 16³ rotating HLLC step. Use distinct
output paths for independent workers. Supply --reference OLD_SCALAR OLD_SIMD
to compare jet against an earlier build of jet instead of james.
"""

import argparse
import csv
import os
from pathlib import Path
import platform
import sys
import time

from nodal_gravity_compare import CASES, KEYS, METRICS, check_pair
from nodal_gravity_timing import timed


PROFILES = [(flux, initial, mode, {}) for initial, mode in CASES for flux in ("LLF", "HLLC")]
PROFILES.append(("HLLC", "spin", "auto", dict(side=16, duration=0.01, steps=1)))
METHODS = ("james", "jet")
PHASES = ("hydro_s", "gravity_s", "advance_s")
FIELDS = ("host", "cpu", "degree", "case", "repeat", "control", "method", "first",
          *KEYS, *METRICS, "simd_width", "simd_elements", "field_solves", "james_calls",
          *PHASES, "wall_s")


def measure(args, writer, trial, degree, case):
    reverse = (trial + degree + case) % 2
    methods = ("reference", "jet") if args.reference else METHODS
    rows = {}
    for control in (("simd", "scalar") if reverse else ("scalar", "simd")):
        if args.control not in ("both", control):
            continue
        order = methods if reverse == (control == "simd") else methods[::-1]
        for method in order:
            name = f"jet{degree}" if args.reference else f"{method}{degree}"
            binary = getattr(args, control)
            if method == "reference":
                binary = args.reference[0 if control == "scalar" else 1]
            os.environ["ASTROTIGER_GRAVITY_HERMITE"] = name
            print(f"Trial {trial} case {case} {control} {name} {binary}",
                  file=sys.stderr, flush=True)
            start = time.monotonic()
            row = timed(binary, *PROFILES[case])
            wall = time.monotonic() - start
            if float(row.get("peak_binding_correction", 0)) != 0:
                raise ValueError(f"Unexpected binding correction in {name}")
            row.setdefault("simd_width", "1")
            row.setdefault("simd_elements", "0")
            if (control == "simd") != (int(row["simd_elements"]) > 0):
                raise ValueError(f"Unexpected SIMD work in {control}")
            rows[control, method] = row
            calls = int(row["field_solves"]) * (1 if method == "james" else (degree + 1)**3)
            writer.writerow(dict(row, host=platform.node(), cpu=args.cpu, degree=degree, case=case,
                                 repeat=trial, control=control, method=method, first=order[0],
                                 james_calls=calls, wall_s=f"{wall:.9f}"))
        ratios = [float(rows[control, "jet"][k]) / float(rows[control, methods[0]][k]) for k in PHASES]
        print(trial, degree, case, control, *(f"{x:.5f}" for x in ratios), sep=",", flush=True)
    if args.control == "both":
        for method in methods:
            check_pair(rows["scalar", method], rows["simd", method])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scalar")
    parser.add_argument("simd")
    parser.add_argument("output", type=Path)
    parser.add_argument("--reference", nargs=2, metavar=("OLD_SCALAR", "OLD_SIMD"))
    parser.add_argument("--control", choices=("both", "scalar", "simd"), default="both")
    parser.add_argument("--degrees", type=int, nargs="+", choices=(1, 2, 3), default=[1, 2, 3])
    parser.add_argument("--cases", type=int, nargs="+", choices=range(11), default=range(10))
    parser.add_argument("--repeats", type=int, default=1)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("repeats must be positive")
    cpus = os.sched_getaffinity(0)
    if len(cpus) != 1:
        parser.error("pin the benchmark to one CPU with taskset")
    args.cpu = next(iter(cpus))
    os.environ.update(ASTROTIGER_GRAVITY_SMOOTHER="simd", ASTROTIGER_SURFACE="simd")
    print("repeat,degree,case,control,hydro_ratio,gravity_ratio,advance_ratio")
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for trial in range(1, args.repeats + 1):
            for degree in args.degrees:
                for case in args.cases:
                    measure(args, writer, trial, degree, case)
                    stream.flush()
