"""Profile the SIMD stellar benchmark against its uninstrumented timing control."""

import argparse
from collections import defaultdict
import csv
import os
import sys

from nodal_gravity_compare import CASES, KEYS, METRICS
from nodal_gravity_timing import timed


# Change the period to reduce phase locking to the fixed V-cycle schedule.
PERIODS_US = (113, 157, 127, 149)
TIMES = ("hydro_s", "gravity_s", "advance_s")
GRAVITY = ("deposit", "gather", "poisson", "james", "forward_", "reverse_", "ghosts_",
           "restrict_adjoint_", "prolong_")


def family(key):
    return "gravity" if key.startswith(GRAVITY) else "hydro"


def measure(args):
    cases = [(flux, initial, mode, {}) for initial, mode in CASES for flux in ("LLF", "HLLC")]
    cases.append(("HLLC", "spin", "auto", dict(side=16, duration=0.01, steps=1)))
    for repeat, period in enumerate((131, *PERIODS_US)):
        os.environ["ASTROTIGER_SAMPLE_US"] = str(period)
        for i, case in enumerate(cases):
            order = ("control", "profile") if (repeat + i) % 2 else ("profile", "control")
            rows = {name: timed(getattr(args, name), *case) for name in order}
            a, b = rows["control"], rows["profile"]
            differences = [k for k in a if k not in TIMES and a[k] != b[k]]
            if differences:
                raise ValueError(f"{case} changed control columns {differences}")
            if int(b["simd_width"]) < 2 or not 0 < int(b["simd_elements"]) == int(b["interior"]):
                raise ValueError(f"{case} needs full interior SIMD coverage for FV attribution")
            if int(b["interval_us"]) != period:
                raise ValueError(f"{case} incorrect sampling interval")
            result = dict(repeat=repeat, first=order[0])
            for key in (*KEYS, *METRICS, "surface", "simd_width", "simd_elements",
                        "field_solves", "interval_us", "overruns"):
                result[key] = b[key]
            for name in order:
                for key in TIMES:
                    result[f"{name}_{key}"] = rows[name][key]
            samples = {k: int(v) for k, v in b.items() if k.startswith("samples_")}
            elapsed = (sum(samples.values()) + int(b["overruns"])) * period * 1e-6
            if abs(elapsed / float(b["advance_s"]) - 1) > 0.02:
                raise ValueError(f"{case} incomplete sampling coverage")
            if repeat:
                yield {**result, **samples}
        print("Completed", f"repeat {repeat}" if repeat else "warmup", file=sys.stderr, flush=True)


def report(rows):
    """Estimate exclusive milliseconds per case from matched control timings."""
    groups = defaultdict(list)
    for row in rows:
        counts = {k.removeprefix("samples_"): int(v) for k, v in row.items()
                  if k.startswith("samples_") and v}
        by_phase = defaultdict(int)
        for region, hits in counts.items():
            by_phase[family(region)] += hits
        # Fit the samples to the two *unprofiled* clocks independently.
        ms = {name: 1000 * float(row[f"control_{name}_s"]) for name in ("hydro", "gravity")}
        for region, hits in counts.items():
            phase = family(region)
            ms[region] = ms[phase] * hits / by_phase[phase]
        ms["surface"] = sum(v for k, v in ms.items() if k.startswith("fv_") or k == "dg_outer")
        ms["stencil"] = sum(v for k, v in ms.items() if k.startswith(("forward_", "reverse_")))
        key = tuple(row[k] for k in ("M", "initial", "mode", "flux"))
        groups[key].append(ms)
    columns = list(dict.fromkeys(key for group in groups.values() for ms in group for key in ms))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["M", "initial", "mode", "flux", "pairs"] + [k + "_ms" for k in columns])
    for key, group in groups.items():
        writer.writerow([*key, len(group),
                         *(f"{sum(t[k] for t in group) / len(group):.6f}" if k in group[0] else ""
                           for k in columns)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control")
    parser.add_argument("profile")
    parser.add_argument("output")
    args = parser.parse_args()
    if len(os.sched_getaffinity(0)) != 1:
        parser.error("pin the script to a single CPU")
    with open(args.output, "w", newline="") as stream:
        writer = None
        for row in measure(args):
            if writer is None:
                # The 32³ Poisson hierarchy has one additional level.
                extra = [k[:-2] + "32" for k in row if k.startswith("samples_") and k.endswith("_16")]
                writer = csv.DictWriter(stream, fieldnames=[*row, *extra], lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
    with open(args.output, newline="") as stream:
        report(csv.DictReader(stream))


if __name__ == "__main__":
    main()
