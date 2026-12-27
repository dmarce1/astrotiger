#!/usr/bin/env python3
"""Compare measured AMR runs under fixed memory and error limits.

Write matches.csv and matches.md beside the input results.csv.
"""
import argparse
import csv
from decimal import Decimal, InvalidOperation
from pathlib import Path


METHODS = ("jump", "guillet", "persson", "combined")
FIELDS = ("threshold", "peak_bytes", "error", "rss_kib", "cells", "steps")
DEFAULT = Decimal("0.08")
# Round the default to convenient ceilings for a less threshold-sensitive comparison.
ROUND_LIMITS = {"pulse": (3 << 20, Decimal("0.00015")), "sod": (8 << 20, Decimal("0.0075"))}


def read_runs(path):
    cases = {}
    with path.open(newline="") as stream:
        rows = csv.DictReader(stream)
        missing = {"case", "method", *FIELDS}.difference(rows.fieldnames or ())
        if missing:
            raise ValueError(f"Missing columns: {sorted(missing)}")
        for row in rows:
            try:
                row["peak_bytes"] = int(row["peak_bytes"])
                row["error"] = Decimal(row["error"])
                threshold = Decimal(row["threshold"])
                if (not row["case"] or row["method"] not in METHODS or row["peak_bytes"] <= 0
                        or not row["error"].is_finite() or row["error"] < 0
                        or not threshold.is_finite() or threshold <= 0):
                    raise ValueError
            except (InvalidOperation, ValueError, TypeError):
                raise ValueError(f"Invalid measurement on line {rows.line_num}") from None
            case = row["case"]
            if case not in cases:
                cases[case] = {m: [] for m in METHODS}
            cases[case][row["method"]].append({k: row[k] for k in FIELDS})
    if not cases:
        raise ValueError("No measurements")
    for case, runs in cases.items():
        missing = [m for m in METHODS if not runs[m]]
        if missing:
            raise ValueError(f"{case} has no measurements for {', '.join(missing)}")
        if sum(Decimal(r["threshold"]) == DEFAULT for r in runs["jump"]) != 1:
            raise ValueError(f"{case} requires exactly one jump run at 0.08")
    return cases


def frontier(rows):
    # As memory increases, retain only strictly better errors. Prefer the
    # default threshold when two runs have identical memory and error.
    def key(r):
        t = Decimal(r["threshold"])
        return r["peak_bytes"], r["error"], t != DEFAULT, t

    result = []
    for row in sorted(rows, key=key):
        if not result or row["error"] < result[-1]["error"]:
            result.append(row)
    return result


def limits(runs, curves, field, baseline):
    # Sample actual changes in the optimum inside the shared measured range.
    low = max(min(r[field] for r in rows) for rows in runs.values())
    high = min(max(r[field] for r in rows) for rows in runs.values())
    values = sorted({r[field] for curve in curves.values() for r in curve
                     if low < r[field] < high and r[field] != baseline})
    n = min(3, len(values))
    chosen = [values[(2 * i + 1) * len(values) // (2 * n)] for i in range(n)]
    return sorted([baseline, *chosen])


def ratio(run, jump, field):
    if not run or not jump or not jump[field]:
        return ""
    return Decimal(run[field]) / jump[field]


def compare(case, runs, writer, md):
    default = next(r for r in runs["jump"] if Decimal(r["threshold"]) == DEFAULT)
    curves = {m: frontier(rows) for m, rows in runs.items()}
    print(f"\n## {case}", file=md)
    for field, goal, heading in (("peak_bytes", "error", "Minimum error by peak memory budget"),
                                 ("error", "peak_bytes", "Minimum peak memory by error target")):
        label = "Budget (bytes)" if field == "peak_bytes" else "Error target"
        print(f"\n### {heading}\n", file=md)
        print(f"| {label} | Method | Threshold | Peak (bytes) | Peak / jump | Error | Error / jump |",
              file=md)
        print("|---:|:---|---:|---:|---:|---:|---:|", file=md)
        baseline = default[field]
        bounds = set(limits(runs, curves, field, baseline))
        if case in ROUND_LIMITS:
            bounds.add(ROUND_LIMITS[case][int(field == "error")])
        for limit in sorted(bounds):
            selected = {m: min((r for r in curve if r[field] <= limit),
                               key=lambda r: r[goal], default=None) for m, curve in curves.items()}
            cap = f"{limit:,}" if field == "peak_bytes" else f"{limit:.6g}"
            if limit == baseline:
                cap = f"**{cap}**"
            for method, run in selected.items():
                memory = ratio(run, selected["jump"], "peak_bytes")
                error = ratio(run, selected["jump"], "error")
                writer.writerow([case, field, limit, int(limit == baseline), method,
                                 *((run or {}).get(k, "") for k in FIELDS), memory, error])
                if run:
                    values = [run["threshold"], f"{run['peak_bytes']:,}",
                              f"{memory:.4f}" if memory != "" else "—", f"{run['error']:.6g}",
                              f"{error:.4f}" if error != "" else "—"]
                else:
                    values = ["—"] * 5
                print(f"| {cap} | {method} | {' | '.join(values)} |", file=md)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, nargs="?", default=Path("results.csv"))
    args = parser.parse_args()
    try:
        cases = read_runs(args.results)
        directory = args.results.parent
        with (directory / "matches.csv").open("w", newline="") as out, \
                (directory / "matches.md").open("w", encoding="utf-8") as md:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(["case", "constraint", "limit", "baseline_limit", "method",
                             *FIELDS, "peak_over_jump", "error_over_jump"])
            print("# AMR refinement comparisons\n", file=md)
            print("Bold limits come from jump at 0.08. Rounded limits appear alongside up to three other observed "
                  "trade-offs inside the range shared by all methods. Each row is a measured "
                  "run at or below the limit. Ratios use the best feasible jump run at that "
                  "limit. A dash means no qualifying run or an undefined ratio.", file=md)
            for case, runs in cases.items():
                compare(case, runs, writer, md)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
