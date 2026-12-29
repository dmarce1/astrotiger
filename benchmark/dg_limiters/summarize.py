"""Compare alternating matched final-time runs from dg_limiter_compare."""
import csv
import math
import statistics
import sys
from collections import defaultdict


def summarize(path):
    cases = defaultdict(dict)
    with open(path, newline="") as source:
        for row in csv.DictReader(source):
            name = tuple(row[k] for k in ("eos", "integrator", "case", "order", "width"))
            pair, slot = int(row["pair"]), int(row["slot"])
            threshold, seconds = float(row["threshold"]), float(row["seconds"])
            on = threshold > 0
            runs = cases[name]
            if (pair < 1 or slot not in (0, 1) or (pair + slot) % 2 != on
                    or (pair, on) in runs or not math.isfinite(seconds) or seconds <= 0):
                raise ValueError(f"Invalid paired measurement in {name}, pair {pair}")
            runs[pair, on] = row
    if not cases:
        raise ValueError("Empty timing input")
    count = max(pair for runs in cases.values() for pair, _ in runs)
    print("EOS and method | Case | Off (ms) | FS2 (ms) | Paired speedup (range) "
          "| Density L1 off | Density L1 FS2")
    print("---|---|---:|---:|---:|---:|---:")
    for (eos, method, case, order, width), runs in cases.items():
        off, on = ([runs[i, flag] for i in range(1, count + 1)] for flag in (False, True))
        for group in (off, on):
            for field in ("threshold", "steps", "rho_l1", "p_l1", "velocity_l1",
                          "max_abs_drift", "p_min", "rho_min"):
                if len({r[field] for r in group}) != 1:
                    raise ValueError(f"Non-repeatable {field} for {eos} {method} {case}")
        if len({r["time"] for r in runs.values()}) != 1:
            raise ValueError("End times differ")
        times = [[1000 * float(r["seconds"]) for r in group] for group in (off, on)]
        ratios = [a / b for a, b in zip(*times)]
        a, b = map(statistics.median, times)
        print(f"{eos} {method.upper()} | {case} {width}² P{int(order)-1} | {a:.3f} | {b:.3f} "
              f"| {statistics.median(ratios):.3f}× ({min(ratios):.3f}–{max(ratios):.3f}) "
              f"| {float(off[0]['rho_l1']):.4g} | {float(on[0]['rho_l1']):.4g}")


if __name__ == "__main__":
    summarize(sys.argv[1])
