"""Alternate solver builds, retaining complete pairs and checking convergence and traffic."""

import argparse
import csv
import io
import math
from pathlib import Path
import statistics
import subprocess
import time


def sample(host, algorithm):
    binary = Path("b-" + host) / algorithm
    rows = subprocess.check_output([str(binary), "--time"], text=True)
    table = list(csv.DictReader(io.StringIO(rows)))
    if len(table) != 33 or any(not (0 < float(r["us"]) < math.inf) for r in table):
        raise ValueError(f"Bad timing data from {binary}")
    return table


def measure(path, rounds, budget):
    start = time.monotonic()
    longest = 0
    reference = {}
    writer = None
    with path.open("x", newline="") as f:
        for i in range(rounds):
            algorithms = ("original", "warp") if i % 2 == 0 else ("warp", "original")
            for host in ("main", "base"):
                if budget and time.monotonic() - start + 1.5 * longest > budget:
                    if i < 2:
                        raise RuntimeError("Need at least two complete rounds")
                    return
                before = time.monotonic()
                pair = []
                for algorithm in algorithms:
                    rows = sample(host, algorithm)
                    controls = [dict(r, us="") for r in rows]
                    if controls != reference.setdefault(host, controls):
                        raise ValueError(f"Non-timing columns changed for {host} pair {i+1}")
                    for r in rows:
                        pair.append(dict(host=host, pair=i+1, algorithm=algorithm, **r))
                if writer is None:
                    writer = csv.DictWriter(f, fieldnames=list(pair[0]), lineterminator="\n")
                    writer.writeheader()
                writer.writerows(pair)
                f.flush()
                longest = max(longest, time.monotonic() - before)
                print(host, i+1, "pairs complete", round(time.monotonic()-start, 2), "s", flush=True)


def report(path):
    cases = {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            key = tuple(row[k] for k in ("host", "test", "n", "order", "boundary", "fixed"))
            pair = cases.setdefault(key, {}).setdefault(row["pair"], {})
            if row["algorithm"] in pair:
                raise ValueError(f"Duplicate {key} entry")
            pair[row["algorithm"]] = float(row["us"])
    median = statistics.median
    print("host test n order boundary fixed original_us warp_us median_ratio low high faster pairs")
    totals = {}
    for key, data in cases.items():
        a = [d["original"] for d in data.values()]
        b = [d["warp"] for d in data.values()]
        ratios = [x / y for x, y in zip(a, b)]
        print(*key, *(f"{v:.6g}" for v in (median(a), median(b), median(ratios), min(ratios),
                                           max(ratios))), sum(v > 1 for v in ratios), len(ratios))
        group = "fixed" if key[-1] != "0" else key[1]
        totals.setdefault((key[0], group), []).append(ratios)
    for key, series in totals.items():
        ratios = [math.exp(sum(map(math.log, r)) / len(r)) for r in zip(*series)]
        print(*key, "per-pair geometric means", *(f"{x:.5f}" for x in ratios),
              "median", f"{median(ratios):.5f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--pairs", type=int, default=8)
    parser.add_argument("--budget", type=float, default=0, help="Soft limit in seconds")
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    if not args.report_only:
        measure(args.output, args.pairs, args.budget)
    report(args.output)
