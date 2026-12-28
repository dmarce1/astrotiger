#!/usr/bin/env python3
"""Choose a shared HPXFFT packet budget, then run the fixed-mesh comparison."""
import argparse
import csv
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys

DEFAULT = 8192
# At four sites and above a 128^3 peer block fits the default. At
# eight sites 2048 KiB also gives an identical full-block schedule.
CANDIDATES = {2: (128, 512, 2048, DEFAULT, 0),
              4: (128, 512, 2048, DEFAULT), 8: (128, 512, DEFAULT)}
HEADER = ("sites,dimensions,boundary,n,order,method,reps,setup_ms,first_ms,"
          "warm_ms,redistribute_ms,transforms_ms,phi_l2,g_l2,cycles,residual").split(",")


def choose(timing):
    """Compare paired runs on both boundaries. Ties favor the smaller buffer."""
    scores = {}
    for size in CANDIDATES[2]:
        means = []
        for sweep in (1, 2):
            ratios = []
            for sites, candidates in CANDIDATES.items():
                budget = size if size in candidates else DEFAULT
                for bc in ("periodic", "isolated"):
                    base = timing[sweep, sites, bc, DEFAULT]
                    ratios.append(timing[sweep, sites, bc, budget] / base)
            means.append(statistics.geometric_mean(ratios))
        scores[size] = statistics.geometric_mean(means), max(means)
    score, size = min((avg, size or math.inf) for size, (avg, worst) in scores.items()
                      if worst <= 1.)
    return (0 if size == math.inf else size) if score <= .97 else DEFAULT


def run(binary, cores, emit):
    timing = {}
    errors = {}
    launcher = Path(__file__).with_name("launch_distributed.sh")

    def measure(sweep, sites, budget, n):
        env = dict(os.environ, FFT_N=str(n), FFT_REPS="3", FFT_TUNE=str(int(sweep != 0)),
                   HPXFFTW_STRIP_KIB=str(budget), HPXFFTW_RENDEZVOUS="1", OCTOII_CUDA="0")
        cmd = ["bash", str(launcher), binary, *cores[:sites]]
        output = subprocess.check_output(cmd, env=env, text=True)
        rows = csv.DictReader(output.splitlines())
        if rows.fieldnames != HEADER:
            raise ValueError(f"unexpected benchmark header {rows.fieldnames}")
        seen = set()
        for row in rows:
            bc, method = row["boundary"], row["method"]
            d, order = int(row["dimensions"]), int(row["order"])
            key = (d, bc, order, method)
            if (row["sites"] != str(sites) or row["n"] != str(n) or
                    row["reps"] != "3" or key in seen or None in row):
                raise ValueError(f"invalid benchmark row {row}")
            seen.add(key)
            numbers = [float(row[k]) for k in HEADER[7:]]
            if not all(map(math.isfinite, numbers)) or float(row["warm_ms"]) <= 0:
                raise ValueError(f"invalid measurement {row}")
            error = (float(row["phi_l2"]), float(row["g_l2"]))
            previous = errors.setdefault((n, key), error)
            if any(not math.isclose(x, y, rel_tol=1e-9, abs_tol=2e-13)
                   for x, y in zip(error, previous)):
                raise ValueError(f"accuracy changed across sites or packets {row}")
            if sweep:
                timing[sweep, sites, bc, budget] = float(row["warm_ms"])
            emit([sweep, budget, *[row[k] for k in HEADER]])
        expected = {(3, bc, 4, "hpxfft") for bc in ("periodic", "isolated")}
        if not sweep:
            expected.update((d, bc, 2, "hpxfft")
                            for d in (2, 3) for bc in ("periodic", "isolated"))
            expected.add((3, "periodic", 2, "mg_distributed"))
            if sites == 1:
                expected.add((3, "isolated", 2, "mg_multipole"))
        if seen != expected:
            raise ValueError(f"unexpected coverage {seen ^ expected}")
        sys.stdout.flush()

    order = [(p, k) for p, budgets in CANDIDATES.items() for k in budgets]
    for sweep, sequence in ((1, order), (2, reversed(order))):
        for sites, budget in sequence:
            measure(sweep, sites, budget, 128)
    selected = choose(timing)
    print(f"Selected HPXFFTW_STRIP_KIB={selected}", file=sys.stderr, flush=True)
    for width in (32, 64, 128):
        for p in (1, 2, 4, 8):
            measure(0, p, selected, width)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary")
    parser.add_argument("cores", nargs=8)
    args = parser.parse_args()
    if len(set(args.cores)) != 8 or not all(x.isdecimal() for x in args.cores):
        parser.error("provide eight distinct reserved physical CPU numbers")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["sweep", "strip_kib", *HEADER])
    run(args.binary, args.cores, writer.writerow)
