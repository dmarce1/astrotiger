"""Validate paired timings against the untimed solutions and write an offline report."""

import csv
from itertools import product
import json
import math
from pathlib import Path
from statistics import median, quantiles
import sys


def rows(path):
    with path.open() as f:
        for row in csv.DictReader(f):
            yield {k: (s if k == "method" else float(s)) for k, s in row.items()}


def key(r):
    return r["degree"], r["order"], r["z"], r["method"]


def pack(source, dest):
    groups = {}
    for r in rows(source):
        k = key(r)
        series = groups.setdefault(k, {})
        if r["repeat"] in series:
            raise ValueError(f"Repeated measurement at {k}")
        series[r["repeat"]] = r
    with dest.open("w") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["degree", "order", "z", "method", "cells", "steps", "norm_squared",
                      *[f"ns_{i}" for i in range(6)]])
        for k, series in sorted(groups.items()):
            info = {(r["cells"], r["steps"], r["norm_squared"]) for r in series.values()}
            if len(info) != 1 or set(series) != set(range(6)):
                raise ValueError(f"Inconsistent repetitions at {k}")
            out.writerow([*k, *info.pop(), *[series[i]["ns"] for i in range(6)]])


def collect(directory, timing_file=None):
    samples = list(rows(directory / "accuracy.csv"))
    lookup = {key(r): r for r in samples}
    depths = [0, .01, .1, 1, 3, 10, 30, 100, 1000]
    expected = set(product(range(1, 5), range(1, 5), depths, ("ader", "imex")))
    if set(lookup) != expected or len(samples) != len(expected):
        raise ValueError("Missing or duplicated accuracy rows")
    pairs = {k: {} for k in lookup}
    for r in rows(timing_file or directory / "timings.csv"):
        k = key(r)
        a = lookup[k]
        if (pairs[k] or r["cells"] != 32 or r["steps"] != 4 * (2 * a["order"] - 1)
                or not all(0 < r[f"ns_{i}"] < math.inf for i in range(6))
                or not math.isclose(r["norm_squared"], a["norm_squared"], rel_tol=2.e-11)):
            raise ValueError(f"Bad timed sample {r}")
        for i in range(6):
            pairs[k][i] = r[f"ns_{i}"] / (r["cells"] * r["steps"])
    for k, r in lookup.items():
        r["steps"] = int(4 * (2 * r["order"] - 1))
        if not (r["radius_delta"] < 1.e-5 and math.isfinite(r["radius"])):
            raise ValueError(f"Review equilibrium Jacobian at {k}")
        if r["completed"] < r["steps"]:
            if pairs[k] or math.isfinite(r["norm_squared"]):
                raise ValueError(f"Unexpected completed timing at {k}")
            continue
        if set(pairs[k]) != set(range(6)):
            raise ValueError(f"Missing repetitions for {k}")
        if not (r["peak_gain"] < 2 and r["energy_drift"] < 1.e-11
                and r["momentum_drift"] < 1.e-11 and r["min_heat"] > 0
                and r["min_energy"] > 0 and r["max_speed"] < 1):
            raise ValueError(f"Review stability and conservation at {k}")
        r["ns"] = median(pairs[k].values())
        r["q1"], _, r["q3"] = quantiles(pairs[k].values(), method="inclusive")
    for n, p, z in product(range(1, 5), range(1, 5), depths):
        a, b = [(n, p, z, method) for method in ("ader", "imex")]
        if pairs[a] and pairs[b] and max(lookup[a]["radius"], lookup[b]["radius"]) <= 1.00001:
            lookup[a]["speed"] = median(pairs[b][i] / pairs[a][i] for i in range(6))
    return samples


if __name__ == "__main__":
    if sys.argv[1] == "--pack":
        pack(Path(sys.argv[2]), Path(sys.argv[3]))
        sys.exit(0)
    data = []
    for state in ("relaxation", "equilibrium"):
        for case in collect(Path(sys.argv[1]) / state):
            sample = {k: None if isinstance(v, float) and not math.isfinite(v) else v
                      for k, v in case.items()}
            data.append(dict(sample, state=state))
    study = Path(sys.argv[1])
    baseline, control, pulse = [], [], []
    if (study / "pulse.csv").exists():
        for case in rows(study / "pulse.csv"):
            pulse.append({k: None if isinstance(v, float) and not math.isfinite(v) else v
                          for k, v in case.items()})
        expected = set(product(range(1, 5), (1, 3, 10, 30, 100, 1000),
                               ("unsplit", "adaptive", "imex")))
        if len(pulse) != len(expected) or {(r["degree"], r["z"], r["method"]) for r in pulse} != expected:
            raise ValueError("Incomplete delayed pulse study")
    balance = []
    if (study / "balance.csv").exists():
        balance = list(rows(study / "balance.csv"))
        expected = set(product(range(1, 5), (1, 3), (.0004, .0002), (1, -1)))
        found = {(r["degree"], r["z"], r["amplitude"], r["sign"]) for r in balance}
        if found != expected or len(balance) != len(expected):
            raise ValueError("Incomplete balance study")
        for r in balance:
            if (r["intervals"] > 1) != (r["sign"] < 0) or not (0 <= r["mean_error"] < math.inf):
                raise ValueError("Unexpected interval selection in the balance study")
    if (study / "refine.csv").exists():
        with (study / "refine.csv").open() as f:
            for row in csv.DictReader(f):
                control.append({k: (s if k == "variant" else float(s) if s else None)
                                for k, s in row.items()})
        for state in ("relaxation", "equilibrium"):
            previous = "thermal_adaptive" if balance else "thermal_layer" if pulse else "thermal"
            folder = Path(__file__).parent / previous / state
            matched = study / state / "source_timings.csv"
            prior = collect(folder, matched) if balance and matched.exists() else rows(folder / "accuracy.csv")
            for case in prior:
                if case["method"] == "ader":
                    values = {k: v for k, v in case.items() if k in (
                        "degree", "order", "z", "end_all", "fine_all", "first_all",
                        "end_energy", "end_heat", "end_velocity", "first_heat",
                        "extra_predictors", "fine_extra_predictors", "ns", "q1", "q3")}
                    baseline.append(dict(values, state=state, method="original"))
    template = Path(__file__).with_suffix(".html.in").read_text()
    template = template.replace("__BALANCE__", json.dumps(balance, allow_nan=False))
    template = template.replace("__PULSE__", json.dumps(pulse, allow_nan=False))
    template = template.replace("__REFINE__", json.dumps(control, allow_nan=False))
    template = template.replace("__BASELINE__", json.dumps(baseline, allow_nan=False))
    Path(sys.argv[2]).write_text(template.replace("__SAMPLES__", json.dumps(data, allow_nan=False)))
