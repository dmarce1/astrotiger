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


def collect(directory):
    samples = list(rows(directory / "accuracy.csv"))
    lookup = {key(r): r for r in samples}
    depths = [0, .01, .1, 1, 3, 10, 30, 100, 1000]
    expected = set(product(range(1, 5), range(1, 5), depths, ("ader", "imex")))
    if set(lookup) != expected or len(samples) != len(expected):
        raise ValueError("Missing or duplicated accuracy rows")
    pairs = {k: {} for k in lookup}
    for r in rows(directory / "timings.csv"):
        k = key(r)
        a = lookup[k]
        i = r["repeat"]
        if (i in pairs[k] or r["cells"] != 32 or r["steps"] != 4 * (2 * a["order"] - 1)
                or not (0 < r["ns"] < math.inf)
                or not math.isclose(r["norm_squared"], a["norm_squared"], rel_tol=2.e-11)):
            raise ValueError(f"Bad timed sample {r}")
        pairs[k][i] = r["ns"] / (r["cells"] * r["steps"])
    for k, r in lookup.items():
        if set(pairs[k]) != set(range(6)):
            raise ValueError(f"Missing repetitions for {k}")
        if not (r["radius_delta"] < 1.e-5 and r["energy_drift"] < 1.e-11
                and r["momentum_drift"] < 1.e-11 and r["min_heat"] > 0
                and r["min_energy"] > 0 and r["max_speed"] < 1):
            raise ValueError(f"Review stability and conservation at {k}")
        r["steps"] = int(4 * (2 * r["order"] - 1))
        r["ns"] = median(pairs[k].values())
        r["q1"], _, r["q3"] = quantiles(pairs[k].values(), method="inclusive")
    for n, p, z in product(range(1, 5), range(1, 5), depths):
        a, b = [(n, p, z, method) for method in ("ader", "imex")]
        if max(lookup[a]["radius"], lookup[b]["radius"]) <= 1.00001:
            lookup[a]["speed"] = median(pairs[b][i] / pairs[a][i] for i in range(6))
    return samples


if __name__ == "__main__":
    data = collect(Path(sys.argv[1]))
    template = Path(__file__).with_suffix(".html.in").read_text()
    Path(sys.argv[2]).write_text(template.replace("__SAMPLES__", json.dumps(data, allow_nan=False)))
