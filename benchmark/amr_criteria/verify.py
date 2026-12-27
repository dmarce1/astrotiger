#!/usr/bin/env python3
"""Check the archived AMR study or a reproduction in another directory."""
import argparse
import csv
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def key(row):
    return tuple(row[k] for k in ("case", "method", "threshold"))


def load(directory, plan, name, scale):
    rows = read(directory / name)
    data = {key(row): row for row in rows}
    assert len(rows) == len(plan) and set(data) == plan, name
    for r in rows:
        assert int(r["scale"]) == scale
        assert int(r["peak_bytes"]) >= 1200 * int(r["cells"])
        assert 0 < float(r["error"]) < 1 and 0 <= float(r["max_drift"]) < 1.e-10
        assert 576 <= int(r["initial_cells"]) <= int(r["cells"]) <= 96 * 96
        assert 576 <= int(r["final_cells"]) <= int(r["cells"]) and int(r["steps"]) >= 4
        assert float(r["end_time"]) == (.03 if r["case"] == "sod" else .04)
    return data


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions for validation")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=HERE)
    directory = parser.parse_args().directory
    plan = set()
    for line in (HERE / "thresholds.txt").read_text().splitlines():
        tokens = line.partition("#")[0].split()
        if tokens:
            case, method, *ts = tokens
            plan.update((case, method, t) for t in ts)
    fine = load(directory, plan, "results.csv", 2)
    coarse = load(directory, plan, "coarse_samples.csv", 1)
    for k, r in fine.items():
        for field in ("peak_bytes", "cells", "steps", "initial_cells", "final_cells", "changes", "max_drift"):
            assert r[field] == coarse[k][field], (k, field)
    for case in ("pulse", "sod"):
        change = max(abs(float(coarse[k]["error"]) / float(r["error"]) - 1)
                     for k, r in fine.items() if k[0] == case)
        print(f"{case} maximum sampling change {change:.5%}")
    matches = read(directory / "matches.csv")
    groups = {}
    for m in matches:
        field = m["constraint"]
        goal = {"error": "peak_bytes", "peak_bytes": "error"}[field]
        groups.setdefault((m["case"], field, m["limit"]), []).append(m["method"])
        eligible = [r for r in fine.values()
                    if r["case"] == m["case"] and r["method"] == m["method"]
                    and Decimal(r[field]) <= Decimal(m["limit"])]
        if eligible:
            def score(r):
                return Decimal(r[goal]), Decimal(r[field])
            assert score(m) == score(fine[key(m)]) == min(map(score, eligible)), m
        else:
            assert not (m["threshold"] or m[field] or m[goal]), m
    assert {(case, field) for case, field, _ in groups} == {
        (case, field) for case in ("pulse", "sod") for field in ("peak_bytes", "error")}
    for methods in groups.values():
        assert sorted(methods) == ["combined", "guillet", "jump", "persson"]
    print(f"Verified {len(fine)} pairs of runs and {len(matches)} comparisons")


if __name__ == "__main__":
    main()
