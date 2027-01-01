"""Run the isolated sharp and smooth octree comparisons at matching resolutions.

Usage: python3 -B benchmark/smooth_gravity.py /path/to/octoII --output new_directory
Requires a build with OCTOII_DISTRIBUTED_GRAVITY. Runs one HPX locality.
"""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess

CASES = {"binary_potential": ("_single", "_oblique", ""), "maclaurin_spheroid": ("",)}
FIELDS = ("phi_relative_l2", "g_relative_l2")


def solve(driver, output, problem, mode, n, degree):
    path = output / f"{problem}_{mode}_w{n}_d{degree}.log"
    cmd = [str(driver), "--hpx:threads=1", "--hpx:use-process-mask", "--run.problem="+problem,
           "--run.mode="+mode, f"--grid.cellsPerAxis={n}", "--grid.order=2", "--grid.boxLength=1",
           f"--gravity.multipoleDegree={degree}", "--output.enabled=false", "--amr.levels=1",
           "--amr.ratio=2", "--amr.layout=octree", "--amr.threshold=0.5", "--amr.partition=level",
           "--amr.subcycle=false", "--amr.regridInterval=0", "--amr.blockSize=4"]
    with path.open("x") as f:
        print(shlex.join(cmd), file=f, flush=True)
        subprocess.run(cmd, cwd=output, env=dict(os.environ, OCTOII_CUDA="0"),
                       stdout=f, stderr=subprocess.STDOUT, check=True)
    reports = [dict(s.split("=", 1) for s in line.split() if "=" in s)
               for line in path.read_text().splitlines() if line.startswith("case=")]
    tag = "_smooth" if mode == "smooth" else ""
    names = [problem+part+tag for part in CASES[problem]]
    if [r["case"] for r in reports] != names:
        raise ValueError(f"Missing or misordered cases in {path}")
    expected = dict(width=n, layout="octree", dimensions=3, order=2, mode="multipole",
                    degree=degree, solver="multigrid", field="auxiliary", auxiliary_width=2*n,
                    localities=1, cells=15*n**3//8, coarse_cells=7*n**3//8, fine_cells=n**3)
    for r in reports:
        if any(r[key] != str(v) for key, v in expected.items()):
            raise ValueError(f"Unmatched solve in {path}: {r}")
        if not (0 <= float(r["residual"]) < 1.e-10 and
                math.isclose(float(r["mass"]), float(r["grid_mass"]), rel_tol=2.e-11)
                and all(0 < float(r[key]) < 1 for key in FIELDS)):
            raise ValueError(f"Invalid diagnostics in {path}: {r}")
        r.update(profile="smooth" if tag else "sharp", geometry=r["case"].removesuffix("_smooth"))
        print(r["case"], n, degree, *(r[key] for key in FIELDS), flush=True)
    return reports


def write_table(path, rows):
    keys = dict.fromkeys(key for row in rows for key in row)
    with path.open("x", newline="") as stream:
        out = csv.DictWriter(stream, keys)
        out.writeheader()
        out.writerows(rows)


def rates(rows):
    previous = {}
    orders = []
    for row in sorted(rows, key=lambda r: int(r["width"])):
        key = row["case"], row["degree"]
        if key in previous:
            old = previous[key]
            factor = int(row["width"]) / int(old["width"])
            pair = dict(case=row["case"], degree=row["degree"], start=old["width"], end=row["width"])
            for field in FIELDS:
                pair[field.split("_")[0]+"_order"] = math.log(float(old[field])/float(row[field]), factor)
            orders.append(pair)
        previous[key] = row
    return orders


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--widths", type=int, nargs="+", default=[16, 32, 64, 128])
    parser.add_argument("--degree", type=int, default=8)
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    results = [row for n in args.widths for problem in CASES for mode in ("multipole", "smooth")
               for row in solve(args.driver.resolve(), args.output, problem, mode, n, args.degree)]
    write_table(args.output / "measurements.csv", results)
    if len(args.widths) > 1:
        write_table(args.output / "orders.csv", rates(results))
