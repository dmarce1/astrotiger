#!/usr/bin/env python3
"""Check one and two HPX sites against serial CPU FLD, optionally with CUDA."""

import argparse
import csv
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def run(command, options, groups, distributed, cuda=False, probe=False):
    env = dict(os.environ, APEX_DISABLE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               OCTOII_CUDA="1" if cuda else "0")
    if not cuda:
        env["CUDA_VISIBLE_DEVICES"] = ""
    with tempfile.TemporaryDirectory() as directory:
        args = [*command, "--hpx:use-process-mask", "--run.problem=fld", "--grid.cellsPerAxis=8",
                "--output.enabled=true", *options]
        if distributed:
            args.extend(["--amr.distributed=true", "--amr.batchCycles=1"])
        result = subprocess.run(args, cwd=directory, env=env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if result.returncode:
            if probe and "OCTOII_CUDA=1 requires an accessible CUDA device" in result.stdout:
                print("Skipping FLD CUDA comparisons, no accessible device")
                raise SystemExit(77)
            raise RuntimeError(result.stdout)
        report = dict(re.findall(r"(\w+)=([^\s]+)", result.stdout))
        if cuda and report.get("fld_backend") != "cuda":
            raise AssertionError(f"Missing FLD CUDA backend confirmation\n{result.stdout}")
        if not (int(report["radiation_groups"]) == groups and int(report["mg_cycles"]) > 0 and
                0 <= float(report["residual"]) <= 1.e-11 and
                0 <= float(report["energy_error"]) <= 1.e-10):
            raise AssertionError(result.stdout)
        if distributed and (int(report["localities"]) != 2 or "layout_changes" not in report or
                            any(int(report[key]) <= 0 for key in ("halo_bytes", "halo_buffers",
                                                                 "transfer_bytes", "transfer_buffers"))):
            raise AssertionError(result.stdout)
        cells = {}
        with (Path(directory) / "radiation_fld.csv").open() as file:
            for row in csv.DictReader(file):
                pos = tuple(float(row[d]) for d in "xyz")
                key = (*pos, int(row.get("level", 0)), float(row.get("dx", .125)))
                bands = tuple(float(row[f"E_g{g}"]) for g in range(groups))
                state = (*bands, float(row["gas_energy"]))
                if (key in cells or not all(math.isfinite(e) and e >= 0 for e in state)
                        or not math.isclose(sum(bands), float(row["E"]), rel_tol=1.e-14)):
                    raise AssertionError(row)
                cells[key] = state
        if not math.isclose(math.fsum(k[-1] ** 3 for k in cells), 1., rel_tol=1.e-13):
            raise AssertionError("Incorrect leaf volume")
        return report, cells


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True, type=shlex.split)
    parser.add_argument("--cuda", action="store_true",
                        help="compare both one and two CUDA sites to the serial CPU")
    args = parser.parse_args()
    driver = args.driver.absolute()
    local = [driver, "--hpx:threads=1"]
    if any(Path(word).name == "hpxrun.py" for word in args.launcher):
        remote = [*args.launcher, "-l", "2", "-t", "1", "--", driver]
    else:
        remote = [*args.launcher, driver, "--hpx:localities=2", "--hpx:threads=1",
                  "--hpx:ini=hpx.parcel.mpi.enable=1"]
    tree = ["--amr.layout=octree", "--amr.blockSize=2", "--amr.levels=1", "--amr.threshold=.15"]
    bands = ["--radiation.groupEdges=2,5", "--radiation.absorption=1,10,40",
             "--radiation.scattering=30,3,0", "--radiation.clightRsla=2"]
    coarsen = [*tree, "--run.finalTime=.16", "--amr.regridInterval=1",
               "--radiation.absorption=0", "--radiation.scattering=0"]
    cases = [
        ("uniform", 1, []),
        ("coarsen", 1, coarsen),
        ("mixed", 3, [*tree, *bands, "--run.finalTime=.1"]),
        ("patch", 3, [*bands, "--amr.levels=1", "--amr.ratio=3", "--amr.threshold=.15",
                      "--run.finalTime=.04"]),
    ]
    targets = [(remote, True)]
    if args.cuda:
        targets.insert(0, (local, False))
        cases.extend([("uniform_groups", 3, bands),
                      ("coarsen_groups", 3, [*coarsen, "--radiation.groupEdges=2,5"])])
    for name, groups, options in cases:
        a, reference = run(local, options, groups, False)
        for command, distributed in targets:
            b, actual = run(command, options, groups, distributed, args.cuda,
                            probe=args.cuda and name == "uniform" and not distributed)
            if (reference.keys() != actual.keys() or a["steps"] != b["steps"] or
                    a.get("layout_changes", "0") != b.get("layout_changes", "0") or
                    (name.startswith("coarsen") and int(b["layout_changes"]) == 0) or
                    (name == "mixed" and {k[3] for k in actual} != {0, 1}) or
                    (name == "patch" and int(b["finest_level"]) != 1)):
                raise AssertionError((name, a, b))
            worst = 0.
            for key, expected in reference.items():
                for x, y in zip(expected, actual[key]):
                    if not math.isclose(x, y, rel_tol=5.e-10, abs_tol=1.e-16):
                        raise AssertionError((name, key, expected, actual[key]))
                    worst = max(worst, abs(x - y))
            print(name, "sites", 2 if distributed else 1, len(actual),
                  "cells, max absolute difference", worst)


if __name__ == "__main__":
    main()
