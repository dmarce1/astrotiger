#!/usr/bin/env python3
"""Compare all FLD leaf energies and mesh coordinates on one and two HPX sites."""

import argparse
import csv
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def run(command, options, groups, distributed):
    env = dict(os.environ, APEX_DISABLE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               ASTROTIGER_CUDA="0", CUDA_VISIBLE_DEVICES="")
    with tempfile.TemporaryDirectory() as directory:
        args = [*command, "--hpx:use-process-mask", "--run.problem=fld", "--grid.cellsPerAxis=8",
                "--output.enabled=true", *options]
        if distributed:
            args.extend(["--amr.distributed=true", "--amr.batchCycles=1"])
        result = subprocess.run(args, cwd=directory, env=env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(result.stdout)
        report = dict(re.findall(r"(\w+)=([^\s]+)", result.stdout))
        if not (int(report["radiation_groups"]) == groups and int(report["mg_cycles"]) > 0 and
                0 <= float(report["residual"]) <= 1.e-11 and
                0 <= float(report["energy_error"]) <= 1.e-10):
            raise AssertionError(result.stdout)
        if distributed and (int(report["localities"]) != 2 or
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
    cases = [
        ("uniform", 1, []),
        ("coarsen", 1, [*tree, "--run.finalTime=.16", "--amr.regridInterval=1",
                        "--radiation.absorption=0", "--radiation.scattering=0"]),
        ("mixed", 3, [*tree, *bands, "--run.finalTime=.1"]),
        ("patch", 3, [*bands, "--amr.levels=1", "--amr.ratio=3", "--amr.threshold=.15",
                      "--run.finalTime=.04"]),
    ]
    for name, groups, options in cases:
        a, reference = run(local, options, groups, False)
        b, actual = run(remote, options, groups, True)
        if (reference.keys() != actual.keys() or a["steps"] != b["steps"] or
                a.get("layout_changes", "0") != b["layout_changes"] or
                (name == "coarsen" and int(b["layout_changes"]) == 0) or
                (name == "mixed" and {k[3] for k in actual} != {0, 1}) or
                (name == "patch" and int(b["finest_level"]) != 1)):
            raise AssertionError((name, a, b))
        worst = 0.
        for key, expected in reference.items():
            for x, y in zip(expected, actual[key]):
                if not math.isclose(x, y, rel_tol=5.e-10, abs_tol=1.e-16):
                    raise AssertionError((name, key, expected, actual[key]))
                worst = max(worst, abs(x - y))
        print(name, len(actual), "cells, max absolute difference", worst)


if __name__ == "__main__":
    main()
