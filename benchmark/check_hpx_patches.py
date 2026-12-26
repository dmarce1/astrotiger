#!/usr/bin/env python3
"""Compare full AMR checkpoint datasets with serial patch execution.

(cd build && h5c++ -std=c++17 -O2 ../benchmark/compare_patch_fields.cpp -o compare_patch_fields)
taskset -c 18-21 python3 benchmark/check_hpx_patches.py ./build/astrotiger > checks.csv

Use --launcher 'mpiexec -n 2' for serial vs distributed Euler instead.
The launcher is split into arguments, without a shell. Use absolute paths for
any process-binding wrapper. Use --batch-cycles=1 to gather each cycle. Each invocation runs in its own scratch directory.
"""
import argparse
import csv
import os
import re
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile


def cases():
    def add(name, problem, width, method, stepping, *options, levels=1):
        return name, [
            f"--run.problem={problem}", f"--grid.cellsPerAxis={width}",
            f"--hydro.integrator={method}", f"--amr.levels={levels}",
            "--amr.subcycle=" + ("true" if stepping == "subcycle" else "false"),
            "--run.finalTime=0.00001", "--output.enabled=true", "--output.interval=0",
            "--checkpoint.interval=1", *options,
        ]

    octree = "--amr.layout=octree"
    for method in ("rk", "ader"):
        for step in ("sync", "subcycle"):
            suffix = f"{method}_{step}"
            yield add(f"euler2_{suffix}", "sod", 64, method, step, levels=2)
            yield add(f"euler3_{suffix}", "sedov_3d", 12, method, step, octree)
            for dim, problem, n in ((2, "alfven_wave", 16), (3, "alfven_wave_3d", 8)):
                for cleaning in ("ct", "glm"):
                    yield add(f"mhd{dim}_{cleaning}_{suffix}", problem, n, method, step,
                              f"--hydro.mhdCleaning={cleaning}")
    for method in ("rk", "ader"):
        # Multiple cycles in one action, then a gather, retag and redistribute.
        name, options = add(f"euler2_{method}_regrid", "sod", 32, method, "subcycle", octree)
        yield name, [o for o in options if not o.startswith(("--run.finalTime=", "--checkpoint.interval="))] + [
            "--run.finalTime=0.013", "--checkpoint.interval=4", "--amr.regridInterval=3"]
    yield add("mhd2_vortex_ader_subcycle", "orszag_tang", 16, "ader", "subcycle", octree,
              "--amr.blockSize=2", "--amr.threshold=0.17", "--hydro.mhdCleaning=ct")
    for solver, step in (("hll", "sync"), ("hllc", "subcycle")):
        srhd = ("--run.mode=srhd", f"--hydro.srhdSolver={solver}")
        yield add(f"srhd2_{solver}_rk_{step}", "sod", 32, "rk", step, *srhd)
        yield add(f"srhd3_{solver}_rk_{step}", "sedov_3d", 12, "rk", step, octree, *srhd)
    yield add("helmholtz2_rk_subcycle", "sod", 32, "rk", "subcycle", octree,
              "--hydro.eos=helmholtz")
    yield add("helmholtz3_rk_sync", "sod_3d", 12, "rk", "sync", octree,
              "--hydro.eos=helmholtz")
    for method, step in (("rk", "sync"), ("ader", "subcycle")):
        yield add(f"gravity3_{method}_{step}", "sedov_3d", 12, method, step, octree,
                  "--gravity.selfGravity=true")


def run(command, cwd):
    result = subprocess.run(command, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, errors="replace")
    if result.returncode:
        raise RuntimeError(f"{' '.join(map(str, command))} exited {result.returncode}\n"
                           f"{result.stdout[-2500:]}")
    return result.stdout


def check(args, options, root):
    checkpoints = []
    for parallel in (False, True):
        destination = root / ("candidate" if parallel else "serial")
        destination.mkdir()
        threads = args.threads
        launcher, distributed = [], []
        if parallel and args.launcher:
            launcher = shlex.split(args.launcher)
            threads = args.distributed_threads
            distributed = [f"--hpx:localities={args.localities}", "--hpx:ini=hpx.parcel.mpi.enable=1",
                           "--amr.distributed=true", f"--amr.batchCycles={args.batch_cycles}"]
        output = run([*launcher, args.driver, f"--hpx:threads={threads}", "--hpx:use-process-mask",
                      f"--amr.parallel={str(parallel).lower()}", *distributed, *options], destination)
        if distributed:
            counters = re.search(r"localities=(\d+) halo_bytes=(\d+) halo_buffers=(\d+) "
                                 r"transfer_bytes=(\d+) transfer_buffers=(\d+)", output)
            if (not counters or int(counters[1]) != args.localities
                    or any(int(x) <= 0 for x in counters.groups()[1:])):
                raise RuntimeError(f"Missing distributed patch traffic\n{output[-2500:]}")
        files = {f.name: f for f in destination.glob("*.chk.h5")}
        if not files:
            raise RuntimeError(f"No checkpoints written in {destination.name}\n{output[-2500:]}")
        checkpoints.append(files)

    serial, candidate = checkpoints
    if serial.keys() != candidate.keys():
        raise RuntimeError(f"Different checkpoint cycles {sorted(serial)} vs {sorted(candidate)}")
    for name in sorted(serial):
        result = run([args.compare, serial[name], candidate[name]], root)
        patches, levels, datasets, size = result.strip().split(",")
        if int(patches) < 2 or "+" not in levels:
            raise RuntimeError(f"Expected mixed levels in {name}, got {patches} patches at {levels}")
        yield name, patches, levels, datasets, size


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("driver", type=Path, nargs="?")
    parser.add_argument("--compare", type=Path, help="path to compare_patch_fields next to driver by default")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--batch-cycles", type=int, default=0)
    parser.add_argument("--launcher", help="compare distributed Euler against serial Euler")
    parser.add_argument("--localities", type=int, default=2)
    parser.add_argument("--distributed-threads", type=int, default=1)
    parser.add_argument("--skip-helmholtz", action="store_true")
    parser.add_argument("--list", action="store_true", help="show available cases and solver options")
    parser.add_argument("--case", action="append", help="run a single named case, repeatable")
    args = parser.parse_args()
    matrix = {name: options for name, options in cases()
              if (not args.launcher or name.startswith("euler"))
              and (not args.skip_helmholtz or not name.startswith("helmholtz"))}
    if args.case:
        missing = set(args.case) - matrix.keys()
        if missing:
            parser.error(f"unknown or unavailable cases {sorted(missing)}")
        matrix = {name: matrix[name] for name in args.case}
    if args.list:
        for name, options in matrix.items():
            print(name, *options)
        return 0
    if not args.driver:
        parser.error("provide the astrotiger executable")
    args.driver = args.driver.resolve()
    args.compare = (args.compare or args.driver.with_name("compare_patch_fields")).resolve()
    for executable in (args.driver, args.compare):
        if not executable.is_file() or not os.access(executable, os.X_OK):
            parser.error(f"missing executable {executable}")
    if args.threads < 1 or args.distributed_threads < 1 or args.localities < 2:
        parser.error("expected positive thread counts and at least two distributed localities")

    os.environ.update(APEX_DISABLE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "comparison", "checkpoint", "patches", "levels", "datasets", "bytes"])
    mode = "distributed" if args.launcher else "parallel"
    failed = 0
    for name, options in matrix.items():
        try:
            with tempfile.TemporaryDirectory(prefix="astrotiger-") as directory:
                for row in check(args, options, Path(directory)):
                    writer.writerow([name, mode, *row])
                    sys.stdout.flush()
        except (RuntimeError, ValueError, OSError) as error:
            print(f"{name} failed\n{error}", file=sys.stderr, flush=True)
            failed += 1
    print(f"{len(matrix) - failed}/{len(matrix)} {mode} cases passed", file=sys.stderr)
    return int(failed != 0)


if __name__ == "__main__":
    sys.exit(main())
