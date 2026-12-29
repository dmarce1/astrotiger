#!/usr/bin/env python3
"""Compare standalone HPX particle evolution and restart against serial KDK.

Pass --launcher with the desired process count and absolute wrapper paths.
Use --localities 3 for an idle multigrid owner or uneven P3M FFT slabs.
Pass --p3m or --treepm for the FFT and short-range particle checks only.
"""

import argparse
import csv
import math
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def run(args, directory, mode, count, options, distributed, restart=None, save=False):
    directory.mkdir()
    # Keep the FFT layout identical for the two 2LPT starts. The reference
    # gathers initial slabs in lattice order and evolves them on one locality.
    command = []
    if distributed or mode == "2lpt":
        command = [*shlex.split(args.launcher), str(args.driver),
                   f"--hpx:localities={args.localities}", "--hpx:ini=hpx.parcel.mpi.enable=1"]
    else:
        command = [str(args.driver)]
    command += ["--hpx:threads=1", "--hpx:use-process-mask", "--run.problem=dark_matter",
                f"--run.mode={mode}", f"--amr.distributed={str(distributed).lower()}",
                "--grid.order=2", "--output.interval=1", f"--checkpoint.interval={int(save)}",
                *options]
    if args.split:
        command.append(f"--gravity.solver={args.split}")
    if restart:
        # Seven is invalid for fresh wave and 2LPT lattices.
        command += [f"--checkpoint.restart={restart}", "--initial.particleCount=7"]
        if mode == "2lpt":
            command += ["--lpt.sigma8=0", "--lpt.seed=99"]
    else:
        command.append(f"--initial.particleCount={count}")
        if mode == "2lpt":
            command += ["--lpt.sigma8=0.78", "--lpt.seed=12345678901"]
    result = subprocess.run(command, cwd=directory, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=180)
    summary = re.search(r"^steps=(\d+) .*", result.stdout, re.MULTILINE)
    if result.returncode or not summary or int(summary[1]) < 2:
        raise RuntimeError(f"{directory.name} failed or did not advance twice\n{result.stdout}")
    if args.split and f"solver={args.split}" not in summary[0].split():
        raise RuntimeError(f"{directory.name} did not use {args.split}\n{result.stdout}")
    if distributed:
        counts = dict(re.findall(r"\b(\w+)=(\d+)\b", result.stdout))
        work = ("remote_particles", "remote_particle_steps", "remote_poisson_cells",
                "gravity_buffers" if args.split else "poisson_cycles")
        if (int(counts.get("localities", 0)) != args.localities or
                any(int(counts.get(key, 0)) <= 0 for key in work) or
                counts.get("distributed_2lpt") != str(int(mode == "2lpt" and not restart))):
            raise RuntimeError(f"{directory.name} missing distributed work\n{result.stdout}")
    return int(summary[1]), summary[0]


# FFTW and hpxfft can sum modes in different orders. Compare every numeric
# field, keeping IDs, masses, solver names and integer counters exact.
def compare_fields(expected, actual, location):
    if expected.keys() != actual.keys():
        raise RuntimeError(f"{location} field mismatch")
    for key, value in expected.items():
        if key in ("id", "mass", "steps", "particles", "solver"):
            equal = value == actual[key]
        else:
            x, y = float(value), float(actual[key])
            equal = math.isfinite(x) and math.isclose(x, y, rel_tol=2e-12, abs_tol=2e-13)
        if not equal:
            raise RuntimeError(f"{location} {key} differs: {value} vs {actual[key]}")


def compare_diagnostics(reference, actual, p3m, location):
    if p3m:
        compare_fields(dict(item.split("=") for item in reference.split()),
                       dict(item.split("=") for item in actual.split()), location)
    elif reference != actual:
        raise RuntimeError(f"{location} diagnostics differ from serial")


def compare(reference, actual, first, last, p3m):
    for cycle in range(first, last + 1):
        name = f"dark_matter.{cycle}.csv"
        if p3m:
            with (reference / name).open(newline="") as left, (actual / name).open(newline="") as right:
                for i, (x, y) in enumerate(zip(csv.DictReader(left), csv.DictReader(right), strict=True)):
                    compare_fields(x, y, f"{actual.name} cycle {cycle} particle {i}")
        elif (actual / name).read_bytes() != (reference / name).read_bytes():
            raise RuntimeError(f"{actual.name} differs from {reference.name} at cycle {cycle}")


def check(args, mode, count, *options):
    with tempfile.TemporaryDirectory(prefix="dark_matter_") as tmp:
        base, full, resumed = (Path(tmp) / f"{mode}_{name}" for name in ("serial", "full", "restart"))
        last, diagnostics = run(args, base, mode, count, options, False, save=mode == "wave")
        _, evolved = run(args, full, mode, count, options, True, save=mode != "wave")
        compare_diagnostics(diagnostics, evolved, args.split, full.name)
        compare(base, full, 0, last, args.split)
        with (full / "dark_matter.0.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != count or any(int(p["id"]) != i for i, p in enumerate(rows)):
            raise RuntimeError(f"{mode} changed particle count or lattice IDs")
        if any(not math.isfinite(float(v)) for row in rows for v in row.values()):
            raise RuntimeError(f"{mode} produced nonfinite initial data")
        if mode == "2lpt" and not any(float(p[key]) for p in rows for key in ("px", "py", "pz")):
            raise RuntimeError("Expected nonzero 2LPT momenta")

        # Cover both a serial checkpoint read by several sites and a
        # distributed writer followed by a distributed reader.
        checkpoint = (base if mode == "wave" else full) / "dark_matter.1.chk.h5"
        _, restarted = run(args, resumed, mode, count, options, True, restart=checkpoint)
        compare_diagnostics(diagnostics, restarted, args.split, resumed.name)
        compare(full, resumed, 1, last, args.split)
        result = f"{args.split} all CSVs within tolerance" if args.split else "all CSVs identical"
        print(f"{mode} sites={args.localities} particles={count} steps={last} {result}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--localities", type=int, default=2)
    group = parser.add_mutually_exclusive_group()
    for solver in ("p3m", "treepm"):
        group.add_argument(f"--{solver}", dest="split", action="store_const", const=solver,
                           help=f"check only {solver} evolution and restart")
    group.add_argument("--lpt", action="store_true", help="include the distributed EB and 2LPT solve")
    args = parser.parse_args()
    args.driver = args.driver.resolve(strict=True)
    if args.localities < 2 or not shlex.split(args.launcher):
        parser.error("supply a launcher and at least two HPX localities")
    if args.split:
        check(args, "sphere", 101, "--grid.cellsPerAxis=16", "--initial.totalMass=1", "--run.finalTime=0.03")
        check(args, "wave", 512, "--grid.cellsPerAxis=16", "--grid.scale.initial=0.5",
              "--grid.scale.hubbleConstant=1", "--initial.totalMass=0.03580986219567645", "--run.finalTime=0.15")
        return
    check(args, "sphere", 101, "--grid.cellsPerAxis=8", "--initial.totalMass=1", "--run.finalTime=0.2")
    check(args, "wave", 512, "--grid.cellsPerAxis=4", "--grid.scale.initial=0.5",
          "--grid.scale.hubbleConstant=1", "--run.finalTime=0.15")
    if args.lpt:
        check(args, "2lpt", 512, "--grid.cellsPerAxis=8", "--run.finalTime=4")


if __name__ == "__main__":
    main()
