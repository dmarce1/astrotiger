#!/usr/bin/env python3
"""Exercise mixed P3M or TreePM projection, restart, remap and periodic owner changes."""

import argparse
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True

import check_hpx_patches as patches
from check_dark_matter_distributed import compare_fields


def run(args, directory, case, options, distributed):
    directory.mkdir()
    output = patches.run([*patches.command(args, distributed), *options], directory)
    if f"solver={args.solver}" not in output.split():
        raise RuntimeError(f"Missing mixed {args.solver} solver in {case}\n{output}")
    lines = patches.diagnostics(output)
    fields = dict(re.findall(r"(\w+)=([^\s]+)", " ".join(lines)))
    expected = next(o.split("=")[1] for o in options if o.startswith("--initial.particleCount="))
    if fields.get("particles") != expected or int(fields["steps"]) < 1:
        raise RuntimeError(f"Missing particles or steps in {case}\n{output}")
    delta = float(fields["total_energy_change"])
    scale = max(1., abs(float(fields["energy"])), abs(float(fields["particle_kinetic"])))
    if not math.isfinite(delta) or abs(delta) > 1.e-10 * scale:
        raise RuntimeError(f"Energy change in {case}: {delta}")
    if case == "gravity3_dm_cosmology" and not any(o.startswith("--checkpoint.restart=") for o in options):
        if f"distributed_2lpt={int(distributed)}" not in output.split() or fields["finest_level"] != "1":
            raise RuntimeError(f"Expected a perturbed 2LPT start on a refined mesh\n{output}")
    if distributed:
        idle = case == "gravity3_dm_idle"
        counters = patches.traffic(output, args.localities, case, single_patch=idle)
        patches.gas_residency(case, output, any(o.startswith("--checkpoint.restart=") for o in options))
        cells = counters["poisson_cells"]
        if os.environ.get("OCTOII_CUDA") == "1" and not 0 < counters.get("gpu_poisson_cells", 0) <= cells:
            raise RuntimeError(f"Missing CUDA mesh work in {case}: {counters}")
        if not (0 < counters["remote_poisson_cells"] < cells and counters["poisson_cycles"] == 0
                and 0 < counters["poisson_bytes"] <= counters["gravity_bytes"]
                and 0 < counters["poisson_buffers"] <= counters["gravity_buffers"]):
            raise RuntimeError(f"Missing distributed FFT work in {case}: {counters}")
        # Two fields at each endpoint, including on owners with no gas or particles.
        if idle and cells != 4 * 4**3:
            raise RuntimeError(f"Expected four 4^3 transforms: {counters}")
    files = {p.name: p for p in directory.glob("*.chk.h5")}
    if not files:
        raise RuntimeError(f"No checkpoint for {case}")
    return fields, files


def check(args, case, options, root):
    options = [*options, f"--gravity.solver={args.solver}"]
    migrate = "_migrate_" in case
    if migrate:
        seed = root / "seed"
        _, options = patches.restart_options(args, seed, options, True)
        # Same attributes and grid, with just two particle rows changed.
        original = next(seed.glob("sedov_3d_*.chk.h5"))
        for mode in ([], ["--fft-roundoff"]):
            bad = subprocess.run([args.compare, *mode, original, seed / "migration.chk.h5"],
                                 cwd=root, text=True, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, timeout=30)
            if bad.returncode != 1 or "Mismatch in particles" not in bad.stdout:
                raise RuntimeError(f"Missed a changed particle dataset: {bad.stdout}")

    def compare(tag, flags):
        serial, reference = run(args, root / f"{tag}_serial", case, flags, False)
        parallel, actual = run(args, root / f"{tag}_distributed", case, flags, True)
        # Layout, stepping and dispatch are categorical. FFT rounding is
        # allowed for physical diagnostics and floating checkpoint fields.
        for key in ("layout", "stepping", "gravity"):
            if serial.pop(key) != parallel.pop(key):
                raise RuntimeError(f"{case}: different {key}")
        compare_fields(serial, parallel, case)
        if reference.keys() != actual.keys():
            raise RuntimeError(f"{case}: different checkpoint cycles")
        for name in reference:
            patches.run([args.compare, "--fft-roundoff", reference[name], actual[name]], root)
        print(f"{case} {tag} sites={args.localities} checkpoints={len(actual)} "
              f"energy_change={parallel['total_energy_change']}", flush=True)
        return max(actual.values(), key=lambda p: int(p.name.split(".")[-3]))

    last = compare("migration" if migrate else "fresh", options)
    if migrate:
        return
    # Restart both solvers from the distributed writer. The restart
    # must reconstruct both fields before the first drift.
    flags = [o for o in options if not o.startswith("--run.finalTime=")]
    flags += [f"--checkpoint.restart={last}", "--run.finalTime=2e-5"]
    compare("restart", flags)
    if case == "gravity3_dm_idle":
        other = "p3m" if args.solver == "treepm" else "fft"
        wrong = [f"--gravity.solver={other}" if o.startswith("--gravity.solver=") else o for o in flags]
        rejected = subprocess.run([*patches.command(args, False), *wrong], cwd=root,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60)
        if rejected.returncode != 1 or "Incompatible gravity_solver" not in rejected.stdout:
            raise RuntimeError(f"Solver mismatch was not rejected\n{rejected.stdout}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("driver", type=Path)
    parser.add_argument("--compare", type=Path, required=True)
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--localities", type=int, default=2)
    parser.add_argument("--batch-cycles", type=int, default=8)
    parser.add_argument("--lpt", action="store_true", help="also test distributed 2LPT generation")
    parser.add_argument("--treepm", dest="solver", action="store_const", const="treepm", default="p3m")
    parser.set_defaults(threads=1, distributed_threads=1)
    args = parser.parse_args()
    args.driver = args.driver.resolve(strict=True)
    args.compare = args.compare.resolve(strict=True)
    matrix = dict(patches.cases())
    for case in ("gravity3_dm_idle", "gravity3_dm_rk_sync", "gravity3_dm_ader_subcycle",
                 "gravity3_dm_migrate_subcycle"):
        with tempfile.TemporaryDirectory(prefix="mixed_p3m_") as tmp:
            check(args, case, matrix[case], Path(tmp))
    if args.lpt:
        with tempfile.TemporaryDirectory(prefix="mixed_lpt_") as tmp:
            check(args, "gravity3_dm_cosmology", [
                "--run.problem=cosmology_3d", "--grid.scale.initial=.02", "--grid.boxLength=100",
                "--grid.cellsPerAxis=8", "--amr.levels=1", "--amr.blockSize=4", "--amr.layout=octree",
                "--amr.threshold=.001", "--amr.subcycle=true", "--amr.regridInterval=1",
                "--initial.particleCount=512", "--lpt.seed=12345678901", "--lpt.sigma8=.78",
                "--run.finalTime=1e-5", "--output.enabled=true", "--output.interval=0",
                "--checkpoint.interval=1"], Path(tmp))


if __name__ == "__main__":
    main()
