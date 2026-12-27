"""Run the four Sedov pairs or reduce existing snapshots with the paper's probes."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1] / "paper"
LEVELS = (1, 2, 3, 4)
# Use the same rounded components as the original runs.
OMEGA = math.pi / (0.02 * math.sqrt(3))
GRIDS = ("fixed", "rotating")


def simulate(executable, folder, levels, grid):
    folder.mkdir(parents=True)
    omega = OMEGA if grid == "rotating" else 0
    interval = {1: 10, 4: 80}.get(levels, 40)
    args = [
        str(executable), "--hpx:threads=1", "--hpx:use-process-mask",
        "--run.problem=sedov_3d", "--run.finalTime=0.01", "--grid.cellsPerAxis=16",
        "--amr.layout=octree", f"--amr.levels={levels}", "--amr.blockSize=4",
        "--amr.threshold=0.08", "--amr.regridInterval=4", "--amr.subcycle=false",
        "--hydro.integrator=rk",
        *(f"--grid.omega.{axis}={omega}" for axis in "xyz"),
        "--output.interval=0", f"--checkpoint.interval={interval}",
    ]
    print(f"Running {folder}", flush=True)
    (folder / "command.txt").write_text(shlex.join(args) + "\n")
    with (folder / "solver.log").open("w") as log:
        subprocess.run(args, cwd=folder, stdout=log, check=True,
                       env=dict(os.environ, APEX_DISABLE="1", HPX_USE_GUARD_PAGES="0",
                                OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"))


def inspect(probe, folder, levels, grid):
    fields = dict(s.split("=", 1) for s in (folder / "solver.log").read_text().split() if "=" in s)
    expected = dict(problem="sedov_3d", width="16", order="3", integrator="rk",
                    layout="octree", stepping="synchronized", finest_level=str(levels))
    if any(fields.get(key) != value for key, value in expected.items()):
        raise ValueError(f"Unexpected solver settings in {folder}")
    if (float(fields["final_time"]) != 0.01 or fields["steps"] != fields["fine_steps"]
            or not math.isclose(float(fields["mass"]), 1, rel_tol=1e-10)
            or not math.isclose(float(fields["energy"]), 1.00015, rel_tol=1e-10)):
        raise ValueError(f"Incomplete or nonconservative run in {folder}")

    path = folder / f"sedov_3d.{fields['steps']}.chk.h5"
    boxes = subprocess.check_output([probe, path], text=True)
    counts = [0] * (max(LEVELS) + 1)
    for row in csv.reader(boxes.splitlines()):
        level, x, y, z, i, j, k = map(int, row)
        if not 0 <= level <= levels or (i - x, j - y, k - z) != (4, 4, 4):
            raise ValueError(f"Unexpected leaf in {path}")
        counts[level] += 1
    if (not counts[levels] or sum(counts) != int(fields["patches"])
            or sum(counts) * 64 != int(fields["cells"])
            or sum(n / 8**level for level, n in enumerate(counts)) != 64):
        raise ValueError(f"Inconsistent mesh in {path}")
    keys = ("final_time", "steps", "layout_changes", "patches", "cells", "cell_updates",
            "mass", "energy")
    stats = dict(levels=levels, grid=grid, omega_component=OMEGA if grid == "rotating" else 0)
    stats.update((k, fields[k]) for k in keys)
    stats.update((f"blocks_L{level}", n) for level, n in enumerate(counts))
    return path, stats


def profile(radial, paths, count):
    text = subprocess.check_output([radial, *paths, str(count)], text=True)
    rows = list(csv.DictReader(text.splitlines()))
    if [float(r["radius"]) for r in rows] != [i / 400 for i in range(1, 201)]:
        raise ValueError("Unexpected radius samples")
    for row in rows:
        fixed, rotating = float(row["rho_fixed"]), float(row["rho_rotating"])
        diff = float(row["rotating_minus_fixed"])
        if not (fixed > 0 and rotating > 0 and abs(rotating - fixed - diff) < 5e-15):
            raise ValueError(f"Invalid density sample {row}")
    return rows


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def archived(name, first, rows_per_level):
    if first == 1:
        return []
    with (HERE / name).open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if int(r["levels"]) < first]
    if [int(r["levels"]) for r in rows] != [
        level for level in range(1, first) for _ in range(rows_per_level)
    ]:
        raise ValueError(f"Incomplete archived rows in {name}")
    return rows


def reduce_pairs(work, output, tools, levels_to_run):
    for name in ("checkpoint_check", "radial"):
        subprocess.run(["h5c++", "-O3", "-std=c++20", PAPER / f"{name}.cpp", "-o", name],
                       cwd=tools, check=True)
    first = levels_to_run[0]
    runs = archived("runs.csv", first, len(GRIDS))
    profiles = archived("profiles.csv", first, 200)
    for levels in levels_to_run:
        paths = []
        for grid in GRIDS:
            path, stats = inspect(tools / "checkpoint_check", work / f"level{levels}" / grid,
                                  levels, grid)
            paths.append(path)
            runs.append(stats)
        coarse = profile(tools / "radial", paths, 32768)
        fine = profile(tools / "radial", paths, 262144)
        change = max(abs(float(a["rotating_minus_fixed"]) - float(b["rotating_minus_fixed"]))
                     for a, b in zip(coarse, fine))
        print(f"Level {levels} maximum change in density difference with angular sampling {change:.8g}")
        profiles.extend(dict(levels=levels, **row) for row in fine)
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "runs.csv", runs)
    write_csv(output / "profiles.csv", profiles)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="Raw run directory with level1 through level4")
    parser.add_argument("output", type=Path, help="Directory for the reduced CSV files")
    parser.add_argument("--solver", type=Path, help="Run the selected pairs in fresh directories first")
    parser.add_argument("--from-level", type=int, choices=LEVELS, default=1,
                        help="Reuse the bundled CSVs below this level (default: recompute all)")
    args = parser.parse_args()
    levels_to_run = [level for level in LEVELS if level >= args.from_level]
    if args.solver:
        for levels in levels_to_run:
            for grid in GRIDS:
                simulate(args.solver.resolve(), args.work / f"level{levels}" / grid, levels, grid)
    with TemporaryDirectory() as temp:
        reduce_pairs(args.work.resolve(), args.output, Path(temp), levels_to_run)


if __name__ == "__main__":
    main()
