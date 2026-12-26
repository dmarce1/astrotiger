"""Sedov coverage and exact restart experiments on the 3D patch solver."""
from concurrent.futures import ThreadPoolExecutor
import csv
import os
from itertools import product
from math import pi, prod, sqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

exe, compare, radial = (Path(arg).resolve() for arg in sys.argv[1:])


def run(path, options, interval=1, cpu=None):
    path.mkdir()
    prefix = [] if cpu is None else ["taskset", "-c", str(cpu)]
    result = subprocess.run([*prefix, exe, "--hpx:use-process-mask", "--hpx:threads=1",
                             "--run.problem=sedov_3d",
                             f"--checkpoint.interval={interval}", "--output.interval=0", *options],
                            cwd=path, text=True, stdout=subprocess.PIPE, check=True)
    print(result.stdout, end="")
    fields = dict(s.split("=", 1) for s in result.stdout.split() if "=" in s)
    assert abs(float(fields["mass"]) - 1) < 1e-10
    assert abs(float(fields["energy"]) - 1.00015) < 1e-10
    return fields


def checkpoint(directory, cycle):
    return directory / f"sedov_3d.{cycle}.chk.h5"


def inspect(cycle, *directories):
    files = [checkpoint(directory, cycle) for directory in directories]
    output = subprocess.check_output([compare, *files], text=True)
    return [list(map(int, row)) for row in csv.reader(output.splitlines())]


def write(name, rows):
    with open(name + ".csv", "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


with TemporaryDirectory(dir=".") as scratch:
    root = Path(scratch).resolve()
    runs, leaves, restarts = [], [], []
    for layout, levels in product(("patch", "octree"), (1, 2)):
        group = []
        for method in ("rk", "ader"):
            directory = root / f"{layout}_{levels}_{method}"
            args = ["--amr.subcycle=true", f"--amr.layout={layout}", f"--hydro.integrator={method}",
                    "--grid.cellsPerAxis=20", f"--amr.levels={levels}",
                    "--run.finalTime=" + ("1e-5" if levels == 1 else "2e-6")]
            stats = run(directory, args)
            assert int(stats["steps"]) == 1
            boxes = inspect(1, directory)
            counts = [sum(prod(row[i+3] - row[i] for i in (1, 2, 3))
                          for row in boxes if row[0] == lev) for lev in range(3)]
            assert sum(n / 8**lev for lev, n in enumerate(counts)) == 20**3
            assert len(boxes) == int(stats["patches"]) and sum(counts) == int(stats["cells"])
            base = next(i for i, n in enumerate(counts) if n)
            assert sum(n * 2**i for i, n in enumerate(counts)) == int(stats["cell_updates"]) * 2**base
            if method == "rk":
                group = boxes
                for row in boxes:
                    leaves.append(dict(layout=layout, levels=levels,
                                       **dict(zip(("level", "x0", "y0", "z0", "x1", "y1", "z1"), row))))
            else:
                assert group == boxes
            runs.append(dict(layout=layout, levels=levels, integrator=method,
                             level0=counts[0], level1=counts[1], level2=counts[2],
                             **{k: stats[k] for k in ("final_time", "patches", "cells", "fine_steps",
                                                       "cell_updates", "mass", "energy")}))
    for layout, method, width, end, rotate in (("patch", "rk", 20, "0.00014", False),
                                                ("octree", "ader", 12, "0.0005", True)):
        args = ["--amr.subcycle=true", f"--amr.layout={layout}", f"--hydro.integrator={method}",
                f"--grid.cellsPerAxis={width}", "--amr.levels=1", "--amr.regridInterval=1",
                f"--run.finalTime={end}"]
        if rotate:
            args += ["--grid.omega.x=1", "--grid.omega.y=-2", "--grid.omega.z=2"]
        full, replay = root / (layout + "_full"), root / (layout + "_resume")
        stats = run(full, args)
        cycle = int(stats["steps"])
        assert cycle > 1
        resumed = run(replay, [*args, f"--checkpoint.restart={checkpoint(full, 1)}"])
        assert cycle == int(resumed["steps"])
        for step in range(2, cycle + 1):
            boxes = inspect(step, full, replay)
            restarts.append(dict(layout=layout, integrator=method, width=width, rotating=rotate,
                                 end=end, cycle=step, patches=len(boxes), arrays_equal=7))
    write("amr", runs)
    write("leaves", leaves)
    write("restart", restarts)

    # Both meshes rotate through pi/2 in the same physical interval.
    # The optional list gives each simultaneous run one reserved CPU.
    cpus = os.environ.get("ROTATION_CPUS", "").split()
    if cpus and (len(set(cpus)) != 4 or not set(map(int, cpus)) <= os.sched_getaffinity(0)):
        raise ValueError("ROTATION_CPUS requires four distinct CPUs within the allocation")
    end = 0.01

    def quarter_turn(case):
        levels, spin = case
        path = root / f"rotation_{levels}_{spin}"
        omega = spin * 50 * pi / sqrt(3)
        options = ["--grid.cellsPerAxis=16", "--hydro.integrator=rk", f"--run.finalTime={end}",
                   "--amr.layout=octree", f"--amr.levels={levels}", "--amr.blockSize=4",
                   "--amr.subcycle=false", *(f"--grid.omega.{axis}={omega}" for axis in "xyz")]
        cpu = cpus[2 * (levels - 1) + spin] if cpus else None
        stats = run(path, options, interval=1000, cpu=cpu)
        assert float(stats["final_time"]) == end and int(stats["finest_level"]) == levels
        row = dict(levels=levels, spin=spin, omega_component=omega, **{k: stats[k] for k in
                   ("final_time", "steps", "layout_changes", "patches", "cells", "mass", "energy")})
        return row, checkpoint(path, stats["steps"])

    profiles = []
    with ThreadPoolExecutor(max_workers=len(cpus) or 1) as pool:
        results = list(pool.map(quarter_turn, product((1, 2), (0, 1))))
    for levels in (1, 2):
        files = [path for row, path in results if row["levels"] == levels]
        for count in (32768, 262144):
            result = subprocess.check_output([radial, *files, str(count)], text=True)
            profiles.extend(dict(levels=levels, time=end, directions=count, **row)
                            for row in csv.DictReader(result.splitlines()))
    write("rotation", [row for row, path in results])
    write("radial", profiles)
