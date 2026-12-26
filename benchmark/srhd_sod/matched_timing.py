"""Time both SRHD mesh types serially on one CPU for five rounds."""
import argparse
import csv
from pathlib import Path

from timing import measure, pinned_cpu, summarize


def schedule(pair):
    # Keep the two meshes adjacent. Each case occupies each position once
    # in the first four rounds, then round five repeats round one.
    solvers = ("hll", "hllc") if pair % 2 else ("hllc", "hll")
    meshes = ("uniform", "amr") if (pair - 1) % 4 < 2 else ("amr", "uniform")
    for solver in solvers:
        for mesh in meshes:
            yield mesh, solver
        meshes = meshes[::-1]


def run(build, output, revision):
    cpu = pinned_cpu()
    output.mkdir(parents=True, exist_ok=False)
    fields = ["steps", "wall_s", "advance_s", "drift", "transverse"]
    extra = ["base", "changes", "mixed_steps", "patches", "cells", "updates"]
    digests = {}
    for pair in range(1, 6):
        for position, (mesh, solver) in enumerate(schedule(pair), 1):
            directory = output / mesh
            directory.mkdir(exist_ok=True)
            amr = mesh == "amr"
            columns = fields + extra if amr else fields
            records = measure(build / mesh, solver, amr, cpu, pair, digests, directory)
            path = directory / "timings.csv"
            with path.open("a", newline="") as log:
                rows = csv.writer(log, lineterminator="\n")
                if log.tell() == 0:
                    rows.writerow(["pair", "position", "cpu", "revision", "solver", "width", *columns])
                for r in records:
                    rows.writerow([pair, position, cpu, revision, solver, r["N"], *(r[k] for k in columns)])
    for mesh in ("uniform", "amr"):
        print(mesh)
        summarize(output / mesh / "timings.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="parent of the uniform and amr builds")
    parser.add_argument("output", type=Path, help="new directory for timings and profiles")
    parser.add_argument("--revision", required=True, help="Git revision used for both builds")
    args = parser.parse_args()
    run(args.build, args.output, args.revision)
