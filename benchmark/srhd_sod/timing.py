"""Run the two Sod fluxes sequentially on one pinned CPU and save every timing."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
from statistics import median
import subprocess
import tempfile

SOLVERS = ("hll", "hllc")
WIDTHS = (64, 128, 256)


def run(args):
    affinity = os.sched_getaffinity(0)
    if len(affinity) != 1:
        raise SystemExit("Pin this process to one logical CPU using taskset -c")
    cpu, = affinity
    digests = {}
    fields = ["steps", "wall_s", "advance_s"]
    if args.amr:
        fields.extend(["base", "changes", "mixed_steps", "patches", "cells", "updates",
                       "drift", "transverse"])
    if args.archive:
        args.archive.mkdir(parents=True, exist_ok=True)
        for solver in SOLVERS:
            for width in WIDTHS:
                path = args.archive / f"{solver}_{width}.csv"
                if path.exists():
                    raise FileExistsError(path)
    with tempfile.TemporaryDirectory() as work, args.output.open("x", newline="") as log:
        rows = csv.writer(log, lineterminator="\n")
        rows.writerow(["pair", "cpu", "solver", "width", *fields])
        for pair in range(1, args.pairs + 1):
            results = []
            for solver in (SOLVERS if pair % 2 else reversed(SOLVERS)):
                command = [args.build.resolve() / f"sod_{solver}", "--hpx:threads=1",
                           "--hpx:use-process-mask", "--hpx:print-bind"]
                with subprocess.Popen(command, cwd=work, stdout=subprocess.PIPE, text=True) as task:
                    seen = []
                    for line in task.stdout:
                        print(f"pair={pair} cpu={cpu}", line.rstrip(), flush=True)
                        if not line.startswith(f"{solver} N="):
                            continue
                        for thread in Path(f"/proc/{task.pid}/task").iterdir():
                            try:
                                mask = os.sched_getaffinity(int(thread.name))
                            except ProcessLookupError:
                                continue
                            if mask != affinity:
                                task.terminate()
                                raise RuntimeError(f"Unexpected CPU affinity: {mask}")
                        info = dict(item.split("=") for item in line.split()[1:])
                        if args.amr != ("mixed_steps" in info):
                            raise RuntimeError("Use --amr only with the patch AMR build")
                        width = int(info["N"])
                        seen.append(width)
                        results.append([pair, cpu, solver, width, *(info[key] for key in fields)])
                    if task.wait() or tuple(seen) != WIDTHS:
                        raise RuntimeError(f"Incomplete {solver} run")
                for width in WIDTHS:
                    name = f"{solver}_{width}.csv"
                    data = (Path(work) / name).read_bytes()
                    digest = hashlib.sha256(data).digest()
                    if digests.setdefault(name, digest) != digest:
                        raise RuntimeError(f"Profile changed between trials: {name}")
                    if args.reference and (args.reference / name).read_bytes() != data:
                        raise RuntimeError(f"Profile differs from reference: {name}")
                    if args.archive and pair == 1:
                        with (args.archive / name).open("xb") as profile:
                            profile.write(data)
            rows.writerows(results)
            log.flush()


def read_timings(path):
    with path.open() as log:
        rows = list(csv.DictReader(log))
    if len({r["cpu"] for r in rows}) != 1:
        raise ValueError("Expected timings on exactly one CPU")
    pairs = max(int(r["pair"]) for r in rows)
    keys = [(int(r["pair"]), r["solver"], int(r["width"])) for r in rows]
    expected = [(i, s, n) for i in range(1, pairs + 1) for s in SOLVERS for n in WIDTHS]
    if sorted(keys) != sorted(expected):
        raise ValueError("Incomplete or duplicated timing pairs")
    groups = {(n, s): [] for n in WIDTHS for s in SOLVERS}
    for row in rows:
        width = int(row["width"])
        if "mixed_steps" in row:
            base = int(row["base"])
            if (2 * base != width or not 0 < int(row["mixed_steps"]) <= int(row["steps"])
                    or not base**2 <= int(row["cells"]) <= width**2 or int(row["changes"]) < 1):
                raise ValueError("Expected a changing two-level mesh")
        groups[width, row["solver"]].append(row)
    return groups


def summarize(path):
    groups = read_timings(path)
    for field in ("wall_s", "advance_s"):
        print(field, "median [min, max] in seconds")
        for width in WIDTHS:
            medians = []
            for solver in SOLVERS:
                values = [float(r[field]) for r in groups[width, solver]]
                medians.append(median(values))
                print(f"{width:3d} {solver:4s} {median(values):9.4f} "
                      f"[{min(values):.4f}, {max(values):.4f}]")
            print(f"HLLC vs HLL: {medians[1] / medians[0] - 1:+.2%}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new CSV path, or existing CSV for --summary")
    parser.add_argument("--build", type=Path, help="directory containing sod_hll and sod_hllc")
    parser.add_argument("--pairs", type=int, default=5)
    parser.add_argument("--reference", type=Path, help="require byte-identical profiles to these CSVs")
    parser.add_argument("--archive", type=Path, help="save first-pair profiles in this directory without overwriting")
    parser.add_argument("--amr", action="store_true", help="record patch AMR diagnostics from the solver")
    parser.add_argument("--summary", action="store_true", help="summarize existing rows only")
    args = parser.parse_args()
    if not args.summary:
        if not args.build or args.pairs < 1:
            parser.error("supply --build and a positive number of pairs")
        run(args)
    summarize(args.output)
