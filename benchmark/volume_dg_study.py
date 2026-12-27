#!/usr/bin/env python3
"""Reproduce the matched Cartesian radiation runs with P2 DG and SSPRK3.

    python3 benchmark/volume_dg_study.py run build/astrotiger dg
    python3 benchmark/volume_dg_study.py run build/astrotiger dg --beams 32 --select '^crossing_beams_3d_m1$'
    python3 benchmark/volume_dg_study.py run build/astrotiger dg --sphere-only --sphere 32 48 64
    python3 benchmark/volume_dg_study.py measure dg measured --exe build/astrotiger
    python3 benchmark/volume_dg_study.py measure dg extended --sphere-only --exe build/astrotiger --pack-movies
    python3 benchmark/volume_dg_study.py measure dg dg --trust-records --beams 8 16 32 --sphere 4 8 16

Run uses Python 3.6+ and the standard library, with one solver at a time inside
the inherited process mask. Measurement uses the volume study dependencies.
The default study keeps the original matched widths. Use --sphere-only to
include the 32, 48 and 64 extension. Measurement skips incomplete triples
unless --require-complete is set.
"""
import argparse
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time

from volume_convergence import plans


BEAMS = "crossing_beams"
SPHERE = "emitting_sphere"
FINE = (32, 48, 64)
# At the three fine widths, 5N/16 steps span 1/12 in physical time.
MOVIES = {(BEAMS, 64): 96, (SPHERE, 24): 8, **{(SPHERE, n): 5*n//16 for n in FINE}}


def sha256(exe):
    digest = hashlib.sha256()
    with exe.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def selection(args):
    wanted = {BEAMS: args.beams, SPHERE: args.sphere}
    for family, name, widths, end, metric, reference in plans():
        case = name.rsplit("_3d_m", 1)[0]
        if case not in wanted or (args.sphere_only and case != SPHERE):
            continue
        if case == SPHERE and (args.sphere_only or args.sphere is not None):
            widths = (*widths, *FINE)
        selected = widths if wanted[case] is None else sorted(set(wanted[case]))
        if not set(selected).issubset(widths):
            raise ValueError(f"For {case} choose from {widths}")
        yield case, name, selected, end, metric, reference


def run(args):
    if args.threads < 1 or args.threads > len(os.sched_getaffinity(0)):
        raise ValueError("Choose a thread count within the assigned CPU mask")
    if args.interval is not None and args.interval < 0:
        raise ValueError("Output interval must be nonnegative")
    exe = args.exe.resolve(strict=True)
    digest = sha256(exe)
    jobs = [(case, name, n, end) for case, name, widths, end, _, _ in selection(args)
            if re.search(args.select, name) for n in widths]
    if not jobs:
        raise ValueError("No matching runs")
    for case, name, n, end in jobs:
        interval = MOVIES.get((case, n), 0) if args.interval is None else args.interval
        flags = [f"--hpx:threads={args.threads}", "--hpx:use-process-mask", "--checkpoint.interval=0",
                 f"--run.problem={name}", f"--grid.cellsPerAxis={n}", "--grid.order=3",
                 f"--run.finalTime={end}", "--output.enabled=true", f"--output.interval={interval}"]
        directory = args.root / name / str(n)
        directory.mkdir(parents=True, exist_ok=True)
        record = directory / "success.json"
        data = dict(sha256=digest, flags=flags)
        output = directory / (name + ".csv")
        with (directory / "run.log").open("a") as log:
            fcntl.flock(log, fcntl.LOCK_EX | fcntl.LOCK_NB)
            if record.exists():
                if json.loads(record.read_text()) != data or not output.is_file():
                    raise ValueError(f"Changed configuration or missing final volume in {directory}")
                print(name, n, "reusing completed run", flush=True)
                continue
            log.truncate(0)
            start = time.monotonic()
            result = subprocess.run([str(exe)] + flags, stdout=log, stderr=subprocess.STDOUT,
                                    cwd=str(directory), env=dict(os.environ, APEX_DISABLE="1",
                                                                 OMP_NUM_THREADS="1"))
            print(name, n, result.returncode, f"{time.monotonic()-start:.2f}s", flush=True)
            if (result.returncode or not output.is_file() or
                    "space=P2 time_scheme=SSPRK3 modes=10" not in Path(log.name).read_text()):
                raise SystemExit(f"Failed run, see {log.name}")
            tmp = directory / "success.tmp"
            tmp.write_text(json.dumps(data))
            tmp.replace(record)


def measurements(args):
    from volume_results import measure, scalar

    digest = sha256(args.exe) if args.exe else None
    selected = list(selection(args))
    complete = {BEAMS: [], SPHERE: []}
    for case, _, widths, _, _, _ in selected:
        if complete[case]:
            continue
        for n in widths:
            if all((args.root / f"{case}_3d_m{k}" / str(n) / "success.json").is_file()
                   for k in (1, 2, 3)):
                complete[case].append(n)
            else:
                if args.require_complete:
                    raise ValueError(f"Missing M1/M2/M3 runs for {case} N={n}")
                print(f"Skipping incomplete {case} N={n}")
        if not complete[case]:
            raise ValueError(f"No complete M1/M2/M3 grids for {case}")
    for case, name, _, end, metric, reference in selected:
        prev = None
        for n in complete[case]:
            directory = args.root / name / str(n)
            record = json.loads((directory / "success.json").read_text())
            log = (directory / "run.log").read_text()
            flags = dict(s.split("=", 1) for s in record["flags"] if "=" in s)
            if (flags.get("--grid.order") != "3" or flags.get("--run.problem") != name
                    or flags.get("--run.mode") or not re.fullmatch("[0-9a-f]{64}", record["sha256"])
                    or (digest and record["sha256"] != digest)
                    or scalar(log, "order") != 3 or scalar(log, "c_over_chat") != 1
                    or "space=P2 time_scheme=SSPRK3 modes=10" not in log):
                raise ValueError(f"Unexpected P2 configuration in {directory}")
            error, sha = measure(directory, name, n, end, metric)
            rate = ""
            if prev and min(prev[1], error) > 0:
                rate = f"{math.log(prev[1]/error)/math.log(n/prev[0]):.8g}"
            yield ("radiation", name, n, end, metric, reference, f"{error:.12g}", rate, sha)
            prev = n, error


def write_lines(lines, path):
    """Sample the same steady reference as the volume errors at actual cell centers."""
    import numpy as np
    from volume_radiation_reference import _sphere

    with path.open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(["width", "line", "x", "y", "z", "r", "transport", "M1", "M2", "M3"])
        for n, profiles in lines.items():
            x = (np.arange(n//2)+.5)*4/n
            for line, group in profiles.items():
                y = x if line == "diagonal" else np.full_like(x, 2/n)
                r = np.sqrt(x*x + 2*y*y)
                exact = _sphere(r, 8.)[0]
                for i in range(len(x)):
                    table.writerow([n, line, x[i], y[i], y[i], r[i], exact[i],
                                    *(group[k][i] for k in ("M1", "M2", "M3"))])


def analyze(args):
    from tempfile import TemporaryDirectory
    from volume_refinement import compare

    args.out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=str(args.out)) as work:
        results = Path(work) / "results.csv"
        with results.open("w", newline="") as stream:
            table = csv.writer(stream, lineterminator="\n")
            table.writerow(["family", "problem", "width", "time", "metric", "reference",
                            "error", "rate", "executable_sha256"])
            table.writerows(measurements(args))
        cuts = {}
        lines = {}
        cases = (SPHERE,) if args.sphere_only else (BEAMS, SPHERE)
        rows = list(compare(args.root, results, cuts, cases=cases, sphere_lines=lines))
        sphere_profiles = Path(work) / "sphere_lines.csv"
        write_lines(lines, sphere_profiles)
        profiles = Path(work) / "beam_profiles.csv"
        with profiles.open("w", newline="") as stream:
            table = csv.writer(stream, lineterminator="\n")
            table.writerow(["width", "x", "M1", "M2", "M3"])
            for n, group in cuts.items():
                for i in range(n):
                    table.writerow([n, (i + .5)/n, *(group[k][i] for k in ("M1", "M2", "M3"))])
        refinement = Path(work) / "refinement.csv"
        with refinement.open("w", newline="") as stream:
            table = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            table.writeheader()
            table.writerows(rows)
        if args.pack_movies:
            from volume_dg_movies import pack
            for (case, n), _ in MOVIES.items():
                if any(r["problem"] == case and r["width"] == n for r in rows):
                    pack(args.root, args.out, case + "_3d", n)
        for path in (results, refinement, sphere_profiles):
            path.replace(args.out / path.name)
        if cuts:
            profiles.replace(args.out / profiles.name)
        print(f"Saved {len(rows)} matched triples in {args.out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command")
    launch = commands.add_parser("run", help="Launch selected jobs or reuse identical successful runs")
    launch.add_argument("exe", type=Path)
    launch.add_argument("root", type=Path)
    launch.add_argument("--threads", type=int, default=1, help="HPX threads per run")
    launch.add_argument("--select", default=".", help="Regular expression for full problem names")
    launch.add_argument("--interval", type=int, help="Override snapshot cadence in steps, 0 disables")
    measure = commands.add_parser("measure", help="Analyze matched grids and write result tables")
    measure.add_argument("root", type=Path)
    measure.add_argument("out", type=Path)
    measure.add_argument("--pack-movies", action="store_true",
                         help="Save only the plotted energy planes for offline comparison")
    measure.add_argument("--require-complete", action="store_true",
                         help="Reject a missing triple instead of skipping that grid")
    provenance = measure.add_mutually_exclusive_group(required=True)
    provenance.add_argument("--exe", type=Path, help="Require this executable's SHA-256 on all runs")
    provenance.add_argument("--trust-records", action="store_true",
                            help="Accept recorded executable hashes without access to the binaries")
    for command in (launch, measure):
        cases = command.add_mutually_exclusive_group()
        cases.add_argument("--beams", type=int, nargs="+", metavar="N")
        cases.add_argument("--sphere-only", action="store_true",
                           help="Select only the emitting sphere, including fine grids")
        command.add_argument("--sphere", type=int, nargs="+", metavar="N")
    args = parser.parse_args()
    if not args.command:
        parser.error("Choose run or measure")
    (run if args.command == "run" else analyze)(args)


if __name__ == "__main__":
    main()
