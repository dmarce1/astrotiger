"""Validate one method per process, then rotate warmed solvers in a quiet window."""

import argparse
import csv
import math
from pathlib import Path
from statistics import median
import subprocess
import sys


FIELDS = ("dimension boundary n method round batch setup_ms solve_ms force_ms "
          "peak_kib phi_l2 g_l2 checksum").split()
SUMMARY = ("dimension boundary n method peak_kib phi_l2 g_l2 setup_ms solve_ms "
           "force_ms total_ms min_ms max_ms over_fmm over_mg4 over_james4 meets_mg4").split()
ROUNDS = 8


def meshes():
    for dim in (2, 3):
        for n in ((8, 16, 32, 64, 128, 256) if dim == 2 else (8, 16, 32, 64)):
            for bc in ("periodic", "isolated"):
                methods = ["fft2", "fft4", "fft6", "fmm"]
                if dim == 3:
                    methods.extend(["mg2", "mg4"])
                    if bc == "isolated":
                        methods.extend(["james2", "james4"])
                yield (str(dim), bc, str(n)), methods


def invoke(binary, mesh, rounds, methods):
    result = subprocess.run([binary, *mesh, str(rounds), *methods], text=True,
                            stdout=subprocess.PIPE, check=True)
    rows = list(csv.DictReader(result.stdout.splitlines(), fieldnames=FIELDS))
    verify(rows, mesh, rounds, methods)
    return rows


def verify(rows, mesh, rounds, methods):
    if len(rows) != max(1, rounds) * len(methods):
        raise ValueError(f"Incomplete trials at {mesh}")
    for i, row in enumerate(rows):
        r, pos = divmod(i, len(methods))
        if (tuple(row[k] for k in FIELDS[:3]) != mesh or int(row["round"]) != r or
                row["method"] != methods[(r + pos) % len(methods)]):
            raise ValueError(f"Unexpected trial {row}")
        if not all(math.isfinite(float(row[k])) for k in FIELDS[5:]):
            raise ValueError("Nonfinite result")
        if rounds and any(float(row[k]) <= 0 for k in FIELDS[6:9]):
            raise ValueError("Missing measurement")
        if not rounds and int(row["peak_kib"]) <= 0:
            raise ValueError("Missing memory measurement")


def load(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    return rows


def group(rows, mesh):
    return [row for row in rows if tuple(row[k] for k in FIELDS[:3]) == mesh]


def summarize(mesh, methods, screen, trials):
    verify(screen, mesh, 0, methods)
    verify(trials, mesh, ROUNDS, methods)
    refs = {row["method"]: row for row in screen}
    totals = {name: [] for name in methods}
    for row in trials:
        ref = refs[row["method"]]
        if any(row[k] != ref[k] for k in ("batch", "phi_l2", "g_l2", "checksum")):
            raise ValueError(f"Numerical replay failed for {row}")
        totals[row["method"]].append(float(row["solve_ms"]) + float(row["force_ms"]))
    for name, times in totals.items():
        ref = refs[name]
        samples = [r for r in trials if r["method"] == name]
        if len({r["setup_ms"] for r in samples}) != 1:
            raise ValueError("Inconsistent setup")
        paired = [median(a / b for a, b in zip(times, totals[key])) if key in totals else ""
                  for key in ("fmm", "mg4", "james4")]
        passed = ""
        if mesh[0] == "3":
            passed = int(all(float(ref[k]) <= float(refs[key][k])
                             for k in ("phi_l2", "g_l2")
                             for key in ("mg4", "james4") if key in refs))
        yield [*mesh, name, ref["peak_kib"], ref["phi_l2"], ref["g_l2"], samples[0]["setup_ms"],
               median(float(r["solve_ms"]) for r in samples),
               median(float(r["force_ms"]) for r in samples),
               median(times), min(times), max(times), *paired, passed]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("check", "time", "report"))
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    binary = args.directory.resolve() / "compare"
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(SUMMARY if args.phase == "report" else FIELDS)
    if args.phase == "report":
        screen = load(args.directory / "screen.csv")
        timed = load(args.directory / "timed.csv")
        count = sum(len(methods) for _, methods in meshes())
        if len(screen) != count or len(timed) != count * ROUNDS:
            raise ValueError("Unexpected row count")
    for mesh, methods in meshes():
        if args.phase == "report":
            writer.writerows(summarize(mesh, methods, group(screen, mesh), group(timed, mesh)))
        else:
            if args.phase == "check":
                rows = [invoke(binary, mesh, 0, [m])[0] for m in methods]
            else:
                rows = invoke(binary, mesh, ROUNDS, methods)
            writer.writerows([r[k] for k in FIELDS] for r in rows)
        sys.stdout.flush()


if __name__ == "__main__":
    main()
