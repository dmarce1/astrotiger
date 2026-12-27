"""Time each schedule in a fresh amr_radiation_overlap process.

Supply --launcher for multiple localities, e.g. "mpiexec -n 2 --bind-to none
/absolute/path/to/pin-rank". Threads are per locality. Time fields are in seconds.
"""
import argparse
import csv
import os
from pathlib import Path
import shlex
import subprocess
import sys
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", default="")
    parser.add_argument("--localities", type=int, default=1)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--width", type=int, default=48)
    parser.add_argument("--block", type=int, default=8)
    parser.add_argument("--cycles", type=int, default=4, help="additional steps after the first step")
    parser.add_argument("--repeats", type=int, default=6)
    parser.add_argument("--synchronized", action="store_true")
    args = parser.parse_args()
    if min(args.localities, args.threads, args.repeats, args.cycles) < 1:
        parser.error("Counts must be positive")
    if args.localities > 1 and not args.launcher:
        parser.error("Multiple localities require an HPX launcher")
    command = [*shlex.split(args.launcher), args.driver.resolve(), f"--hpx:threads={args.threads}",
               "--hpx:use-process-mask", f"--width={args.width}", f"--block={args.block}",
               f"--cycles={args.cycles}"]
    if args.localities > 1:
        command.extend([f"--hpx:localities={args.localities}", "--hpx:ini=hpx.parcel.mpi.enable=1"])
    if args.synchronized:
        command.append("--synchronized")
    os.environ.pop("ASTROTIGER_AMR_PROFILE", None)
    writer = None
    reference = None
    for i in range(args.repeats):
        for mode in (("overlap", "wait") if i % 2 else ("wait", "overlap")):
            start = time.perf_counter()
            result = subprocess.run([*command, f"--cold={mode}"], stdout=subprocess.PIPE,
                                    text=True, check=True)
            elapsed = time.perf_counter() - start
            rows = list(csv.DictReader(result.stdout.splitlines()))
            if (len(rows) != args.localities or any(row["mode"] != mode or int(row["site"]) != j
                                                   for j, row in enumerate(rows))):
                raise RuntimeError(f"Unexpected HPX locality output: {result.stdout[-500:]}")
            fields = ("bytes", "buffers", "updates", "energy")
            check = [tuple(row[key] for key in fields) for row in rows]
            if reference is not None and check != reference:
                raise RuntimeError(f"Different traffic, work or energy sum: {reference} vs {check}")
            reference = check
            if writer is None:
                writer = csv.writer(sys.stdout, lineterminator="\n")
                writer.writerow(["repeat", "localities", "threads", "process", *rows[0]])
            for row in rows:
                writer.writerow([i + 1, args.localities, args.threads, f"{elapsed:.9f}", *row.values()])
            sys.stdout.flush()


if __name__ == "__main__":
    main()
