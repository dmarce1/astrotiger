#!/usr/bin/env python3
"""Check or time three isolated HPX MHD builds using identical launcher settings."""
import argparse
import csv
import os
from pathlib import Path
import re
import shlex
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bench_distributed import workloads
from check_hpx_patches import cases, check, diagnostics, run, traffic

TIMING_KEY = os.environ.get("MHD_TIMING_KEY", "OCTOII_TIME_PROBLEM")


def validation(args, builds):
    matrix = [(name, opts) for name, opts in cases() if name.startswith("mhd")]
    for case, options in matrix:
        for args.restart in (False, True):
            if args.restart and case not in {"mhd2_vortex_ader_subcycle", "mhd3_glm_ader_subcycle",
                                              "mhd3_ct_rk_subcycle", "mhd2_glm_rk_sync"}:
                continue
            with tempfile.TemporaryDirectory() as tmp:
                baseline = None
                for variant, args.driver in builds.items():
                    directory = Path(tmp) / variant
                    directory.mkdir()
                    counts = []
                    def inspect(output, counters):
                        counts.append((diagnostics(output), counters))
                    fields = list(check(args, case, options, directory, inspect_distributed=inspect))
                    if not counts or not fields:
                        raise ValueError(case)
                    if baseline is None:
                        baseline = counts, fields
                    elif baseline != (counts, fields):
                        raise ValueError((case, variant, baseline, counts, fields))
                    else:
                        for filename, *_ in fields:
                            run([args.compare, Path(tmp) / "control/candidate" / filename,
                                 directory / "candidate" / filename], tmp)
                    print("exact", args.localities, case, args.restart, variant, fields,
                          counts[0][1], flush=True)


def timing(args, builds):
    if args.memory:
        os.environ["MHD_ACCOUNT"] = "1"
        os.environ.pop(TIMING_KEY, None)
        args.repeats = 0
    else:
        os.environ[TIMING_KEY] = "1"
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(["sites", "case", "rep", "variant", "problem_s", "terms_s", "stages",
                     "bytes", "buffers", "remote_cells", "console_kib"])
    tasks = dict((name, opts) for name, opts in workloads() if name.startswith("mhd"))
    tasks["mhd3_ct"] = [o.replace("Cleaning=glm", "Cleaning=ct") for o in tasks["mhd3_glm"]]
    for case, options in tasks.items():
        reference = None
        for sample in range(-1, args.repeats):
            order = list(builds)
            if (sample // 3) % 2:
                order.reverse()
            start = sample % 3
            for name in order[start:] + order[:start]:
                command = [*shlex.split(args.launcher), builds[name], "--hpx:use-process-mask",
                           f"--hpx:localities={args.localities}", "--hpx:ini=hpx.parcel.mpi.enable=1",
                           f"--hpx:threads={args.distributed_threads}", "--amr.parallel=true",
                           "--amr.distributed=true", *options]
                with tempfile.TemporaryDirectory() as tmp:
                    log = run(command, tmp)
                counters = traffic(log, args.localities, case)
                if args.memory:
                    rows = [dict((k, int(v)) for k, v in re.findall(r"(\w+)=(\d+)", line))
                            for line in log.splitlines() if line.startswith("account ")]
                    byte_count = sum(r["request"] + r["shapes"] + r["response"] +
                                     64 * r["peers"] for r in rows)
                    if (not rows or counters["transfer_bytes"] != byte_count or
                            counters["transfer_buffers"] != 2 * sum(r["peers"] for r in rows)):
                        raise ValueError((case, name, counters, rows))
                    if reference is not None and reference != rows:
                        raise ValueError((case, name, reference, rows))
                    reference = rows
                    for row in rows:
                        print(case, name, row, flush=True)
                    continue
                times = re.findall(r"^terms_ns=(\d+) peak_kib=(\d+) stages=(\d+)", log, re.M)
                seen = diagnostics(log), counters, [int(t[2]) for t in times]
                if len(times) != 1 or (reference is not None and seen != reference):
                    raise ValueError((name, case, seen, reference, log[-1000:]))
                reference = seen
                output.writerow([args.localities, case, sample, name,
                                 re.search(r"^problem_seconds=([\d.e+-]+)", log, re.M)[1],
                                 int(times[0][0]) / 1e9, int(times[0][2]),
                                 counters["transfer_bytes"], counters["transfer_buffers"],
                                 counters["remote_cells"], int(times[0][1])])
                sys.stdout.flush()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--localities", type=int, required=True)
    parser.add_argument("--distributed-threads", type=int, default=1)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--time", action="store_true")
    modes.add_argument("--memory", action="store_true")
    parser.add_argument("--repeats", type=int, default=12)
    args = parser.parse_args()
    args.threads, args.batch_cycles = 1, 0
    args.compare = (args.build / "compare_patch_fields").resolve()
    builds = {name: (args.build / name).resolve(strict=True) for name in ("control", "early", "ready")}
    os.environ.update(APEX_DISABLE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    if args.time or args.memory:
        timing(args, builds)
    else:
        os.environ.pop(TIMING_KEY, None)
        validation(args, builds)


if __name__ == "__main__":
    main()
