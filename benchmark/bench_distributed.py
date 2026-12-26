#!/usr/bin/env python3
"""Compare one and multiple HPX localities on the same host CPU set.

Run under taskset. Pin each MPI rank to its share of that same set, e.g.
--launcher "mpiexec -n 2 --bind-to none /absolute/path/to/pin-rank".
The application clock spans problems::run with output disabled. Process time
also covers MPI, HPX, option broadcast and shutdown.
"""
import argparse
import csv
import os
from pathlib import Path
import re
import shlex
import sys
import tempfile
import time

from check_hpx_patches import diagnostics, run, traffic


def workloads():
    def add(name, problem, n, end, method, stepping, *extra, levels=1, block=4):
        opts = [f"--run.problem={problem}", f"--grid.cellsPerAxis={n}",
                f"--run.finalTime={end}", "--output.enabled=false",
                "--amr.layout=octree", f"--amr.blockSize={block}", f"--amr.levels={levels}",
                f"--amr.subcycle={str(stepping == 'subcycle').lower()}", "--amr.regridInterval=4"]
        if method:
            opts.append(f"--hydro.integrator={method}")
        return name, [*opts, *extra]

    yield add("euler2", "sod", 64, 0.005, "rk", "subcycle", levels=2)
    yield add("motion3", "sedov_3d", 12, 0.0001, "ader", "subcycle",
              "--grid.omega.x=1", "--grid.omega.y=-2", "--grid.omega.z=2",
              "--grid.scale.initial=0.5", "--grid.scale.rate=1")
    yield add("srhd2", "sod", 64, 0.005, "rk", "subcycle", "--run.mode=srhd")
    yield add("helmholtz2", "sod", 32, 0.002, "rk", "sync", "--hydro.eos=helmholtz")
    yield add("gravity3", "sedov_3d", 12, 0.0005, "rk", "subcycle", "--gravity.selfGravity=true")
    yield add("mhd2_ct", "orszag_tang", 32, 0.002, "rk", "sync",
              "--hydro.mhdCleaning=ct", block=2)
    yield add("mhd3_glm", "alfven_wave_3d", 8, 0.001, "ader", "subcycle",
              "--hydro.mhdCleaning=glm", block=2)
    yield add("rad_gaussian_m1", "gaussian_diffusion_m1", 16, 0.08, None, "sync", block=2)
    yield add("rad_streaming_front_m2", "streaming_front_m2", 16, 0.25, None, "subcycle", block=2)
    yield add("rad_streaming_wave_m3", "streaming_wave_m3", 8, 0.08, None, "sync", block=2)

    yield add("large_euler2", "sod", 128, 0.003, "rk", "subcycle", levels=2, block=8)
    yield add("large_euler3", "sedov_3d", 24, 0.0002, "rk", "subcycle")
    yield add("large_ader3", "sedov_3d", 24, 0.0002, "ader", "subcycle")
    yield add("large_srhd2", "sod", 128, 0.003, "rk", "subcycle", "--run.mode=srhd", block=8)
    yield add("large_gravity3", "sedov_3d", 24, 0.0003, "rk", "subcycle", "--gravity.selfGravity=true")
    yield add("large_rad_gaussian_m1", "gaussian_diffusion_m1", 32, 0.08, None, "sync", block=4)
    yield add("large_rad_streaming_front_m2", "streaming_front_m2", 32, 0.125, None, "subcycle", block=4)

    # A power-of-two control plus non-dyadic root grids. The initial Sedov
    # signal speed grows as n**1.5. Shorten the interval as the grid grows.
    yield add("volume_rk24", "sedov_3d", 24, 0.0002, "rk", "subcycle")
    yield add("volume_ader24", "sedov_3d", 24, 0.0002, "ader", "subcycle")
    yield add("volume_ader32", "sedov_3d", 32, 0.000075, "ader", "subcycle")
    yield add("volume_rk36", "sedov_3d", 36, 0.000060, "rk", "subcycle", block=6)
    yield add("volume_sync36", "sedov_3d", 36, 0.000030, "rk", "sync", block=6)
    yield add("volume_rk40", "sedov_3d", 40, 0.000040, "rk", "subcycle")
    yield add("volume_rk48", "sedov_3d", 48, 0.000025, "rk", "subcycle", block=8)
    yield add("volume_ader48", "sedov_3d", 48, 0.000025, "ader", "subcycle", block=8)
    yield add("volume_gravity48", "sedov_3d", 48, 0.000025, "rk", "subcycle",
              "--gravity.selfGravity=true", block=8)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--compare-morton", action="store_true",
                        help="also time the original distributed weighted Morton cut in this binary")
    parser.add_argument("--compare-domain", action="store_true",
                        help="also time a single distributed cut in normalized domain coordinates")
    parser.add_argument("--baseline", type=Path, help="also time an older binary under the same local and distributed settings")
    parser.add_argument("--sync-trace", action="store_true",
                        help="include per-level ownership and same-host maximum reduction timestamps on stderr")
    parser.add_argument("--profile", action="store_true",
                        help="record distributed per-rank phases on stderr, separate from normal timings")
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--localities", type=int, default=2)
    parser.add_argument("--threads", type=int, default=4, help="total physical cores in the comparison")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--warmups", type=int, default=1)
    parser.add_argument("--batch-cycles", type=int, default=0)
    parser.add_argument("--case", action="append", choices=dict(workloads()))
    suite = parser.add_mutually_exclusive_group()
    suite.add_argument("--volume", action="store_true", help="3D Sedov synchronization study")
    suite.add_argument("--large", action="store_true", help="use the larger problem suite by default")
    parser.add_argument("--skip-helmholtz", action="store_true")
    parser.add_argument("--check-only", action="store_true",
                        help="verify the workloads once without collecting timings")
    parser.add_argument("--serial", action="store_true", help="also run a single worker with serial patch loops")
    args = parser.parse_args()
    if (args.localities < 2 or args.threads < 1 or args.threads % args.localities
            or args.repeats < 1 or args.warmups < 0 or args.batch_cycles < 0):
        parser.error("expected equal positive threads per locality and valid sample counts")
    driver = args.driver.resolve(strict=True)
    os.environ.update(APEX_DISABLE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    if args.sync_trace:
        args.profile = True
    if args.profile:
        os.environ["ASTROTIGER_AMR_PROFILE"] = "sync" if args.sync_trace else "1"
    else:
        os.environ.pop("ASTROTIGER_AMR_PROFILE", None)
    if args.check_only:
        args.warmups = 0
        args.repeats = 1
        os.environ.pop("ASTROTIGER_TIME_PROBLEM", None)
    else:
        os.environ["ASTROTIGER_TIME_PROBLEM"] = "1"
    plans = {}
    if args.serial:
        plans["serial"] = [driver, "--hpx:threads=1", "--amr.parallel=false"]
    plans["local"] = [driver, f"--hpx:threads={args.threads}", "--amr.parallel=true"]
    plans["distributed"] = [
        *shlex.split(args.launcher), driver, f"--hpx:localities={args.localities}",
        "--hpx:ini=hpx.parcel.mpi.enable=1", f"--hpx:threads={args.threads // args.localities}",
        "--amr.parallel=true", "--amr.distributed=true", f"--amr.batchCycles={args.batch_cycles}"]
    if args.compare_morton:
        plans["morton_distributed"] = [*plans["distributed"], "--amr.partition=morton"]
    if args.compare_domain:
        plans["domain_distributed"] = [*plans["distributed"], "--amr.partition=domain"]
    if args.baseline:
        baseline = args.baseline.resolve(strict=True)
        for mode in ("local", "distributed"):
            plans["baseline_" + mode] = [baseline if arg == driver else arg for arg in plans[mode]]
    columns = ["steps", "patches", "cells", "finest_level", "layout_changes", "stepping",
               "fine_steps", "cell_updates", "halo_bytes", "halo_buffers", "transfer_bytes",
               "transfer_buffers", "gravity_bytes", "gravity_buffers", "remote_cells"]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if not args.check_only:
        writer.writerow(["case", "mode", "repeat", "localities", "workers", "batch_cycles",
                         "problem_seconds", "process_seconds", *columns])
    for case, options in workloads():
        if args.case:
            selected = case in args.case
        elif args.volume:
            selected = case.startswith("volume_")
        elif args.large:
            selected = case.startswith("large_")
        else:
            selected = not case.startswith(("volume_", "large_"))
        if not selected:
            continue
        if args.skip_helmholtz and case.startswith("helmholtz"):
            continue
        reference = None
        for sample in range(-args.warmups, args.repeats):
            # Rotate the starting configuration across consecutive samples.
            modes = list(plans)
            first = sample % len(modes)
            for mode in modes[first:] + modes[:first]:
                with tempfile.TemporaryDirectory(prefix="astrotiger-bench-") as directory:
                    if not args.check_only:
                        start = time.monotonic()
                    output = run([*plans[mode], "--hpx:use-process-mask", *options], directory)
                    if not args.check_only:
                        elapsed = time.monotonic() - start
                    if args.sync_trace:
                        # Optional per-rank redirection avoids launcher interleaving.
                        for log in sorted(Path(directory).glob("amr_rank_*.log")):
                            output += "\n" + log.read_text()
                summary = diagnostics(output)
                if reference is None:
                    reference = summary
                if reference != summary:
                    raise RuntimeError(f"{case} {mode} changed work or diagnostics\n{reference}\n{summary}")
                fields = dict(re.findall(r"(\w+)=(\S+)", " ".join(summary)))
                if int(fields["patches"]) < 2 or not int(fields["finest_level"]):
                    raise RuntimeError(f"No active patch refinement for {case}\n{output}")
                distributed = mode.endswith("distributed")
                if distributed:
                    name = case.removeprefix("large_").removeprefix("volume_")
                    counters = traffic(output, args.localities, name)
                    fields.update(counters)
                    if args.sync_trace and sample >= 0:
                        print(case, mode, sample + 1, "amr_traffic",
                              *(f"{key}={value}" for key, value in counters.items()), file=sys.stderr)
                    if args.profile and sample >= 0:
                        for line in output.splitlines():
                            if line.startswith(("amr_dispatch ", "amr_worker ", "amr_level ",
                                                "amr_maximum ", "amr_transport ")):
                                print(case, mode, sample + 1, line, file=sys.stderr, flush=True)
                if args.check_only:
                    if distributed:
                        print(case, mode, *summary, flush=True)
                    continue
                seconds = re.search(r"^problem_seconds=([\d.]+)", output, re.MULTILINE)
                if not seconds or float(seconds[1]) <= 0:
                    raise RuntimeError(f"Missing problem clock for {case}\n{output}")
                if sample >= 0:
                    writer.writerow([case, mode, sample + 1, args.localities if distributed else 1,
                                     1 if mode == "serial" else args.threads,
                                     args.batch_cycles if distributed else 0, seconds[1], f"{elapsed:.9f}",
                                     *(fields.get(k, 0) for k in columns)])
                    sys.stdout.flush()


if __name__ == "__main__":
    main()
