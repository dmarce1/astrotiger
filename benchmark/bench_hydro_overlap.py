#!/usr/bin/env python3
"""Compare wait and overlap for 3D AMR hydro using one executable and CPU set.

Give each launcher a locality count and an absolute pinning wrapper. For example
--threads 4 --launcher 2 'mpiexec -n 2 --bind-to none /path/to/pin2'.
The timing unit is seconds. --verify writes and compares final checkpoints
in temporary directories instead of measuring performance.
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


PROFILE_FIELDS = ("evolve", "exchange", "reduction", "exchanges", "reductions")


def collect_profile(output, sites):
    workers = {}
    for line in output.splitlines():
        if line.startswith("amr_worker "):
            row = dict(re.findall(r"(\w+)=(\S+)", line))
            site = int(row["site"])
            total = workers.setdefault(site, {})
            for key in PROFILE_FIELDS:
                total[key] = total.get(key, 0) + float(row[key])
    if set(workers) != set(range(sites)):
        raise RuntimeError(f"Incomplete worker profile for {sites} localities\n{output[-2500:]}")
    result = {}
    for key in PROFILE_FIELDS:
        values = [s[key] for s in workers.values()]
        if key in ("exchanges", "reductions"):
            if len(set(values)) != 1:
                raise RuntimeError(f"Different {key} counts across sites: {values}")
            result[key] = int(values[0])
        else:
            result[key] = f"{max(values):.9f}"
    return result


def rank_logs(directory):
    return "".join("\n" + path.read_text(errors="replace")
                   for path in Path(directory).glob("amr_rank_*.log"))


def compare(args, method, writer):
    clock = "synchronized" if args.synchronized else "subcycle"
    problem = ["--run.problem=sedov_3d", f"--grid.cellsPerAxis={args.width}",
               f"--hydro.integrator={method}", "--amr.layout=octree", "--amr.levels=1",
               f"--amr.blockSize={args.block}", "--amr.regridInterval=4",
               f"--amr.subcycle={str(not args.synchronized).lower()}",
               f"--run.finalTime={args.end}", "--amr.parallel=true", "--hpx:use-process-mask",
               f"--output.enabled={str(args.verify).lower()}"]
    if args.verify:
        problem.extend(["--checkpoint.interval=100000", "--output.interval=0"])
    driver = [args.driver]
    if args.peak_rss:
        driver = ["/usr/bin/time", "-f", "hydro_peak_kib=%M", *driver]
    plans = [(1, "local", driver)]
    if args.profile or args.peak_rss:
        # Keep each locality's diagnostics intact. The launcher can interleave
        # stderr and stdout even within a single amr_worker record.
        driver = ["/bin/sh", "-c", 'exec "$@" 2>"amr_rank_$$.log"', "rank", *driver]
    for count, launch in args.launcher:
        sites = int(count)
        command = [*shlex.split(launch), *driver, f"--hpx:localities={sites}",
                   "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]
        for mode in ("wait", "overlap"):
            plans.append((sites, mode, command))
    prior = {}
    reference = None
    with tempfile.TemporaryDirectory(prefix="astro-overlap-") as root:
        baseline = None
        for trial in range(1 if args.verify else args.repeats):
            # Rotate the first mode and reverse the order on alternate trials.
            order = plans[trial % len(plans):] + plans[:trial % len(plans)]
            for sites, mode, launch in (reversed(order) if trial % 2 else order):
                threads = args.threads // sites
                command = [*launch, f"--hpx:threads={threads}", *problem]
                os.environ["ASTROTIGER_AMR_HYDRO_OVERLAP"] = "1" if mode == "overlap" else "0"
                with tempfile.TemporaryDirectory(dir=root) as wd:
                    start = time.perf_counter()
                    try:
                        output = run(command, wd)
                    except RuntimeError as exc:
                        raise RuntimeError(f"{exc}\n{rank_logs(wd)[-2500:]}") from exc
                    elapsed = time.perf_counter() - start
                    output += rank_logs(wd)
                    summary = diagnostics(output)
                    if reference is not None and summary != reference:
                        raise RuntimeError(f"{method} {mode} changed diagnostics: {summary} vs {reference}")
                    reference = summary
                    work = dict(re.findall(r"(\w+)=(\S+)", " ".join(summary)))
                    if (work["stepping"] != clock or int(work["finest_level"]) != 1 or
                            int(work["patches"]) < 2 or int(work["cell_updates"]) < 1):
                        raise RuntimeError(f"Unexpected workload: {summary}")
                    row = dict(width=args.width, block=args.block, method=method, stepping=clock,
                               end=args.end, trial=trial + 1, mode=mode, sites=sites, threads=threads)
                    for k in ("steps", "fine_steps", "cell_updates", "patches", "cells"):
                        row[k] = work[k]
                    if args.peak_rss:
                        peaks = [int(v) for v in re.findall(r"^hydro_peak_kib=(\d+)", output, re.M)]
                        if len(peaks) != sites:
                            raise RuntimeError(f"Expected a memory measurement from each locality: {peaks}")
                        row.update(max_peak_kib=max(peaks), sum_peaks_kib=sum(peaks))
                    if sites > 1:
                        counts = traffic(output, sites, "sedov_3d")
                        for k in ("halo_bytes", "halo_buffers", "transfer_bytes", "transfer_buffers"):
                            row[k] = counts[k]
                        if args.profile:
                            row.update(collect_profile(output, sites))
                        totals = tuple(row.get(k) for k in ("halo_bytes", "halo_buffers",
                                       "transfer_bytes", "transfer_buffers", "exchanges", "reductions"))
                        if prior.setdefault(sites, totals) != totals:
                            raise RuntimeError(f"{method} {sites} traffic changed: {prior[sites]} vs {totals}")
                    if args.verify:
                        checkpoint, = Path(wd).glob("*.chk.h5")
                        if baseline is None:
                            baseline = Path(root) / checkpoint.name
                            checkpoint.rename(baseline)
                        else:
                            if checkpoint.name != baseline.name:
                                raise RuntimeError("Checkpoint cycles differ")
                            comparison = run([args.comparator, baseline, checkpoint], wd)
                            patches, levels, datasets, _ = comparison.strip().split(",")
                            if patches != work["patches"] or levels != "0+1":
                                raise RuntimeError(f"Unexpected checkpoint layout: {comparison}")
                            row["datasets"] = int(datasets)
                    else:
                        seconds = re.search(r"^problem_seconds=([\d.]+)", output, re.M)
                        if not seconds or float(seconds[1]) <= 0:
                            raise RuntimeError(f"Missing problem clock\n{output[-2500:]}")
                        row["problem"] = seconds[1]
                        row["process"] = f"{elapsed:.9f}"
                    writer.writerow(row)
                    sys.stdout.flush()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--comparator", type=Path)
    parser.add_argument("--launcher", nargs=2, action="append", metavar=("SITES", "COMMAND"), required=True)
    parser.add_argument("--threads", type=int, default=4, help="total HPX workers in every mode")
    parser.add_argument("--width", type=int, default=64)
    parser.add_argument("--block", type=int, default=8)
    parser.add_argument("--end", type=float, default=1.e-6)
    parser.add_argument("--synchronized", action="store_true")
    parser.add_argument("--method", choices=("rk", "ader"))
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--profile", action="store_true")
    parser.add_argument("--peak-rss", action="store_true", help="use GNU time on each locality")
    args = parser.parse_args()
    if (args.threads < 1 or args.repeats < 1 or args.end <= 0 or
            any(int(n) < 2 or args.threads % int(n) for n, _ in args.launcher)):
        parser.error("Expected positive counts, time and equal workers per locality")
    args.driver = args.driver.resolve(strict=True)
    if args.verify:
        args.comparator = (args.comparator or args.driver.with_name("compare_patch_fields")).resolve(strict=True)
    os.environ.update(APEX_DISABLE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    if args.verify:
        os.environ.pop("ASTROTIGER_TIME_PROBLEM", None)
    else:
        os.environ["ASTROTIGER_TIME_PROBLEM"] = "1"
    if args.profile:
        os.environ["ASTROTIGER_AMR_PROFILE"] = "1"
    else:
        os.environ.pop("ASTROTIGER_AMR_PROFILE", None)
    keys = "width block method stepping end trial mode sites threads steps fine_steps cell_updates patches cells"
    keys += " halo_bytes halo_buffers transfer_bytes transfer_buffers"
    keys += " datasets" if args.verify else " problem process"
    if args.profile:
        keys += " evolve exchange reduction exchanges reductions"
    if args.peak_rss:
        keys += " max_peak_kib sum_peaks_kib"
    writer = csv.DictWriter(sys.stdout, fieldnames=keys.split(), lineterminator="\n")
    writer.writeheader()
    for method in ([args.method] if args.method else ["rk", "ader"]):
        compare(args, method, writer)


if __name__ == "__main__":
    main()
