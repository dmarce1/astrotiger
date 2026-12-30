#!/usr/bin/env python3
"""Screen one HPX setting on an existing OctoII CPU solver, on one host."""

import argparse
import json
import math
import os
import platform
import random
import re
import shlex
import signal
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from settings import RELEASE, TRIALS, check_build, comparison, placement, sha


def ratio(pairs):
    """Geometric mean of paired ratios and paired percentile bootstrap CI."""
    values = [math.log(candidate / control) for control, candidate in pairs]
    result = {"ratio": math.exp(statistics.fmean(values)), "pairs": len(values)}
    if len(values) >= 10:
        rng = random.Random(20261230)
        estimates = sorted(statistics.fmean(rng.choices(values, k=len(values))) for _ in range(10000))
        result["ci95"] = [math.exp(estimates[i]) for i in (249, 9749)]
    return result


def parse(output, sites, fft=False):
    fields = {}
    for line in output.splitlines():
        if line.startswith(("problem=", "amr dimensions=", "steps=", "localities=", "problem_seconds=")):
            fields.update(re.findall(r"(\w+)=([^\s]+)", line))
    seconds = float(fields.pop("problem_seconds"))
    if not math.isfinite(seconds) or seconds <= 0:
        raise ValueError("invalid problem timer")
    if int(fields.get("localities", "1")) != sites:
        raise ValueError("wrong locality count")
    if fft:
        if fields["solver"] != "fft" or fields["problem"] != "gravity" or any(
                not math.isfinite(float(fields[k])) for k in ("phi_relative_l2", "g_relative_l2")):
            raise ValueError("invalid FFT result")
        return fields, seconds
    if fields["problem"] != "sedov_3d":
        raise ValueError("incorrect AMR problem")
    for key in ("mass", "energy"):
        if not math.isfinite(float(fields[key])):
            raise ValueError(f"invalid {key}")
    for key in ("steps", "patches", "cells", "cell_updates"):
        if int(fields[key]) <= 0:
            raise ValueError(f"no work for {key}")
    if sites > 1:
        for key in ("halo_bytes", "halo_buffers", "transfer_bytes", "transfer_buffers"):
            if int(fields[key]) <= 0:
                raise ValueError(f"expected peer traffic in {key}")
    return fields, seconds


def checkpoints(args, root):
    left, right = root / "control", root / args.trial
    names = sorted(p.name for p in left.glob("*.chk.h5"))
    if not names or names != sorted(p.name for p in right.glob("*.chk.h5")):
        raise ValueError("missing or different checkpoint cycles")
    compare = args.compare or args.driver.with_name("compare_patch_fields")
    return {name: subprocess.check_output([compare, left / name, right / name],
                                          timeout=args.timeout, text=True).strip() for name in names}


def manifest(args):
    build = args.driver.parent
    commands = json.loads((build / "compile_commands.json").read_text())
    main = next(row for row in commands if row["file"].endswith("/src/main.cpp")
                and "CMakeFiles/octoII.dir/" in row["command"])
    command = main["command"]
    prefix, options = check_build(args.driver, command)
    cache = (build / "CMakeCache.txt").read_text()
    compiler = re.search(r"^CMAKE_CXX_COMPILER:[^=]+=(.+)$", cache, re.M)[1]
    flags = dict(re.findall(r"^(OCTOII_\w+|CMAKE_BUILD_TYPE):\w+=(.*)$", cache, re.M))
    if flags.get("OCTOII_CUDA") != "OFF":
        raise ValueError("use a CPU build")
    if options["APEX"] == "ON" and os.environ.get("APEX_DISABLE", "1") != "1":
        raise ValueError("disable APEX for this screen")
    return prefix, dict(solver=args.revision, sha256=sha(args.driver), hpx=RELEASE,
                        hpx_prefix=str(prefix), hpx_options=options, build=flags, main=command,
                        compiler=subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
                        platform=platform.uname()._asdict(), cpus=sorted(os.sched_getaffinity(0)),
                        cpu=next(x.split(":", 1)[1].strip() for x in Path("/proc/cpuinfo").read_text().splitlines()
                                 if x.startswith("model name")), arguments=sys.argv[1:])


def run(command, directory, env, timeout):
    start = time.monotonic()
    with subprocess.Popen(command, cwd=directory, env=env, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, start_new_session=True) as child:
        try:
            output, errors = child.communicate(timeout=timeout)
        except BaseException:
            os.killpg(child.pid, signal.SIGKILL)
            child.wait()
            raise
    wall = time.monotonic() - start
    if child.returncode:
        raise RuntimeError(f"launch failed ({child.returncode})\n{errors[-1800:]}")
    return output, errors, wall


def sample(args, flags, expected, mode, env, prefix, directory):
    cmd = [str(args.driver), *flags, *args.problem]
    if mode in ("preflight", "memory"):
        observer = Path(__file__).resolve().with_name("observe.py")
        probe = mode == "preflight"
        cmd = [sys.executable, "-B", str(observer), json.dumps(expected if probe else {}), *cmd]
        if probe:
            cmd.append("--hpx:dump-config")
            if args.localities > 1:
                cmd.append("--hpx:list-parcel-ports")
            if not args.unbound:
                cmd.append("--hpx:print-bind")
    elif mode == "check":
        cmd.append("--output.enabled=true")
        if not args.fft:
            cmd.extend(["--output.interval=0", "--checkpoint.interval=1"])
    elif mode == "perf":
        cmd = ["perf", "stat", "-x", ";", "-e", "instructions:u", "-o", "counts", "--", *cmd]
    elif mode == "cachegrind":
        cmd = ["valgrind", "--tool=cachegrind", "--cache-sim=no", "--branch-sim=no",
               "--cachegrind-out-file=counts", *cmd]
    if mode != "check":
        cmd.append("--output.enabled=false")
    if mode == "profile":
        env = env | {"OCTOII_AMR_PROFILE": "sync"}
    output, errors, wall = run([*args.launcher, *cmd], directory, env, args.timeout)
    work, seconds = parse(output, args.localities, args.fft)
    result = {"work": work}
    if mode in ("preflight", "memory"):
        ranks = [json.loads(path.read_text()) for path in directory.glob("rank-*.json")]
        if len(ranks) != args.localities:
            raise ValueError("expected one diagnostic record per locality on this host")
        for rank in ranks:
            libs = [Path(p) for p in rank["libraries"] if "/libhpx" in p]
            if not any(p.name == "libhpx.so.2.0.0" for p in libs) or any(
                    not p.resolve().is_relative_to(prefix) for p in libs):
                raise ValueError(f"unexpected HPX mappings {libs}")
        result["ranks"] = ranks
    elif mode == "check":
        if args.fft:
            result["shards"] = {p.name: sha(p) for p in directory.glob("*.csv")}
            if len(result["shards"]) != args.localities:
                raise ValueError("expected one FFT shard per locality")
    elif mode == "time":
        result.update(problem_seconds=seconds, wall_seconds=wall)
    elif mode == "profile":
        result["profile"] = [s for s in errors.splitlines() if s.startswith("amr_")]
        sites = {int(s) for s in re.findall(r"^amr_worker site=(\d+)", errors, re.M)}
        if sites != set(range(args.localities)):
            raise ValueError("missing AMR worker profile")
    elif mode in ("perf", "cachegrind"):
        counts = (directory / "counts").read_text()
        pattern = r"^(\d+);[^;]*;instructions:u;" if mode == "perf" else r"^summary:\s+(\d+)"
        hit = re.search(pattern, counts, re.M)
        if not hit or int(hit[1]) <= 0:
            raise ValueError(f"missing {mode} instruction count")
        result["instructions"] = int(hit[1])
        if not args.fft:
            result["per_update"] = int(hit[1]) / int(work["cell_updates"])
    return result


def paired_run(args, cases, reference, env, prefix, index):
    pair = {}
    with tempfile.TemporaryDirectory() as tmp:
        for name in list(cases)[::1 if index % 2 == 0 else -1]:
            folder = Path(tmp) / name
            folder.mkdir()
            row = sample(args, *cases[name], args.mode, env, prefix, folder)
            work = row.pop("work")
            # Writing checkpoints can require additional gathers. Compare
            # those counts between the two runs with output enabled.
            if args.mode == "check":
                row["work"] = work
            if any(v != work.get(k) for k, v in reference.items()
                   if args.mode != "check" or not k.startswith("transfer_")):
                raise ValueError(f"work or numerical mismatch, pair {index}, {name}")
            pair[name] = row
        if args.mode == "check":
            if pair["control"] != pair[args.trial]:
                raise ValueError(f"output mismatch in pair {index}")
            if not args.fft:
                pair["checkpoints"] = checkpoints(args, Path(tmp))
    return pair


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("trial", choices=TRIALS)
    parser.add_argument("--revision", required=True, help="exact commit used to build this executable")
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--localities", type=int, default=1)
    parser.add_argument("--compare", type=Path, help="path to compare_patch_fields for Sedov checks")
    parser.add_argument("--launcher", default="", type=shlex.split, help="site-provided HPX launch prefix")
    parser.add_argument("--unbound", action="store_true", help="inherit an externally pinned mask")
    parser.add_argument("--mode", choices=["preflight", "check", "time", "memory", "profile", "perf", "cachegrind"],
                        default="preflight")
    parser.add_argument("--pairs", type=int)
    parser.add_argument("--timeout", type=float, default=180)
    parser.add_argument("--width", type=int, default=24)
    parser.add_argument("--final-time", type=float, default=1.e-5)
    parser.add_argument("--uniform", action="store_true")
    parser.add_argument("--fft", action="store_true", help="periodic 3D static FFT gravity")
    args = parser.parse_args()
    args.driver = args.driver.resolve(strict=True)
    if not re.fullmatch("[0-9a-f]{40}", args.revision):
        parser.error("supply the full solver commit")
    if args.localities > 1 and not args.launcher:
        parser.error("provide the allocated launcher for multiple localities")
    if args.mode in ("cachegrind", "perf") and args.localities > 1:
        parser.error("instruction runs require one process")
    if args.mode == "profile" and (args.localities == 1 or args.fft):
        parser.error("worker profiles require distributed AMR")
    if args.pairs is None:
        args.pairs = 10 if args.mode == "time" else 1
    if args.pairs < 1 or not 0 < args.timeout < math.inf or not 0 < args.final_time < math.inf:
        parser.error("use positive pairs, timeout and final time")
    if args.width < 8 or args.width % 4:
        parser.error("use a width divisible by four, at least eight")
    cases = comparison(args.trial, args.workers, args.localities, args.unbound)
    args.problem = ["--run.problem=sedov_3d", f"--grid.cellsPerAxis={args.width}",
                    "--grid.order=3", "--hydro.integrator=rk", "--amr.layout=octree",
                    "--amr.blockSize=4", "--amr.parallel=true", f"--run.finalTime={args.final_time}",
                    "--amr.levels=0" if args.uniform else "--amr.levels=1",
                    "--amr.subcycle=false" if args.uniform else "--amr.subcycle=true",
                    f"--amr.distributed={str(args.localities > 1).lower()}"]
    if args.fft:
        if args.uniform or args.final_time != 1.e-5:
            parser.error("uniform and final-time apply only to Sedov")
        args.problem = ["--run.problem=gravity", "--gravity.solver=fft", "--gravity.dimensions=3",
                        "--run.mode=periodic", "--grid.order=4", f"--grid.cellsPerAxis={args.width}",
                        f"--amr.distributed={str(args.localities > 1).lower()}"]
    env = os.environ.copy()
    if "OCTOII_AMR_PROFILE" in env or env.get("OCTOII_CUDA", "0") != "0":
        parser.error("use a clean CPU environment without OCTOII_AMR_PROFILE")
    for key in ("APEX_DISABLE", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        if env.setdefault(key, "1") != "1":
            parser.error(f"set {key}=1 for an isolated CPU comparison")
    env["OCTOII_TIME_PROBLEM"] = "1"
    prefix, build = manifest(args)
    report = dict(build=build, problem=args.problem, mode=args.mode, trials=cases, preflight={}, rows=[])
    reference = None
    for name, (flags, expected) in cases.items():
        with tempfile.TemporaryDirectory() as tmp:
            probe = sample(args, flags, expected, "preflight", env, prefix, Path(tmp))
        if reference is not None and probe["work"] != reference:
            raise ValueError("different work, traffic or physics in configuration probe")
        report["preflight"][name] = probe["ranks"]
        reference = probe["work"]
    report["work"] = reference
    base, other = [placement(ranks, args.workers, args.unbound)
                   for ranks in report["preflight"].values()]
    if base.keys() != other.keys() or (not args.unbound and any(
            base[k][0] != other[k][0] for k in base)):
        raise ValueError("changed locality masks")
    if args.trial == "placement" and base == other:
        raise ValueError("compact and scatter gave identical worker bindings")
    if args.trial == "placement":
        def cores(pus):
            topology = Path("/sys/devices/system/cpu")
            return {(topology / f"cpu{pu}/topology/thread_siblings_list").read_text().strip()
                    for pu in pus}
        if any(cores(base[k][1]) != cores(other[k][1]) for k in base):
            raise ValueError("placement changed the physical core set")
    if args.trial != "placement" and base != other:
        raise ValueError("worker bindings changed between trials")
    libraries = {p for ranks in report["preflight"].values() for rank in ranks for p in rank["libraries"]}
    report["libraries"] = {p: sha(Path(p)) for p in sorted(libraries)}
    if args.mode != "preflight":
        for i in range(args.pairs):
            report["rows"].append(paired_run(args, cases, reference, env, prefix, i))
    if args.mode == "time":
        report["summary"] = {key: ratio([(p["control"][key], p[args.trial][key])
                                         for p in report["rows"]])
                             for key in ("problem_seconds", "wall_seconds")}
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
