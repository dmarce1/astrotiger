#!/usr/bin/env python3
"""Evolve a physical quadrant and restart a live two-owner checkpoint."""

import argparse
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("compare", type=Path)
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--three", help="optional three-locality HPX launcher")
    parser.add_argument("--one", default="", help="optional one-locality HPX launcher")
    parser.add_argument("--work", type=Path, help="retain files in this new directory")
    args = parser.parse_args()
    driver = str(args.driver.resolve())
    compare = str(args.compare.resolve())
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    # Resolve the broader first-order shock with more base cells.
    cases = [(2, "octree", 32, 2, 137), (1, "patch", 128, 1, 413)]

    def run(work, name, sites, case, restart=None, reject=False, output=True):
        order, layout, width, levels, cycle = case
        dest = work / name
        dest.mkdir()
        command = shlex.split(launch[sites]) + [
            driver, "--hpx:threads=1", "--hpx:use-process-mask", "--hpx:ini=hpx.parcel.mpi.enable=1",
            f"--hpx:localities={sites}", "--run.problem=noh_corner", f"--grid.cellsPerAxis={width}",
            f"--grid.order={order}", "--run.finalTime=0.6", f"--amr.layout={layout}", f"--amr.levels={levels}",
            "--amr.ratio=2", "--amr.threshold=0.08", "--amr.subcycle=false", "--amr.regridInterval=4",
            f"--amr.distributed={'true' if sites > 1 else 'false'}", f"--checkpoint.interval={cycle}",
            f"--output.enabled={'true' if output else 'false'}"]
        if not output:
            command.append("--output.interval=17")
        if layout == "octree":
            command.append("--amr.blockSize=4")
        if restart:
            command.append(f"--checkpoint.restart={restart}")
        proc = subprocess.run(command, cwd=dest, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, timeout=60)
        (dest / "run.log").write_text(proc.stdout)
        if (reject or not output) and list(dest.glob("noh_corner*")):
            raise RuntimeError(f"unexpected files in {name}")
        if reject:
            if proc.returncode == 0 or "octoII_noh_corner_fv" not in proc.stdout:
                raise RuntimeError(f"wrong order was not rejected cleanly\n{proc.stdout}")
            return
        if proc.returncode:
            raise RuntimeError(f"{name} failed\n{proc.stdout}")
        line = next((s for s in reversed(proc.stdout.splitlines()) if "case=noh_corner amr=1" in s), None)
        if not line:
            raise RuntimeError(f"missing corner report\n{proc.stdout}")
        report = dict(x.split("=", 1) for x in line.split() if "=" in x)
        print(name, line, flush=True)
        if int(report["sites"]) != sites or float(report["t"]) != 0.6 or int(report["order"]) != order:
            raise RuntimeError(f"wrong terminal time, locality count or order in {name}")
        for key in ("remote_cf_faces", "stage_bytes", "stage_packets"):
            if (int(report[key]) > 0) != (sites > 1):
                raise RuntimeError(f"unexpected {key} in {name}")
        return dest / "noh_corner.h5"

    def suite(root):
        for case in cases:
            order, layout, width, levels, cycle = case
            work = root / layout
            work.mkdir()
            one = run(work, "one", 1, case)
            two = run(work, "two", 2, case)
            checkpoint = two.with_name(f"noh_corner.{cycle}.chk.h5")
            resumed = [run(work, "two_to_one", 1, case, checkpoint)]
            if args.three:
                resumed.append(run(work, "two_to_three", 3, case, checkpoint))
            subprocess.run([compare, str(order), layout, str(width), str(levels), str(cycle),
                            one, two, checkpoint, *resumed], check=True, env=env, timeout=30)
            if order == 2:
                run(work, "wrong_order", 2, (1, layout, width, levels, cycle), checkpoint, reject=True)
                run(work, "silent", 1, case, checkpoint, output=False)

    if args.work:
        args.work.mkdir()
        suite(args.work.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="noh_corner_") as tmp:
            suite(Path(tmp))


if __name__ == "__main__":
    main()
