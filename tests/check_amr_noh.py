#!/usr/bin/env python3
"""Run the planar Noh AMR driver, then restart an off-phase checkpoint."""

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

    def run(work, name, sites, order, layout, restart=None, reject=False, output=True):
        dest = work / name
        dest.mkdir()
        command = shlex.split(launch[sites]) + [driver, "--hpx:threads=1", "--hpx:use-process-mask",
            "--hpx:ini=hpx.parcel.mpi.enable=1", f"--hpx:localities={sites}",
            "--run.problem=noh_wall", "--grid.cellsPerAxis=64", f"--grid.order={order}",
            "--run.finalTime=0.6", f"--amr.layout={layout}", "--amr.levels=2", "--amr.ratio=2",
            "--amr.threshold=0.08", "--amr.subcycle=false",
            "--amr.regridInterval=4", f"--amr.distributed={'true' if sites > 1 else 'false'}",
            "--checkpoint.interval=205", f"--output.enabled={str(output).lower()}"]
        if not output:
            command.append("--output.interval=50")
        if layout == "octree":
            command.append("--amr.blockSize=4")
        if restart:
            command.append(f"--checkpoint.restart={restart}")
        proc = subprocess.run(command, cwd=dest, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, timeout=60)
        if not output and any(dest.iterdir()):
            raise RuntimeError(f"unexpected files with output disabled: {list(dest.iterdir())}")
        (dest / "run.log").write_text(proc.stdout)
        if reject:
            if proc.returncode == 0 or "Noh checkpoint order" not in proc.stdout:
                raise RuntimeError(f"wrong order was not rejected cleanly\n{proc.stdout}")
            return
        if proc.returncode:
            raise RuntimeError(f"{name} failed\n{proc.stdout}")
        line = next((s for s in proc.stdout.splitlines() if "case=noh_wall amr=1" in s), None)
        if not line:
            raise RuntimeError(f"missing Noh report\n{proc.stdout}")
        report = dict(x.split("=", 1) for x in line.split() if "=" in x)
        print(name, line, flush=True)
        if not output and (float(report["t"]) != 0.6 or int(report["steps"]) <= 205):
            raise RuntimeError("missing final diagnostics past the first checkpoint interval")
        if int(report["sites"]) != sites:
            raise RuntimeError("wrong HPX locality count")
        if sites > 1 and (not int(report["stage_bytes"]) or not int(report["stage_packets"])):
            raise RuntimeError("no remote stage traffic")
        return dest / "noh_wall.h5"

    def suite(root):
        for order, layout in [(2, "octree"), (1, "patch")]:
            work = root / layout
            work.mkdir()
            one = run(work, "one", 1, order, layout)
            two = run(work, "two", 2, order, layout)
            checkpoint = two.with_name("noh_wall.205.chk.h5")
            resumed = [run(work, "two_to_one", 1, order, layout, checkpoint)]
            if args.three:
                resumed.append(run(work, "two_to_three", 3, order, layout, checkpoint))
            subprocess.run([compare, str(order), layout, one, two, checkpoint, *resumed],
                           check=True, env=env, timeout=30)
            if order == 2:
                run(work, "output_disabled", 1, order, layout, output=False)
                run(work, "wrong_order", 2, 1, layout, checkpoint, reject=True)

    if args.work:
        args.work.mkdir()
        suite(args.work.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="noh_wall_") as tmp:
            suite(Path(tmp))


if __name__ == "__main__":
    main()
