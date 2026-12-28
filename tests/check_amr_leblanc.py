#!/usr/bin/env python3
"""Check adaptive LeBlanc evolution and restart on different HPX locality counts."""

import argparse
import math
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
    parser.add_argument("--one", default="", help="optional single-locality HPX launcher")
    parser.add_argument("--work", type=Path, help="retain results in a new directory")
    args = parser.parse_args()
    driver = str(args.driver.resolve())
    compare = str(args.compare.resolve())
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def run(work, name, sites, order, layout, restart=None, *, silent=False, reject=None):
        dest = work / name
        dest.mkdir()
        command = shlex.split(launch[sites]) + [
            driver, "--hpx:threads=1", "--hpx:use-process-mask", "--hpx:ini=hpx.parcel.mpi.enable=1",
            f"--hpx:localities={sites}", "--run.problem=leblanc", "--grid.cellsPerAxis=240",
            f"--grid.order={order}", "--run.finalTime=6", f"--amr.layout={layout}",
            "--amr.levels=2", "--amr.ratio=2", "--amr.threshold=0.08", "--amr.subcycle=false",
            "--amr.regridInterval=4", f"--amr.distributed={str(sites > 1).lower()}",
            "--checkpoint.interval=823", f"--output.enabled={str(not silent).lower()}"]
        if layout == "octree":
            command.append("--amr.blockSize=4")
        if restart:
            command.append(f"--checkpoint.restart={restart}")
        if silent:
            command.append("--output.interval=17")
        proc = subprocess.run(command, cwd=dest, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, timeout=90)
        if (reject or silent) and any(dest.iterdir()):
            raise RuntimeError(f"unexpected output in {name}: {list(dest.iterdir())}")
        (dest / "run.log").write_text(proc.stdout)
        if reject:
            if proc.returncode == 0 or reject not in proc.stdout:
                raise RuntimeError(f"failed rejection {name}\n{proc.stdout}")
            print(f"PASS rejected={name} sites={sites}", flush=True)
            return
        line = next((s for s in reversed(proc.stdout.splitlines()) if "case=leblanc amr=1" in s), None)
        if proc.returncode or not line:
            raise RuntimeError(f"{name} failed or missing final diagnostics\n{proc.stdout}")
        print(name, line, flush=True)
        row = dict(field.split("=", 1) for field in line.split() if "=" in field)
        if int(row["sites"]) != sites or float(row["t"]) != 6 or int(row["order"]) != order:
            raise RuntimeError("wrong end time, order or locality count")
        for field in ["stage_bytes", "stage_packets", "remote_cf_faces"]:
            if (int(row[field]) > 0) != (sites > 1):
                raise RuntimeError(f"unexpected {field} in {name}")
        for field in ["updates", "regrids", "refined", "coarsened", "rho_min", "p_min"]:
            if not float(row[field]) > 0:
                raise RuntimeError(f"invalid {field} in {name}")
        for field in ["mass_error", "energy_error", "momentum_error"]:
            if not abs(float(row[field])) < 5.e-12:
                raise RuntimeError(f"bad {field} in {name}")
        if not math.isclose(float(row["contact_exact"]), 6.73103202835, abs_tol=1.e-10):
            raise RuntimeError("wrong contact reference")
        if not math.isclose(float(row["shock_exact"]), 7.97471017520, abs_tol=1.e-10):
            raise RuntimeError("wrong shock reference")
        if not abs(float(row["contact_x"]) - float(row["contact_exact"])) < 0.1:
            raise RuntimeError("incorrect contact position")
        if not abs(float(row["shock_x"]) - float(row["shock_exact"])) < (0.1 if order == 2 else 0.3):
            raise RuntimeError("incorrect shock position")
        return dest / "leblanc.h5"

    def suite(root):
        for order, layout in [(2, "octree"), (1, "patch")]:
            work = root / layout
            work.mkdir()
            serial = run(work, "one", 1, order, layout)
            full = run(work, "two", 2, order, layout)
            checkpoint = full.with_name("leblanc.823.chk.h5")
            resumed = [run(work, "two_to_one", 1, order, layout, checkpoint)]
            if args.three:
                resumed.append(run(work, "two_to_three", 3, order, layout, checkpoint))
            subprocess.run([compare, str(order), layout, serial, full, checkpoint, *resumed],
                           env=env, check=True, timeout=30)
            if order == 2:
                run(work, "silent", 1, order, layout, checkpoint, silent=True)
                run(work, "wrong_order", 2, 1, layout, checkpoint, reject="LeBlanc checkpoint order")
                corrupt = work / "late_error.h5"
                subprocess.run([compare, "--corrupt-last", checkpoint, corrupt],
                               env=env, check=True, timeout=30)
                run(work, "invalid_last_cell", 2, order, layout, corrupt, reject="invalid FV state")

    if args.work:
        args.work.mkdir()
        suite(args.work.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="leblanc_") as tmp:
            suite(Path(tmp))


if __name__ == "__main__":
    main()
