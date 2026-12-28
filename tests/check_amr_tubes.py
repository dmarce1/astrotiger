#!/usr/bin/env python3
"""Check HPX ownership, conservation and repartitioned restart of a 1D gas tube."""

import argparse
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


# Split away from the four-step regrid phase.
CASES = {
    "double_rarefaction": (196, 0.025, 0.15, 413),
    "interacting_blasts": (200, 0.08, 0.038, 1301),
    "shu_osher": (240, 0.04, 1.8, 733),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("compare", type=Path)
    parser.add_argument("--case", required=True, choices=CASES)
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--one", default="")
    parser.add_argument("--three")
    parser.add_argument("--work", type=Path, help="retain outputs in a new directory")
    args = parser.parse_args()
    case = args.case
    nx, threshold, end, split = CASES[case]
    driver = str(args.driver.resolve())
    compare = str(args.compare.resolve())
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def run(work, label, sites, order, layout, restart=None, *, silent=False, reject=None, problem=case):
        folder = work / label
        folder.mkdir()
        command = shlex.split(launch[sites]) + [
            driver, "--hpx:threads=1", "--hpx:use-process-mask", "--hpx:ini=hpx.parcel.mpi.enable=1",
            f"--hpx:localities={sites}", f"--run.problem={problem}", f"--grid.cellsPerAxis={nx}",
            f"--grid.order={order}", "--hydro.gamma=1.4", "--hydro.integrator=rk",
            f"--run.finalTime={CASES[problem][2]}", f"--amr.layout={layout}",
            "--amr.levels=2", "--amr.ratio=2", f"--amr.threshold={threshold}", "--amr.subcycle=false",
            "--amr.regridInterval=4", f"--amr.distributed={str(sites > 1).lower()}",
            f"--checkpoint.interval={split}", f"--output.enabled={str(not silent).lower()}"]
        if layout == "octree":
            command.append("--amr.blockSize=4")
        if restart:
            command.append(f"--checkpoint.restart={restart}")
        if silent:
            command.append("--output.interval=17")
        proc = subprocess.run(command, cwd=folder, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, timeout=120)
        if (reject or silent) and any(folder.iterdir()):
            raise RuntimeError(f"unexpected file in {folder}")
        (folder / "run.log").write_text(proc.stdout)
        if reject:
            if not proc.returncode or reject not in proc.stdout:
                raise RuntimeError(f"missing rejection {label}\n{proc.stdout}")
            print(f"PASS rejected={label} sites={sites}", flush=True)
            return
        line = next((s for s in reversed(proc.stdout.splitlines()) if f"case={case} amr=1" in s), None)
        if proc.returncode or not line:
            raise RuntimeError(f"failed {label}\n{proc.stdout}")
        print(label, line, flush=True)
        row = dict(field.split("=", 1) for field in line.split() if "=" in field)
        if (int(row["sites"]), int(row["nx"]), int(row["order"]), float(row["t"])) != (sites, nx, order, end):
            raise RuntimeError(f"wrong run {label}")
        for field in ("stage_bytes", "stage_packets", "peak_ghost_cells"):
            if (int(row[field]) > 0) != (sites > 1):
                raise RuntimeError(f"wrong remote traffic {label} {field}")
        if label == "two" and int(row["remote_cf_faces"]) <= 0:
            raise RuntimeError("no remote coarse/fine interface")
        for field in ("updates", "regrids", "refined", "coarsened", "rho_min", "p_min", "peak_field_bytes"):
            if not 0 < float(row[field]) < math.inf:
                raise RuntimeError(f"invalid {field} in {label}")
        for field in ("mass_error", "energy_error", "momentum_error"):
            if not abs(float(row[field])) < 5.e-12:
                raise RuntimeError(f"bad {field} in {label}")
        if case == "double_rarefaction":
            if not math.isclose(float(row["rho_star"]), 0.02185211820681284, rel_tol=1.e-10):
                raise RuntimeError("wrong rarefaction density")
            if not math.isclose(float(row["p_star"]), 0.001893873420054764, rel_tol=1.e-10):
                raise RuntimeError("wrong rarefaction pressure")
        return folder / f"{case}.h5"

    def suite(root):
        for order, layout in [(2, "octree"), (1, "patch")]:
            work = root / layout
            work.mkdir()
            serial = run(work, "one", 1, order, layout)
            full = run(work, "two", 2, order, layout)
            saved = full.with_name(f"{case}.{split}.chk.h5")
            resumed = [run(work, "two_to_one", 1, order, layout, saved)]
            if args.three:
                resumed.append(run(work, "two_to_three", 3, order, layout, saved))
            subprocess.run([compare, case, str(order), layout, str(nx), str(threshold), str(end),
                            str(split), serial, full, saved, *resumed], env=env, check=True, timeout=90)
            if order == 2:
                run(work, "silent", 1, order, layout, saved, silent=True)
                run(work, "wrong_order", 2, 1, layout, saved, reject=f"{case} checkpoint order")
                other = "interacting_blasts" if case == "double_rarefaction" else "double_rarefaction"
                run(work, "wrong_problem", 2, order, layout, saved, problem=other, reject="problem mismatch")

    if args.work:
        args.work.mkdir()
        suite(args.work.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix=f"{case}_") as tmp:
            suite(Path(tmp))


if __name__ == "__main__":
    main()
