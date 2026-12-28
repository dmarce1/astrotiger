#!/usr/bin/env python3
"""Verify periodic mixed-leaf acoustic propagation and HPX restart."""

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
    parser.add_argument("--case", required=True,
                        choices=("acoustic_left", "acoustic_right", "acoustic_standing"))
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--one", default="")
    parser.add_argument("--three")
    parser.add_argument("--work", type=Path, help="retain outputs in a new directory")
    args = parser.parse_args()
    case = args.case
    fixed = case == "acoustic_standing"
    split = 631 if fixed else 313
    # The stationary crest is narrower here to place the two-owner cut on
    # a coarse/fine interface. It need not move after the first regrid.
    threshold = 0.96 if fixed else 0.5
    driver = str(args.driver.resolve())
    compare = str(args.compare.resolve())
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def run(work, label, sites, order, layout, restart=None, *, silent=False, reject=None, problem=case):
        folder = work / label
        folder.mkdir()
        command = shlex.split(launch[sites]) + [
            driver, "--hpx:threads=1", "--hpx:use-process-mask", "--hpx:ini=hpx.parcel.mpi.enable=1",
            f"--hpx:localities={sites}", f"--run.problem={problem}", "--grid.cellsPerAxis=128",
            f"--grid.order={order}", "--hydro.integrator=rk", "--run.finalTime=1",
            f"--amr.layout={layout}", "--amr.levels=2", "--amr.ratio=2",
            f"--amr.threshold={threshold}", "--amr.subcycle=false", "--amr.regridInterval=4",
            f"--amr.distributed={str(sites > 1).lower()}", f"--checkpoint.interval={split}",
            f"--output.enabled={str(not silent).lower()}"]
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
        if (int(row["sites"]), int(row["nx"]), int(row["order"]), float(row["t"])) != (sites, 128, order, 1):
            raise RuntimeError(f"wrong run {label}")
        for field in ("stage_bytes", "stage_packets", "peak_ghost_cells"):
            if (int(row[field]) > 0) != (sites > 1):
                raise RuntimeError(f"wrong remote traffic {label} {field}")
        steps = int(row["steps"]) - (split if restart else 0)
        if int(row["remote_seam_faces"]) != (steps if sites > 1 else 0):
            raise RuntimeError(f"wrong periodic seam count in {label}")
        mixed_seams = int(row["remote_mixed_seam_faces"])
        if not 0 <= mixed_seams <= min(int(row["remote_cf_faces"]), int(row["remote_seam_faces"])):
            raise RuntimeError("inconsistent remote mixed seam count")
        if label == "two":
            if int(row["remote_cf_faces"]) <= 0 or int(row["migrated"]) <= 0:
                raise RuntimeError("missing remote mixed work or migration")
            if not fixed and not mixed_seams:
                raise RuntimeError("moving wave never crossed a remote mixed seam")
        for field in ("updates", "regrids", "refined", "mixed_faces", "rho_min", "p_min", "peak_field_bytes"):
            if not 0 < float(row[field]) < math.inf:
                raise RuntimeError(f"invalid {field} in {label}")
        for field in ("mass_error", "energy_error", "momentum_error"):
            if not abs(float(row[field])) < 5.e-13:
                raise RuntimeError(f"bad {field} in {label}")
        if float(row["boundary_mass"]) != 0 or float(row["boundary_energy"]) != 0:
            raise RuntimeError("physical boundary flux on periodic wave")
        tolerance = 2.e-9 if fixed else 5.e-9 if order == 2 else 1.e-7
        if not (0 <= float(row["rho_l1"]) < tolerance and 0 <= float(row["velocity_l1"]) < tolerance
                and 0 <= float(row["pressure_linf"]) < (5.e-8 if order == 2 else 2.e-7)
                and abs(float(row["phase_error"])) < 0.002
                and abs(float(row["amplitude_loss"])) < (0.002 if fixed or order == 2 else 0.1)):
            raise RuntimeError("poor acoustic wave accuracy")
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
            subprocess.run([compare, case, str(order), layout, serial, full, saved, *resumed],
                           env=env, check=True, timeout=60)
            if order == 2:
                run(work, "silent", 1, order, layout, saved, silent=True)
                other = "acoustic_left" if case == "acoustic_right" else "acoustic_right"
                run(work, "wrong_profile", 2, order, layout, saved, problem=other, reject="problem mismatch")
                bad = work / "physical.h5"
                subprocess.run([compare, "--physical", saved, bad], env=env, check=True, timeout=30)
                run(work, "wrong_topology", 2, order, layout, bad, reject=f"{case} checkpoint physical_axes_mask")

    if args.work:
        args.work.mkdir()
        suite(args.work.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix=f"{case}_") as tmp:
            suite(Path(tmp))


if __name__ == "__main__":
    main()
