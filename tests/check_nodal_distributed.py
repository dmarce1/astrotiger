"""Check Q3 Sod on one and multiple HPX localities, including cold restarts."""

import argparse
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

from check_nodal_driver import check, check_steps


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("compare", type=Path)
    parser.add_argument("--one", default="", help="optional single-locality wrapper")
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--three", help="optional three-locality HPX launcher")
    parser.add_argument("--extended", action="store_true", help="also check deeper grids, ratio 3 and the other Euler problems")
    parser.add_argument("--work", type=Path, help="retain results in a new directory")
    args = parser.parse_args()
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    driver, compare = str(args.driver.resolve()), str(args.compare.resolve())
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1")

    def case(root, method, subcycle, *, fixed=False, levels=1, ratio=2):
        stepping = "subcycle" if subcycle else "synchronized"
        end = "0.025" if method == "rk" else "0.006"
        label = f"{method}_{stepping}_l{levels}_r{ratio}" + ("_fixed" if fixed else "")
        folder = root / label
        folder.mkdir()
        # Fixed layouts have no intermediate IO barriers. The evolving
        # layout saves a complete checkpoint at the second synchronization.
        split = 2
        common = ["--hpx:threads=1", "--hpx:use-process-mask", "--run.problem=sod",
                  "--hydro.reconstruction=nodal", f"--hydro.integrator={method}",
                  "--grid.cellsPerAxis=28", "--amr.layout=octree", "--amr.blockSize=2",
                  f"--amr.levels={levels}", f"--amr.ratio={ratio}", f"--run.finalTime={end}",
                  f"--amr.regridInterval={0 if fixed else 1}", "--output.interval=0",
                  f"--checkpoint.interval={1000000 if fixed else split}"]

        def run(name, sites, batch=1, resume=None):
            output = folder / name
            output.mkdir()
            cmd = shlex.split(launch[sites]) + [driver, *common]
            # Exercise the default for serial refined runs as well as the explicit flag.
            if sites > 1 or not subcycle:
                cmd.append(f"--amr.subcycle={str(subcycle).lower()}")
            if sites > 1:
                cmd += ["--hpx:ini=hpx.parcel.mpi.enable=1", f"--hpx:localities={sites}",
                        "--amr.distributed=true", f"--amr.batchCycles={batch}"]
            if resume:
                cmd.append(f"--checkpoint.restart={resume / f'X.{split}.chk.h5'}")
            proc = subprocess.run(cmd, cwd=output, env=env, text=True, timeout=120,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if args.work:
                (output / "run.log").write_text(proc.stdout)
            message = f"{label}/{name}\n{proc.stdout}"
            check(proc.returncode == 0, message)
            row = dict(re.findall(r"([.\w]+)=(\S+)", proc.stdout))
            for key, value in dict(layout="octree", stepping=stepping, width=28, order=4,
                                   ratio=ratio, finest_level=levels, integrator=method,
                                   nodal_bounds="cubic", surface="hllc", subcell="llf").items():
                check(row.get(key) == str(value), f"Wrong {key} in {message}")
            check(row.get("hydro.reconstruction") == "nodal", message)
            start = split if resume else 0
            check_steps(row, 10 if method == "rk" else 1, start=start)
            steps = int(row["steps"])
            count = steps - start
            check(steps > split and 0 < int(row["limited"]) < int(row["interfaces"]), message)
            check(int(row["mixed_subfaces"]) > 0 and 28**2 < int(row["cells"]) <
                  (28 * ratio**levels)**2, message)
            check(int(row["fine_steps"]) == count * (ratio**levels if subcycle else 1), message)
            check(abs(float(row["mass"]) - 0.5625) < 1.e-12 and
                  abs(float(row["energy"]) - 0.825) < 1.e-12, message)
            if fixed:
                check(int(row["layout_changes"]) == 0, message)
            elif method == "rk" and not resume:
                check(int(row["layout_changes"]) > 0, message)
            remote = int(row["remote_mixed_subfaces"])
            check(0 <= remote <= int(row["mixed_subfaces"]), message)
            if sites > 1:
                if sites == 3 or not resume:
                    check(remote > 0, message)
                check(int(row["localities"]) == sites, message)
                for key in ("bytes", "packets", "transfer_bytes", "transfer_packets"):
                    check(int(row[key]) > 0, f"Missing {key} in {message}")
                limit = batch if fixed else 1
                check(int(row["batches"]) == (count + limit - 1) // limit, message)
            else:
                check(remote == 0 and int(row["localities"]) == 1, message)
                for key in ("bytes", "packets", "transfer_bytes", "transfer_packets"):
                    check(int(row.get(key, 0)) == 0, message)
            check((output / f"X.{steps}.chk.h5").is_file() and
                  (output / f"X.{steps}.silo").is_file(), message)
            if not fixed and not resume:
                check((output / f"X.{split}.chk.h5").is_file(), message)
            print(f"{label}/{name} sites={sites} steps={steps} fine_steps={row['fine_steps']} "
                  f"updates={row['cell_updates']} changes={row['layout_changes']} "
                  f"batches={row.get('batches', 0)} bytes={row.get('bytes', 0)} "
                  f"remote_mixed={row['remote_mixed_subfaces']} "
                  f"transfer_bytes={row.get('transfer_bytes', 0)}", flush=True)
            return output, row

        def verify(actual, reference, restart=False):
            output, row = actual
            other, expected = reference
            keys = ["steps", "cells", "patches"]
            if not restart:
                keys += ["fine_steps", "cell_updates", "layout_changes", "mixed_subfaces",
                         "interfaces", "limited"]
            for key in keys:
                check(row[key] == expected[key], f"{label}/{output.name} {key} differs")
            # The checker reads Silo in cwd and compares every checkpoint
            # node to the second directory, independent of the solver.
            subprocess.run([compare, "amr", row["steps"], str(other), end], cwd=output,
                           env=env, check=True, timeout=60)

        two = run("two", 2)
        if fixed:
            batched = run("batched", 2, batch=4)
            verify(batched, two)
            verify(two, batched)
            check(int(batched[1]["batches"]) < int(two[1]["batches"]), label)
            check(int(batched[1]["transfer_bytes"]) < int(two[1]["transfer_bytes"]), label)
        else:
            one = run("one", 1)
            verify(two, one)
            verify(one, two)
            if subcycle:
                verify(run("one_to_two", 2, resume=one[0]), one, restart=True)
            else:
                verify(run("two_to_one", 1, resume=two[0]), one, restart=True)
            if args.three:
                verify(run("two_to_three", 3, resume=two[0]), one, restart=True)
        print(f"PASS {label} bitwise checkpoints, Silo and conserved integrals", flush=True)

    def smoke(root, method, *, idle=False):
        # In the single-block case the second site participates in votes
        # with zero local cells. Clustered patches exercise non-square boxes.
        width = 4 if idle else 36
        args2 = ["--amr.layout=octree", "--amr.blockSize=4"] if idle else [
            "--amr.layout=patch", "--amr.levels=1", "--amr.ratio=3", "--amr.regridInterval=0"]
        cmd = shlex.split(launch[2]) + [driver, "--hpx:threads=1", "--hpx:use-process-mask",
            "--hpx:ini=hpx.parcel.mpi.enable=1", "--hpx:localities=2", "--run.problem=sod",
            "--hydro.reconstruction=nodal", f"--hydro.integrator={method}",
            f"--grid.cellsPerAxis={width}", "--amr.distributed=true", "--run.finalTime=0.0001",
            "--output.enabled=false", *args2]
        proc = subprocess.run(cmd, cwd=root, env=env, text=True, timeout=90,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        check(proc.returncode == 0, proc.stdout)
        row = dict(re.findall(r"([.\w]+)=(\S+)", proc.stdout))
        check_steps(row, 10 if method == "rk" else 1)
        check(int(row["localities"]) == 2 and int(row["transfer_packets"]) > 0, proc.stdout)
        if idle:
            check(int(row["patches"]) == 1 and int(row["bytes"]) == 0, proc.stdout)
        else:
            check(int(row["bytes"]) > 0 and int(row["remote_mixed_subfaces"]) > 0, proc.stdout)
            check(int(row["fine_steps"]) == 3 * int(row["steps"]), proc.stdout)
        print(f"PASS {method} {row['layout']} patches={row['patches']} "
              f"remote_mixed={row['remote_mixed_subfaces']}", flush=True)

    def profile(root, problem, method):
        end = "0.008" if problem == "sedov" else "0.007"
        common = [driver, "--hpx:threads=1", "--hpx:use-process-mask", f"--run.problem={problem}",
                  "--hydro.reconstruction=nodal", f"--hydro.integrator={method}",
                  "--grid.cellsPerAxis=20", "--amr.layout=octree", "--amr.blockSize=2",
                  "--amr.levels=1", "--amr.threshold=0.025", "--amr.regridInterval=2",
                  f"--run.finalTime={end}", "--output.enabled=false"]
        def solve(sites):
            cmd = shlex.split(launch[sites]) + common
            if sites > 1:
                cmd += ["--hpx:ini=hpx.parcel.mpi.enable=1", f"--hpx:localities={sites}",
                        "--amr.distributed=true"]
            proc = subprocess.run(cmd, cwd=root, env=env, text=True, timeout=90,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            check(proc.returncode == 0, proc.stdout)
            row = dict(re.findall(r"([.\w]+)=(\S+)", proc.stdout))
            check_steps(row, 10 if method == "rk" else 1)
            check(int(row["localities"]) == sites and int(row["limited"]) > 0, proc.stdout)
            check(int(row["fine_steps"]) > int(row["steps"]), proc.stdout)
            if sites == 3:
                check(int(row["remote_mixed_subfaces"]) > 0, proc.stdout)
            if problem == "sedov":
                check(int(row["layout_changes"]) > 0, proc.stdout)
            return row

        one, other = solve(1), solve(3 if args.three else 2)
        for key in ("steps", "fine_steps", "cell_updates", "mixed_subfaces", "layout_changes",
                    "limited", "interfaces", "rescales", "fallbacks", "retries", "min_density",
                    "min_pressure", "min_tau", "min_fv_pressure", "mass", "energy"):
            check(one[key] == other[key], (problem, method, key, one, other))
        print(f"PASS {problem} {method} limiter and conservation diagnostics", flush=True)

    def suite(root):
        smoke(root, "rk", idle=True)
        smoke(root, "ader")
        for method in ("rk", "ader"):
            for subcycle in (False, True):
                case(root, method, subcycle)
            case(root, method, True, fixed=True)
        if args.extended:
            case(root, "rk", True, fixed=True, levels=2)
            case(root, "ader", True, fixed=True, ratio=3)
            for problem in ("sedov", "kelvin_helmholtz", "gresho"):
                for method in ("rk", "ader"):
                    profile(root, problem, method)

    if args.work:
        args.work.mkdir()
        suite(args.work.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="nodal_distributed_") as directory:
            suite(Path(directory).resolve())


if __name__ == "__main__":
    main()
