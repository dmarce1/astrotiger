"""Cold restart the adaptive Q3 Sod driver in both owner-count directions."""

import argparse
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def require(ok, context):
    if not ok:
        raise RuntimeError(context)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--single", default="")
    parser.add_argument("--launcher", required=True)
    args = parser.parse_args()
    driver = str(args.driver.resolve())
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1")

    def run(folder, sites, resume):
        command = shlex.split(args.single if sites == 1 else args.launcher)
        command += [driver, "--hpx:threads=1", "--hpx:use-process-mask",
                    f"--folder={folder}", f"--sites={sites}"]
        if sites == 2:
            command += ["--hpx:ini=hpx.parcel.mpi.enable=1", "--hpx:localities=2"]
        if resume:
            command.append("--resume")
        proc = subprocess.run(command, cwd=folder, env=env, text=True, timeout=150,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        require(proc.returncode == 0, proc.stdout)
        rows = {}
        for block in proc.stdout.split("case=")[1:]:
            label = block.splitlines()[0]
            method, policy = label.split("_")
            bounded = int(policy) >= 2
            row = dict(re.findall(r"([.\w]+)=(\S+)", block))
            expect = dict(localities=sites, stepping="subcycle", finest_level=1, ratio=2,
                          stages=10 if method == "rk" else 1, surface="hllc",
                          subcell="hllc" if int(policy) % 2 else "llf",
                          nodal_bounds="bounded_cubic" if bounded else "cubic",
                          compared=int(resume or sites != 1))
            require(all(row[k] == str(v) for k, v in expect.items()), block)
            steps = int(row["steps"])
            require(steps == int(row["cycles"]) > 2, block)
            require(int(row["fine_steps"]) == 2 * (steps - 2 * resume), block)
            require(0 < int(row["limited"]) < int(row["interfaces"]), block)
            require(int(row["mixed_subfaces"]) > 0, block)
            require(int(row["interfaces"]) == 24 * int(row["cell_updates"]) * int(row["stages"]), block)
            for key in ("bytes", "packets", "transfer_bytes", "transfer_packets"):
                require((int(row[key]) > 0) == (sites == 2), block)
            if sites == 2:
                require(int(row["remote_mixed_subfaces"]) > 0, block)
            if method == "rk":
                require(int(row["layout_changes"]) > 0, block)
            require(label not in rows, block)
            rows[label] = row
            keys = ("subcell", "nodal_bounds", "cycles", "layout_changes", "remote_mixed_subfaces",
                    "bytes", "packets", "values", "compared", "px", "py", "mass_err", "energy_err",
                    "tau_err", "rho", "pressure", "tau", "min_density", "min_pressure", "min_tau",
                    "bound_cuts", "bound_repairs", "bound_failures", "shortfall", "retries")
            print(f"cold case={label} sites={sites} resume={int(resume)}",
                  " ".join(f"{k}={row[k]}" for k in keys if k in row), flush=True)
        require(set(rows) == {f"{m}_{p}" for p in range(4) for m in ("rk", "ader")}, proc.stdout)
        return rows

    with tempfile.TemporaryDirectory(prefix="nodal_cold_") as tmp:
        folder = Path(tmp)
        full = run(folder, 1, False)
        distributed = run(folder, 2, False)
        to_two = run(folder, 2, True)
        to_one = run(folder, 1, True)
        for method in ("rk", "ader"):
            # A shared LLF implementation under two labels would also be
            # perfectly reproducible. Check the actual original cubic controls.
            require(full[method + "_0"]["pressure"] != full[method + "_1"]["pressure"], method)
        for label, reference in full.items():
            require(all(rows[label]["cycles"] == reference["cycles"]
                        for rows in (distributed, to_two, to_one)), label)
            for a, b in ((reference, distributed[label]), (to_two[label], to_one[label])):
                for key in ("values", "layout_changes", "mixed_subfaces", "cell_updates", "limited",
                            "interfaces", "retries", "min_density", "min_pressure", "min_tau",
                            "bound_cuts", "bound_repairs", "bound_failures", "shortfall"):
                    require(a.get(key) == b.get(key), (label, key, a, b))
            if int(label[-1]) >= 2:
                for row in (reference, to_one[label]):
                    require(0 <= float(row["shortfall"]) < 1.e-13, (label, row))
                    for key, bound in (("rho", .125), ("pressure", .1), ("tau", .15**.6),
                                       ("min_density", .125), ("min_pressure", .1), ("min_tau", .15**.6)):
                        require(float(row[key]) >= bound - 1.e-13, (label, key, row))


if __name__ == "__main__":
    main()
