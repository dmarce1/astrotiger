#!/usr/bin/env python3
"""Check mixed planar FV1 against analytic budgets and serial output."""

import argparse
import csv
import filecmp
import hashlib
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


# Each Morton cut puts coarse/fine faces across owners at these widths, B2.
CASES = {
    "implosion": (10, 2.5, 1.4, 0.3),
    "noh": (10, 0.6, 5 / 3, 1.0),
    "rayleigh_taylor": (12, 5.0, 5 / 3, 1.0),
}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def close(x, y, tol=2e-11):
    require(math.isclose(x, y, rel_tol=tol, abs_tol=tol), f"{x} != {y}")


def inspect(case, path, stats):
    width, end, gamma, length = CASES[case]
    rows = {}
    covered = set()
    conserved = [[], [], [], []]
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        expected = "time,x,y,rho,vx,vy,p,energy,tau,specific_internal_energy,using_tau"
        if case == "noh":
            expected += ",rho_reference,vx_reference,vy_reference,p_reference"
        require(reader.fieldnames == (expected + ",level,dx").split(","), reader.fieldnames)
        for row in reader:
            q = {k: float(v) for k, v in row.items()}
            require(all(map(math.isfinite, q.values())), "nonfinite cell")
            level = int(q["level"])
            require(q["level"] == level and level in (0, 1), "invalid level")
            n = width << level
            dx = length / n
            close(q["time"], end)
            close(q["dx"], dx)
            i, j = (math.floor(q[axis] / dx) for axis in "xy")
            for k, axis in zip((i, j), "xy"):
                require(0 <= k < n, "cell outside domain")
                close(q[axis], (k + 0.5) * dx)
            scale = 2 >> level
            for a in range(scale):
                for b in range(scale):
                    fine = i * scale + a, j * scale + b
                    require(fine not in covered, "overlapping leaves")
                    covered.add(fine)
            rows[level, i, j] = q
            rho = q["rho"]
            require(min(rho, q["p"], q["tau"]) > 0 and q["using_tau"] in (0, 1), "inadmissible cell")
            close(q["specific_internal_energy"], q["p"] / ((gamma - 1) * rho))
            for values, v in zip(conserved, (rho*q["vx"], rho*q["vy"], rho, q["energy"])):
                values.append(dx * dx * v)
    require(len(covered) == 4 * width**2 and len(rows) == stats["cells"], "incomplete square")
    require(sum(level for level, _, _ in rows) == stats["fine_cells"], "wrong fine count")
    require(0 < stats["fine_cells"] < stats["cells"], "not mixed")
    close(stats["gamma"], gamma)
    for values, field in zip(conserved, ("mx", "my", "mass", "energy")):
        close(math.fsum(values), stats[field])
        close(stats[field + "_error"], 0)
    if case == "rayleigh_taylor":
        # Native unit square. Integrate rho=(1,2), p=2.5-.5*rho*(y-.5)
        # and vy=.0025*(1-cos(2*pi*x))*(1-cos(2*pi*y)) independently.
        close(stats["mass"], 1.5)
        close(stats["mx"], 0)
        close(stats["gravity_impulse"], -.75 * end)
        close(stats["my"], .00375 + stats["boundary_my"] + stats["gravity_impulse"])
        close(stats["energy"], 3.656260546875 + stats["work"])
        close(stats["boundary_my"], stats["y0_normal"] - stats["y1_normal"])
        for field in ("boundary_mass", "boundary_energy", "boundary_mx", "x0_normal", "x1_normal"):
            close(stats[field], 0)
        for side in ("x0", "x1", "y0", "y1"):
            close(stats[side + "_mass"], 0)
            close(stats[side + "_energy"], 0)
        require(min(stats["y0_normal"], stats["y1_normal"]) > 0, "missing wall impulse")
        kinetic = math.fsum(.5*q["rho"]*q["vy"]**2*q["dx"]**2 for q in rows.values())
        close(stats["kinetic_y"], kinetic)
        close(stats["max_abs_vy"], max(abs(q["vy"]) for q in rows.values()))
        require(kinetic > 1.0546875e-5, "vertical kinetic energy did not grow")
        require(stats["max_abs_vy"] > .01, "peak vertical velocity did not grow")
        # The interface should rise near the middle and fall at the periodic seam.
        n = 2 * width
        require(rows[1, 0, width]["rho"] > rows[1, width, width]["rho"],
                "wrong phase of the rising light fluid")
        return
    if case == "implosion":
        # Initial triangle area = .15^2/2 in a .3 square. All walls reflect.
        close(stats["mass"], .08015625)
        close(stats["energy"], .2008125)
        symmetry = math.fsum(abs(q["rho"] - rows[l, j, i]["rho"]) * (q["dx"]/length)**2
                             for (l, i, j), q in rows.items())
        close(symmetry, stats["symmetry_l1"], 1e-8)
        mass = energy = 0.
    else:
        # Four analytic inflow boundaries. Recompute independently of the
        # numerical face quadrature from the integral of 1 + t/r.
        speed = 4 * math.asinh(1) * end
        mass = speed + math.pi * end**2
        energy = .5 * mass + 2.5e-6 * speed
        close(stats["mass"], 1 + mass, 1e-9)
        close(stats["energy"], .5000015 + energy, 1e-9)
        close(stats["shock_radius_exact"], end / 3)
        require(stats["rho_max"] > 4 and stats["rho_l1"] < 3, "missing compressed core")
        error = math.fsum(abs(q["rho"] - q["rho_reference"]) * q["dx"]**2 for q in rows.values())
        close(error, stats["rho_l1"], 1e-8)
    for axis in "xy":
        for side, sign in enumerate([1, -1]):
            key = f"{axis}{side}_"
            close(stats[key + "mass"], sign * mass / 4, 1e-9)
            close(stats[key + "energy"], sign * energy / 4, 1e-9)
            require(stats[key + "normal"] > 0, "missing boundary impulse")
        close(stats[f"boundary_m{axis}"], stats[f"m{axis}"])
    for field, target in (("mass", mass), ("energy", energy)):
        close(stats["boundary_" + field], target, 1e-9)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True)
    args = parser.parse_args()
    driver = str(args.driver.resolve())
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0")

    def run(root, case, sites, silent=False):
        width, end, gamma, _ = CASES[case]
        name = case
        folder = root / (case + ("_silent" if silent else str(sites)))
        folder.mkdir()
        command = shlex.split(args.launcher) if sites > 1 else []
        command += [driver, "--hpx:threads=1", "--hpx:use-process-mask"]
        if sites > 1:
            command += ["--hpx:ini=hpx.parcel.mpi.enable=1", "--hpx:localities=2"]
        problem = case if sites == 1 else case.replace("_", "-")
        command += [f"--run.problem={problem}", f"--run.finalTime={end}", "--grid.order=1",
                    f"--grid.cellsPerAxis={width}", f"--hydro.gamma={gamma}", "--amr.layout=octree",
                    "--amr.levels=1", "--amr.ratio=2", "--amr.blockSize=2", "--amr.threshold=0.08",
                    "--amr.regridInterval=0", "--amr.subcycle=false", "--amr.partition=level",
                    f"--amr.distributed={str(sites > 1).lower()}", f"--output.enabled={str(not silent).lower()}"]
        proc = subprocess.run(command, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, timeout=90)
        require(proc.returncode == 0, f"{name} failed\n{proc.stdout}")
        rows = [line for line in proc.stdout.splitlines() if line.startswith("case=" + name + " ")]
        require(len(rows) == 1, proc.stdout)
        stats = {k: float(v) for k, v in (word.split("=", 1) for word in rows[0].split()[1:])}
        require(stats["localities"] == sites and stats["t"] == end, rows[0])
        require(stats["rho_min"] > 0 and stats["p_min"] > 0, rows[0])
        require(stats["steps"] * stats["cells"] == stats["updates"] == stats["samples"], rows[0])
        if sites > 1:
            require(0 < stats["remote_updates"] < stats["updates"], rows[0])
            require(stats["halo_bytes"] > 0 and stats["halo_buffers"] > 0, rows[0])
            require(stats["remote_cf"] > 0 if not silent else stats["remote_faces"] > 0, rows[0])
            print(rows[0], flush=True)
        else:
            require(stats["remote_cells"] == stats["halo_bytes"] == stats["halo_buffers"] == 0, rows[0])
        path = folder / (name + ".csv")
        if silent:
            require(not list(folder.iterdir()), "disabled output created files")
        else:
            require(list(folder.iterdir()) == [path], "wrong output files")
        return path, stats

    with tempfile.TemporaryDirectory(prefix="planar_fv_") as tmp:
        root = Path(tmp)
        for case in CASES:
            serial, a = run(root, case, 1)
            parallel, b = run(root, case, 2)
            require(filecmp.cmp(serial, parallel, shallow=False), f"{case} owner field mismatch")
            _, silent = run(root, case, 2, silent=True)
            traffic = {"localities", "remote_cells", "remote_updates", "remote_faces", "remote_cf",
                       "halo_bytes", "halo_buffers", "report_bytes", "report_buffers",
                       "diagnostic_bytes", "diagnostic_buffers"}
            for field in a.keys() - traffic:
                require(a[field] == b[field], f"{case} changed {field}")
                close(a[field], silent[field], 1e-8)
            require(b["report_bytes"] - silent["report_bytes"] == 40 * b["remote_cells"],
                    "unexpected remote output size")
            inspect(case, parallel, b)
            print("PASS", case, hashlib.sha256(serial.read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
