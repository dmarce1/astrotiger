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


# The Morton cuts cross coarse/fine faces at these widths and block sizes.
CASES = {
    "keplerian_disk": (12, 6.3302505361864325, 5 / 3, 5.),
    "double_mach": (16, 0.2, 1.4, 1.0),
    "implosion": (10, 2.5, 1.4, 0.3),
    "noh": (10, 0.6, 5 / 3, 1.0),
    "rayleigh_taylor": (12, 5.0, 5 / 3, 1.0),
}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def close(x, y, tol=2e-11):
    require(math.isclose(x, y, rel_tol=tol, abs_tol=tol), f"{x} != {y}")


def inspect_disk(rows, stats):
    """Independently rebuild the softened disk and its orbital diagnostics.

    Hopkins (2015), sec. 4.2.4 and Figs. 6–8 (arXiv:1409.7395) discusses
    rapid diffusion on Cartesian grids. In this FV1 control at one orbit,
    W12 B2 retained only 30% of initial angular momentum. W64 B4 retained
    87%, but peak pressure error rose from 0.408 to 1.658. The tests check
    accounting and reproducibility. A positive state need not stay cold.
    """
    initial = [0.] * 4
    angular = angular0 = density = speed = pressure = circular = annulus = 0.
    for q in rows.values():
        x, y, h = q["x"], q["y"], q["dx"]
        area = h * h
        r = math.sqrt(x*x + y*y)
        omega = (r*r + .01)**(-.75)
        rho0 = .01 + ((2*r)**3 if r < .5 else (1 + (r-2)/.1)**(-3) if r > 2 else 1.)
        vx0, vy0 = -y*omega, x*omega
        close(q["r"], r)
        close(q["circular_velocity"], r*omega)
        close(q["rho_reference"], rho0)
        close(q["vx_reference"], vx0)
        close(q["vy_reference"], vy0)
        close(q["p_reference"], 1.e-6)
        energy = 1.5e-6 + .5*rho0*(vx0*vx0 + vy0*vy0)
        for j, value in enumerate((rho0*vx0, rho0*vy0, rho0, energy)):
            initial[j] += area*value
        l = x*q["vy"] - y*q["vx"]
        close(q["specific_angular_momentum"], l)
        angular += area*q["rho"]*l
        angular0 += area*rho0*r*r*omega
        density += area*abs(q["rho"] - rho0)
        speed += area*math.hypot(q["vx"] - vx0, q["vy"] - vy0)
        pressure = max(pressure, abs(q["p"] - 1.e-6))
        if abs(r - 1) <= max(.1, h/2) and r > 0:
            annulus += area
            circular += area*abs(l/r - r*omega)
    for field, before, source in zip(("mx", "my", "mass", "energy"), initial,
                                     ("gravity_impulse_x", "gravity_impulse_y", None, "work")):
        close(stats[field], before + stats["boundary_" + field] + (stats[source] if source else 0))
    for field in ("mass", "energy"):
        net = sum(stats[f"{a}0_{field}"] - stats[f"{a}1_{field}"] for a in "xy")
        close(stats["boundary_" + field], net)
    close(stats["angular_momentum"], angular)
    close(stats["angular_change"], angular - angular0)
    close(stats["rho_l1"], density / 25)
    close(stats["velocity_l1"], speed / 25)
    close(stats["pressure_linf"], pressure)
    require(annulus > 0, "empty circular orbit sample")
    close(stats["circular_speed_l1"], circular / annulus)
    print(f"Keplerian retained angular fraction {angular/angular0:.7g}, "
          f"speed error {circular/annulus:.7g}, peak pressure error {pressure:.7g}", flush=True)


def inspect(case, path, stats):
    width, end, gamma, length = CASES[case]
    origin = -2.5 if case == "keplerian_disk" else 0.
    aspect = 4 if case == "double_mach" else 1
    require(stats["nx"] == aspect * width and stats["ny"] == width, "wrong aspect ratio")
    rows = {}
    covered = set()
    conserved = [[], [], [], []]
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        expected = "time,x,y,rho,vx,vy,p,energy,tau,specific_internal_energy,using_tau"
        if case in ("noh", "keplerian_disk"):
            expected += ",rho_reference,vx_reference,vy_reference,p_reference"
        if case == "keplerian_disk":
            expected += ",r,specific_angular_momentum,circular_velocity"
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
            i, j = (math.floor((q[axis] - origin) / dx) for axis in "xy")
            for k, axis, size in zip((i, j), "xy", (aspect * n, n)):
                require(0 <= k < size, "cell outside domain")
                close(q[axis], origin + (k + 0.5) * dx)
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
    require(len(covered) == 4 * aspect * width**2 and len(rows) == stats["cells"], "incomplete domain")
    require(sum(level for level, _, _ in rows) == stats["fine_cells"], "wrong fine count")
    require(0 < stats["fine_cells"] < stats["cells"], "not mixed")
    close(stats["gamma"], gamma)
    for values, field in zip(conserved, ("mx", "my", "mass", "energy")):
        close(math.fsum(values), stats[field])
        close(stats[field + "_error"], 0)
    if case == "keplerian_disk":
        inspect_disk(rows, stats)
        return
    if case == "double_mach":
        # Woodward & Colella (1984), IVc. The shocked area at t=0
        # is the integral of x=1/6+y/sqrt(3), without cell sampling.
        area = 1/6 + 0.5/math.sqrt(3)
        energy = 701/6/(gamma-1) + 4*8.25**2
        initial = {"mx": 33*math.sqrt(3)*area, "my": -33*area,
                   "mass": 8*area + 1.4*(4-area),
                   "energy": energy*area + (4-area)/(gamma-1)}
        for field, value in initial.items():
            close(stats[field], value + stats["boundary_" + field])
        for field in ("mass", "energy"):
            balance = math.fsum(stats[f"{a}0_{field}"] - stats[f"{a}1_{field}"] for a in "xy")
            close(balance, stats["boundary_" + field])
            require(stats["x0_" + field] > 0 > stats["y0_" + field] and stats["y1_" + field] < 0,
                    "unexpected open boundary flux")
        close(stats["work"], 0)
        close(stats["shock_top_x"], 1/6 + (1 + 20*end)/math.sqrt(3))
        # The pressure front has moved beyond the first unit square.
        wall = [q for (_, _, j), q in rows.items() if j == 0]
        require(max(q["p"] for q in wall if 1.5 < q["x"] < 2) > 10 and
                max(q["p"] for q in wall if q["x"] > 3.75) < 2, "lost wall shock")
        return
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
        block = 8 if case == "double_mach" else 2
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
                    "--amr.levels=1", "--amr.ratio=2", f"--amr.blockSize={block}", "--amr.threshold=0.08",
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
