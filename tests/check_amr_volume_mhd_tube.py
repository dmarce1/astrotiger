#!/usr/bin/env python3
"""Physical FV1 MHD tubes on a static octree, including the two HPX owners."""

import argparse
import csv
import filecmp
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


CASES = {"brio_wu_3d": (2., .08), "ryu_jones_2a_3d": (5 / 3, .2)}
FIELDS = ("mx", "my", "mz", "mass", "energy", "Bx", "By", "Bz")


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def close(x, y, tol=2e-11):
    require(math.isclose(x, y, rel_tol=tol, abs_tol=tol), f"{x} != {y}")


def state(gamma, rho, vx, vy, vz, p, bx, by, bz):
    magnetic = .5 * (bx * bx + by * by + bz * bz)
    kinetic = .5 * rho * (vx * vx + vy * vy + vz * vz)
    energy = kinetic + magnetic + p / (gamma - 1)
    return (rho * vx, rho * vy, rho * vz, rho, energy, bx, by, bz)


def flux(u, gamma):
    mx, my, mz, rho, energy, bx, by, bz = u
    magnetic = .5 * (bx * bx + by * by + bz * bz)
    kinetic = .5 * (mx * mx + my * my + mz * mz) / rho
    total = magnetic + (gamma - 1) * (energy - magnetic - kinetic)
    v = mx / rho
    return (v * mx - bx * bx + total, v * my - bx * by, v * mz - bx * bz, mx,
            (energy + total) * v - bx * (bx * mx + by * my + bz * mz) / rho,
            0, by * v - my * bx / rho, bz * v - mz * bx / rho)


def density(lo, hi, t):
    # Ryu & Jones Fig. 2a, cell means across the seven wave fronts.
    speeds = (-.9578398051857641, .1437284727692484, .2596910625605303, .5753833154690522,
              .9021239815679085, 1.0274524286197264, 2.2637875353410326)
    rho = (1.08, 1.490336998007926, 1.490336998007926, 1.634299500314723,
           1.473453156107264, 1.308950705708654, 1.308950705708654, 1.)
    edges = [0., *(.5 + s * t for s in speeds), 1.]
    return sum(r * max(0., min(hi, b) - max(lo, a))
               for r, a, b in zip(rho, edges, edges[1:])) / (hi - lo)


def inspect(name, path, stats):
    gamma, end = CASES[name]
    ryu = name == "ryu_jones_2a_3d"
    if ryu:
        b = .5 / math.sqrt(math.pi)
        left = state(gamma, 1.08, 1.2, .01, .5, .95, 2*b, 3.6*b, 2*b)
        right = state(gamma, 1., 0., 0., 0., 1., 2*b, 4*b, 2*b)
    else:
        left = state(gamma, 1., 0., 0., 0., 1., .75, 1., 0.)
        right = state(gamma, .125, 0., 0., 0., .1, .75, -1., 0.)
    close(stats["gamma"], gamma)
    require(stats["nx"] == stats["ny"] == stats["nz"] == 12, "wrong domain")
    require(stats["cells"] == 5760 and stats["fine_cells"] == 4608, "wrong mixed grid")
    require(stats["t"] == end and stats["steps"] > 1, "incomplete evolution")
    require(stats["divB_max"] < 1e-10 and stats["bx_error"] < 1e-11 and stats["psi_max"] == 0,
            "magnetic constraint")
    seen = set()
    profiles = {}
    totals = [0.] * 8
    magnetic = kinetic = error = 0.
    rho = pressure = math.inf
    with path.open() as stream:
        for row in csv.DictReader(stream):
            q = {k: float(v) for k, v in row.items()}
            require(all(map(math.isfinite, q.values())), "nonfinite field")
            require(q["rho"] > 0 and q["p"] > 0, "invalid physical cell")
            close(q["time"], end)
            close(q["Bx"], left[5])
            n = 24 if 1/3 < q["x"] < 2/3 else 12
            h = 1. / n
            close(q["h"], h)
            cell = tuple(math.floor(n * q[k]) for k in "xyz")
            require((n, cell) not in seen, "repeated cell")
            seen.add((n, cell))
            for k, i in zip("xyz", cell):
                require(0 <= i < n, "cell outside cube")
                close(q[k], (i + .5) * h)
            u = state(gamma, *(q[k] for k in ("rho", "vx", "vy", "vz", "p", "Bx", "By", "Bz")))
            close(u[4], q["E"])
            base = profiles.setdefault((n, cell[0]), u)
            for f, v in enumerate(u):
                close(v, base[f])
                totals[f] += h**3 * v
            rho = min(rho, u[3])
            pressure = min(pressure, q["p"])
            magnetic += h**3 * .5 * sum(v*v for v in u[5:])
            kinetic += h**3 * .5 * sum(v*v for v in u[:3]) / u[3]
            if ryu:
                ref = density(q["x"] - h/2, q["x"] + h/2, end)
                close(q["rho_ref"], ref)
                error += h**3 * abs(q["rho"] - ref)
    require(len(seen) == 5760 and len(profiles) == 16, "incomplete 3D coverage")
    close(rho, stats["min_rho"])
    close(pressure, stats["min_p"])
    close(magnetic, stats["magnetic_energy"])
    close(kinetic, stats["kinetic_energy"])
    close(totals[4] - magnetic - kinetic, stats["thermal_energy"])
    if ryu:
        close(error, stats["rho_l1"])
    for i, key in enumerate(FIELDS):
        low, high = stats["x0_" + key], stats["x1_" + key]
        if ryu:
            close(low, end * flux(left, gamma)[i])
            close(high, end * flux(right, gamma)[i])
        close(totals[i], stats[key])
        close(totals[i], .5 * (left[i] + right[i]) + low - high)
        close(stats[key + "_error"], 0)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True)
    args = parser.parse_args()
    driver = str(args.driver.resolve())

    def run(folder, name, sites, output):
        folder.mkdir()
        gamma, end = CASES[name]
        cmd = shlex.split(args.launcher) if sites > 1 else []
        cmd += [driver, "--hpx:threads=1", "--hpx:use-process-mask"]
        if sites > 1:
            cmd += ["--hpx:ini=hpx.parcel.mpi.enable=1", "--hpx:localities=2"]
        problem = name if sites == 1 else name.replace("_", "-")
        cmd += [f"--run.problem={problem}", f"--run.finalTime={end}", "--grid.order=1",
                "--grid.cellsPerAxis=12", f"--hydro.gamma={gamma}", "--amr.layout=octree",
                "--amr.levels=1", "--amr.ratio=2", "--amr.blockSize=2", "--amr.threshold=0.08",
                "--amr.regridInterval=0", "--amr.subcycle=false", "--amr.partition=level",
                f"--amr.distributed={str(sites > 1).lower()}", f"--output.enabled={str(output).lower()}"]
        proc = subprocess.run(cmd, cwd=folder, env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0"),
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
        rows = [line for line in proc.stdout.splitlines() if line.startswith("case=" + name + " ")]
        require(proc.returncode == 0 and len(rows) == 1, proc.stdout)
        s = {k: float(v) for k, v in (word.split("=") for word in rows[0].split()[1:])}
        require(all(map(math.isfinite, s.values())), "nonfinite diagnostic")
        require(s["localities"] == sites and s["cells"] * s["steps"] == s["updates"], rows[0])
        if sites > 1:
            require(0 < s["remote_updates"] == s["remote_cells"] * s["steps"] < s["updates"], rows[0])
            require(s["remote_cf"] > 0 and s["remote_transverse"] > 0 and s["halo_bytes"] > 0, rows[0])
            require(s["halo_buffers"] == 2*s["steps"] and s["report_buffers"] == 1, rows[0])
        else:
            require(s["remote_cells"] == s["halo_bytes"] == s["halo_buffers"] == 0, rows[0])
        path = folder / (name + ".csv")
        require(list(folder.iterdir()) == ([path] if output else []), "incorrect output")
        return path, s

    with tempfile.TemporaryDirectory(prefix="volume_tubes_") as root:
        for name in CASES:
            one, a = run(Path(root) / (name + "_1"), name, 1, True)
            two, b = run(Path(root) / (name + "_2"), name, 2, True)
            _, silent = run(Path(root) / (name + "_silent"), name, 2, False)
            require(filecmp.cmp(one, two, shallow=False), "owner field mismatch")
            for key in a:
                if key != "report_bytes":
                    require(silent[key] == b[key], f"silent changed {key}")
                if not key.startswith(("remote", "halo", "report", "setup", "localities")):
                    require(a[key] == b[key], f"owner changed {key}")
            close(b["report_bytes"] - silent["report_bytes"], 64*b["remote_cells"])
            inspect(name, two, b)
            print("PASS", name, "cells", int(b["cells"]), "remote_cf", int(b["remote_cf"]), flush=True)


if __name__ == "__main__":
    main()
