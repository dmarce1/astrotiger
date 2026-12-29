#!/usr/bin/env python3
"""FV1 on the physical line. Reuse the independent 3D benchmark formulas."""

import argparse
import csv
import filecmp
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from check_amr_volume_mhd_tube import FIELDS, close, density, flux, require, state

CASES = {"brio_wu": (2., .08), "ryu_jones_2a": (5 / 3, .2)}


def inspect(name, path, stats):
    gamma, end = CASES[name]
    ryu = name == "ryu_jones_2a"
    if ryu:
        b = .5 / math.sqrt(math.pi)
        left = state(gamma, 1.08, 1.2, .01, .5, .95, 2*b, 3.6*b, 2*b)
        right = state(gamma, 1., 0., 0., 0., 1., 2*b, 4*b, 2*b)
    else:
        left = state(gamma, 1., 0., 0., 0., 1., .75, 1., 0.)
        right = state(gamma, .125, 0., 0., 0., .1, .75, -1., 0.)
    close(stats["gamma"], gamma)
    require(stats["nx"] == 64 and stats["dimensions"] == 1 and stats["order"] == 1, "wrong line")
    require(stats["cells"] == 68 and stats["fine_cells"] == 8, "wrong mixed grid")
    require(stats["t"] == end and stats["steps"] > 1, "incomplete evolution")
    require(stats["divB_max"] == stats["bx_error"] == stats["psi_max"] == 0, "magnetic constraint")
    totals = [0.] * 8
    magnetic = kinetic = error = 0.
    rho_min = p_min = math.inf
    x = 0.
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == 68, "invalid leaf count")
    for row in rows:
        q = {key: float(value) for key, value in row.items()}
        require(all(map(math.isfinite, q.values())), "nonfinite field")
        h = 1/128 if 7/16 <= x < .5 else 1/64
        require(q["h"] == h and q["x"] == x + h/2 and q["time"] == end, "wrong geometry or time")
        rho, p = q["rho"], q["p"]
        require(rho > 0 and p > 0 and q["Bx"] == left[5], "nonphysical mean")
        rho_min, p_min = min(rho, rho_min), min(p, p_min)
        u = state(gamma, rho, q["vx"], q["vy"], q["vz"], p, q["Bx"], q["By"], q["Bz"])
        close(q["E"], u[4])
        if ryu:
            ref = density(x, x+h, end)
            close(q["rho_ref"], ref)
            error += h * abs(rho-ref)
        else:
            require(q["vz"] == q["Bz"] == 0, "Brio-Wu left the plane")
        magnetic += .5 * h * sum(b*b for b in u[5:])
        kinetic += .5 * h * sum(m*m for m in u[:3]) / rho
        for i, v in enumerate(u):
            totals[i] += h*v
        x += h
    close(x, 1.)
    close(stats["min_rho"], rho_min)
    close(stats["min_p"], p_min)
    close(stats["magnetic_energy"], magnetic)
    close(stats["kinetic_energy"], kinetic)
    close(stats["thermal_energy"], totals[4] - magnetic - kinetic)
    if ryu:
        close(stats["rho_l1"], error)
        require(error < .06, "Ryu-Jones density profile")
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
                "--grid.cellsPerAxis=64", f"--hydro.gamma={gamma}", "--amr.layout=octree",
                "--amr.levels=1", "--amr.ratio=2", "--amr.blockSize=4", "--amr.threshold=0.08",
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
            require(s["remote_cf"] == s["remote_faces"] == 1 and s["remote_cells"] == 32, rows[0])
            require(s["halo_bytes"] == 112*s["steps"], "expected only seven evolving fields per trace")
            require(s["halo_buffers"] == 2*s["steps"] and s["report_buffers"] == 1, rows[0])
        else:
            require(s["remote_cells"] == s["halo_bytes"] == s["halo_buffers"] == 0, rows[0])
        path = folder / (name + ".csv")
        require(list(folder.iterdir()) == ([path] if output else []), "incorrect output")
        return path, s

    with tempfile.TemporaryDirectory(prefix="mhd_tubes_") as root:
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
            require(b["report_bytes"] == (32 + 1)*7*8, "unexpected full report packet")
            record = 12 if name == "ryu_jones_2a" else 11
            require(silent["report_bytes"] == (8*record + 7)*8, "unexpected silent report packet")
            inspect(name, two, b)
            print("PASS", name, "cells", int(b["cells"]), "remote_cf", int(b["remote_cf"]),
                  "steps", int(b["steps"]), "min_p", b["min_p"], "rho_l1", b.get("rho_l1"),
                  "worst budget error", max(abs(b[key+"_error"]) for key in FIELDS), flush=True)


if __name__ == "__main__":
    main()
