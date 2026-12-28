#!/usr/bin/env python3
"""Check mixed 3D FV1 tubes against analytic budgets and serial output."""

import argparse
import csv
import filecmp
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


# Native final times. W12 (W14 for blasts) cuts both a coarse/fine x
# interface and a periodic transverse interface across the two owners.
CASES = {
    "double_rarefaction": (12, 0.15, 1.4, 1.0, 0.0),
    "shu_osher": (12, 1.8, 1.4, 10.0, -5.0),
    "interacting_blasts": (14, 0.038, 1.4, 1.0, 0.0),
    "leblanc": (12, 6.0, 5 / 3, 9.0, 0.0),
    "noh_wall": (12, 0.6, 5 / 3, 1.0, 0.0),
}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def close(x, y):
    require(math.isclose(x, y, rel_tol=2e-11, abs_tol=2e-11), f"{x} != {y}")


def initial(case):
    # Physical integrals in the entire cubic domain, including both
    # transverse lengths for the nonunit Shu-Osher and LeBlanc cubes.
    if case == "shu_osher":
        rho, u, p = 27 / 7, (20 / 9) * math.sqrt(1.4), 31 / 3
        wave = 9 + 0.04 * (math.cos(-20) - math.cos(25))
        return (100 * (rho + wave), 100 * ((p + 9) / 0.4 + 0.5 * rho * u * u), 100 * rho * u)
    if case == "leblanc":
        return 81 * (3 + 6e-3), 81 * (0.3 + 6e-10), 0
    if case == "interacting_blasts":
        return 1, (100 + 0.008 + 10) / 0.4, 0
    if case == "noh_wall":
        return 1, 0.5 + 1.5e-6, -1
    return 1, 3, 0


def inspect(case, path, stats):
    width, end, gamma, length, x0 = CASES[case]
    rows = set()
    planes = {}
    weighted = [[], [], []]
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            q = {k: float(v) for k, v in row.items()}
            require(all(map(math.isfinite, q.values())), "nonfinite cell")
            level = int(q["level"])
            require(level in (0, 1), "invalid level")
            n = width << level
            dx = length / n
            close(q["time"], end)
            close(q["dx"], dx)
            index = []
            for axis in "xyz":
                a = (q[axis] - (x0 if axis == "x" else 0)) / dx
                i = math.floor(a)
                require(0 <= i < n, "cell outside domain")
                close(a, i + 0.5)
                index.append(i)
            key = (level, *index)
            require(key not in rows, "duplicate cell")
            rows.add(key)
            fields = tuple(q[f] for f in ("rho", "vx", "vy", "vz", "p", "energy", "tau"))
            require(planes.setdefault((level, index[0]), fields) == fields, "transverse mismatch")
            require(min(q["rho"], q["p"], q["tau"]) > 0 and q["vy"] == q["vz"] == 0, "bad cell")
            for acc, value in zip(weighted, (q["rho"], q["energy"], q["rho"] * q["vx"])):
                acc.append(value * dx ** 3)
    coverage = [0] * (2 * width)
    for level, i in planes:
        stride = 2 >> level
        for k in range(i * stride, (i + 1) * stride):
            coverage[k] += 1
    require(min(coverage) == max(coverage) == 1, "overlap or gap")
    require(len(rows) == stats["cells"] == sum((width << l) ** 2 for l, _ in planes), "missing cells")
    require(0 < stats["fine_cells"] < len(rows), "no coarse/fine transition")
    close(stats["gamma"], gamma)
    for field, acc, start in zip(("mass", "energy", "momentum"), weighted, initial(case)):
        value = math.fsum(acc)
        close(value, stats[field])
        close(value, start + stats["left_" + field] - stats["right_" + field])
    if case == "noh_wall":
        close(stats["mass"], 1 + end)
        close(stats["inlet_momentum"], end * (1 + 1e-6))
        require(stats["wall_impulse"] > 0 and stats["left_mass"] == stats["left_energy"] == 0, "wall")
    if case == "interacting_blasts":
        for side in ("left", "right"):
            require(stats[side + "_mass"] == stats[side + "_energy"] == 0, "wall leakage")
            require(stats[side + "_momentum"] > 0, "missing wall pressure")
    if case == "double_rarefaction":
        require(stats["symmetry_l1"] < 1e-11 and stats["p_center"] < 0.4, "expansion")
    if case in ("leblanc", "noh_wall", "double_rarefaction"):
        require(stats["rho_l1"] > 0 and stats["pressure_linf"] > 0, "missing reference errors")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True)
    args = parser.parse_args()
    driver = str(args.driver.resolve())
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0")

    def run(root, case, sites, silent=False):
        width, end, gamma, _, _ = CASES[case]
        if silent:
            width = 16
            end = 0.0001
        name = case + "_3d"
        problem = name if sites == 1 else name.replace("_", "-")
        folder = root / (case + ("_silent" if silent else str(sites)))
        folder.mkdir()
        command = shlex.split(args.launcher) if sites > 1 else []
        command += [driver, "--hpx:threads=1", "--hpx:use-process-mask"]
        if sites > 1:
            command += ["--hpx:ini=hpx.parcel.mpi.enable=1", "--hpx:localities=2"]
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

    with tempfile.TemporaryDirectory(prefix="volume_tubes_") as tmp:
        root = Path(tmp)
        for case in CASES:
            serial, a = run(root, case, 1)
            parallel, b = run(root, case, 2)
            require(filecmp.cmp(serial, parallel, shallow=False), f"{case} owner field mismatch")
            for field in ("steps", "mass", "energy", "momentum", "tau_uses", "retries",
                          "left_mass", "right_mass", "left_energy", "right_energy",
                          "left_momentum", "right_momentum"):
                require(a[field] == b[field], f"{case} changed {field}")
            inspect(case, parallel, b)
            run(root, case, 2, silent=True)
            print("PASS", case, flush=True)


if __name__ == "__main__":
    main()
