#!/usr/bin/env python3
"""Check the 3D physical FV driver, six flux budgets and full HPX output."""

import argparse
import csv
import filecmp
import itertools
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


W = 10
CASES = {"implosion_3d": (0.025, 1.4, 0.3), "noh_3d": (0.12, 5 / 3, 1.0),
         "rayleigh_taylor_3d": (0.1, 5 / 3, 1.0), "double_mach_3d": (0.02, 1.4, 1.0)}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def close(x, y, rel=2e-11):
    require(math.isclose(x, y, abs_tol=2e-11, rel_tol=rel), f"{x} != {y}")


def inspect(name, path, stats):
    noh = name == "noh_3d"
    rt = name == "rayleigh_taylor_3d"
    mach = name == "double_mach_3d"
    aspect = 4 if mach else 1
    require((stats["nx"], stats["ny"], stats["nz"]) == (aspect * W, W, W), "wrong domain")
    _, gamma, length = CASES[name]
    close(stats["gamma"], gamma)
    cells = {}
    fine = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            u = {k: float(v) for k, v in row.items()}
            require(all(map(math.isfinite, u.values())), "nonfinite cell")
            require(min(u["rho"], u["p"], u["tau"]) > 0, "nonphysical cell")
            require(u["level"] in (0, 1), "bad level")
            level = int(u["level"])
            n = W << level
            dx = length / n
            close(u["time"], stats["t"])
            close(u["dx"], dx)
            close(u["specific_internal_energy"], u["p"] / ((gamma - 1) * u["rho"]))
            x = tuple(math.floor(u[k] / dx) for k in "xyz")
            for k, i in zip("xyz", x):
                require(0 <= i < (aspect if k == "x" else 1) * n, "cell outside box")
                close(u[k], (i + 0.5) * dx)
            # Test the initial cuts independently of the mesh builder.
            tile = tuple((i >> level) // 2 * 2 for i in x)
            if mach:
                left, bottom, _ = tile
                split = (left <= W / 6 + (bottom + 2) / math.sqrt(3) and
                         left + 2 >= W / 6 + bottom / math.sqrt(3))
            elif rt:
                split = tile[1] <= W / 2 <= tile[1] + 2
            elif noh:
                d2 = sum(max(0, abs(i + 1 - W / 2) - 1) ** 2 for i in tile)
                split = d2 < (W / 5) ** 2
            else:
                split = sum(tile) < W / 2
            require(level == split, "wrong static refinement")
            cells[level, x] = u
            stride = 2 >> level
            for q in itertools.product(*(range(i * stride, (i + 1) * stride) for i in x)):
                require(q not in fine, "overlapping leaves")
                fine[q] = u["rho"]
    require(len(fine) == aspect * (2 * W) ** 3, "uncovered volume")
    require(len(cells) == stats["cells"], "cell count")
    require(0 < sum(l for l, _ in cells) == stats["fine_cells"] < len(cells), "not mixed")
    jump = max(abs(v - fine[i, j, k - 1]) for (i, j, k), v in fine.items() if k)
    close(jump, stats["max_z_density_jump"], 1e-8)
    close(max(abs(u["vz"]) for u in cells.values()), stats["max_abs_vz"], 1e-8)
    if mach:
        require(jump == stats["max_abs_vz"] == 0, "spurious transverse flow")
        for (level, (i, j, _)), u in cells.items():
            base = cells[level, (i, j, 0)]
            require(all(u[k] == base[k] for k in u if k != "z"), "different Mach slices")
    else:
        require(jump > 0 and stats["max_abs_vz"] > 0, "missing transverse variation")

    def integral(value):
        return math.fsum(value(u) * u["dx"]**3 for u in cells.values())

    mass = integral(lambda u: u["rho"])
    energy = integral(lambda u: u["energy"])
    close(mass, stats["mass"])
    close(energy, stats["energy"])
    # Integral of the shocked area x < 1/6 + y/sqrt(3), extruded to depth 1.
    shocked = 1 / 6 + 0.5 / math.sqrt(3)
    for axis in "xyz":
        momentum = integral(lambda u: u["rho"] * u["v" + axis])
        close(momentum, stats["m" + axis])
        source = 0.00375 + stats["gravity_impulse"] if rt and axis == "y" else 0
        if mach:
            source = shocked * {"x": 33 * math.sqrt(3), "y": -33, "z": 0}[axis]
        close(momentum, stats["boundary_m" + axis] + source)
        for side in "01":
            key = axis + side
            if (rt and axis != "y") or (mach and axis == "z"):
                require(stats[key + "_normal"] == 0, "periodic boundary impulse")
            else:
                require(stats[key + "_normal"] > 0, "missing normal impulse")
            for field in ("mass", "energy"):
                flux = stats[key + "_" + field]
                if noh:
                    require((1 - 2 * int(side)) * flux > 0, "wrong inflow direction")
                    close(flux, -stats[axis + str(1 - int(side)) + "_" + field])
                elif mach and axis != "z":
                    if axis == "y":
                        require(flux < 0, "wrong lower or upper cut direction")
                    elif not int(side):
                        require(flux > 0, "missing postshock inflow")
                else:
                    require(flux == 0, "leaking wall or periodic face")
    for field in ("mass", "energy"):
        net = math.fsum(stats[a + "0_" + field] - stats[a + "1_" + field] for a in "xyz")
        close(net, stats["boundary_" + field])
        close(stats[field + "_error"], 0)
    if mach:
        close(stats["shock_top_x"], 1 / 6 + (1 + 20 * stats["t"]) / math.sqrt(3))
        close(stats["work"], 0)
        close(mass, 5.6 + 6.6 * shocked + stats["boundary_mass"])
        post_energy = (701 / 6) / (gamma - 1) + 4 * 8.25**2
        close(energy, (4 - shocked) / (gamma - 1) + shocked * post_energy + stats["boundary_energy"])
    elif rt:
        # Native initial mode is 0.0025 times three (1 - cos) factors.
        # Their means are 1 and their squared means are 3/2. Reflection
        # about y=1/2 weights each half equally despite the density jump.
        initial = 2.4375 / (gamma - 1) + 0.5 * 0.0025**2 * 1.5**4
        close(mass, 1.5)
        close(stats["boundary_my"], stats["y0_normal"] - stats["y1_normal"])
        close(stats["gravity_impulse"], -0.75 * stats["t"])
        close(energy, initial + stats["work"])
        close(max(abs(u["vy"]) for u in cells.values()), stats["max_abs_vy"])
        close(integral(lambda u: 0.5 * u["rho"] * u["vy"]**2), stats["kinetic_y"])
        require(stats["kinetic_y"] > 0 and stats["work"] != 0, "inactive gravity or perturbation")
    elif noh:
        close(mass, 1 + stats["boundary_mass"])
        close(energy, 0.5 + 1.5e-6 + stats["boundary_energy"])
        close(stats["shock_radius_exact"], stats["t"] / 3, 1e-8)
        close(integral(lambda u: abs(u["rho"] - u["rho_reference"])), stats["rho_l1"], 1e-8)
        close(integral(lambda u: math.hypot(*(u[v] - u[v + "_reference"] for v in ("vx", "vy", "vz")))),
              stats["velocity_l1"], 1e-8)
        close(max(abs(u["p"] - u["p_reference"]) for u in cells.values()), stats["pressure_linf"], 1e-8)
    else:
        close(mass, length**3 * (47 + 0.125) / 48)
        close(energy, length**3 * (47 + 0.14) / 48 / (gamma - 1))
        mismatch = math.fsum(abs(v - fine[q]) for (i, j, k), v in fine.items()
                             for q in [(j, i, k), (k, j, i), (i, k, j)])
        close(mismatch / (3 * len(fine)), stats["symmetry_l1"], 1e-8)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True)
    args = parser.parse_args()
    driver = str(args.driver.resolve())
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0")

    def run(root, name, sites, silent=False):
        end, gamma, _ = CASES[name]
        folder = root / (name + ("_silent" if silent else str(sites)))
        folder.mkdir()
        command = shlex.split(args.launcher) if sites > 1 else []
        command += [driver, "--hpx:threads=1", "--hpx:use-process-mask"]
        if sites > 1:
            command += ["--hpx:ini=hpx.parcel.mpi.enable=1", "--hpx:localities=2"]
        problem = name if sites == 1 else name.replace("_", "-")
        command += [f"--run.problem={problem}", f"--run.finalTime={end}", "--grid.order=1",
                    f"--grid.cellsPerAxis={W}", f"--hydro.gamma={gamma}", "--amr.layout=octree",
                    "--amr.levels=1", "--amr.ratio=2", "--amr.blockSize=2", "--amr.threshold=0.08",
                    "--amr.regridInterval=0", "--amr.subcycle=false", "--amr.partition=level",
                    f"--amr.distributed={str(sites > 1).lower()}", f"--output.enabled={str(not silent).lower()}"]
        proc = subprocess.run(command, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, timeout=90)
        require(proc.returncode == 0, f"{name} failed\n{proc.stdout}")
        rows = [line for line in proc.stdout.splitlines() if line.startswith("case=" + name + " ")]
        require(len(rows) == 1, proc.stdout)
        stats = {k: float(v) for k, v in (word.split("=", 1) for word in rows[0].split()[1:])}
        require(all(map(math.isfinite, stats.values())), "nonfinite diagnostic")
        require(stats["localities"] == sites and stats["t"] == end, rows[0])
        require(stats["steps"] > 1 and stats["rho_min"] > 0 and stats["p_min"] > 0, rows[0])
        require(stats["steps"] * stats["cells"] == stats["updates"] == stats["samples"], rows[0])
        if sites > 1:
            require(0 < stats["remote_updates"] < stats["updates"] and stats["remote_cf"] > 0, rows[0])
            require(stats["halo_bytes"] > 0 and stats["halo_buffers"] > 0, rows[0])
            require(stats["diagnostic_buffers"] > 0 and stats["report_buffers"] == 1, rows[0])
        else:
            require(stats["remote_cells"] == stats["halo_bytes"] == stats["halo_buffers"] == 0, rows[0])
        path = folder / (name + ".csv")
        require(list(folder.iterdir()) == ([] if silent else [path]), "wrong output files")
        return path, stats

    with tempfile.TemporaryDirectory(prefix="volume_physical_") as tmp:
        for name in CASES:
            one, a = run(Path(tmp), name, 1)
            two, b = run(Path(tmp), name, 2)
            _, silent = run(Path(tmp), name, 2, True)
            require(filecmp.cmp(one, two, shallow=False), f"{name} owner field mismatch")
            for key in a:
                if key != "report_bytes":
                    require(silent[key] == b[key], f"silent changed {key}")
                if key.startswith(("remote", "halo", "report", "diagnostic", "localities")):
                    continue
                if key in ("symmetry_l1", "rho_l1", "velocity_l1", "kinetic_y"):
                    close(a[key], b[key], 1e-8)
                else:
                    require(a[key] == b[key], f"owner changed {key}")
            close(b["report_bytes"] - silent["report_bytes"], b["remote_cells"] * 6 * 8)
            inspect(name, two, b)
            print("PASS", name, "cells", int(b["cells"]), "remote_cf", int(b["remote_cf"]), flush=True)


if __name__ == "__main__":
    main()
