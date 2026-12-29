#!/usr/bin/env python3
"""Independent periodic CT budgets, geometry and physical profile checks."""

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
from check_amr_volume_mhd_tube import FIELDS, close, require, state

OT = "orszag_tang_3d"
OBLIQUE = "mhd_blast_3d"
AXIAL = "mhd_blast_axis_3d"
SHEET = "current_sheet_3d"
CASES = {OT: .5, OBLIQUE: .2, AXIAL: .2, SHEET: 10.}
WIDTH = 12
GAMMA = 5 / 3


def refined(name, x):
    if name == SHEET:
        return 1/6 < x < 1/3 or 2/3 < x < 5/6
    return 1/3 < x < 2/3


def initial(name):
    """Integrate the published data with the native center or 4^3 midpoint rule."""
    b2 = 1 / (4 * math.pi)
    if name == OT:
        # Pizzocchero & Tassi, Eq. 5.21, https://arxiv.org/abs/1905.13722
        # The scaled magnetic field has z modes. Average squared *point*
        # fields, before restricting Bx. Only x has nonuniform quadrature.
        sx2 = 0.
        for i in range(WIDTH):
            count = 8 if refined(name, (i + .5)/WIDTH) else 4
            for j in range(count):
                x = (i + (j + .5)/count) / WIDTH
                sx2 += math.sin(2 * math.pi * x)**2 / (count * WIDTH)
        mass = 25 / (36 * math.pi)
        kinetic = .5 * mass * (.5 + sx2)
        magnetic = .5 * b2 * (.875 + 1.25*sx2)
        energy = 5 / (12 * math.pi) / (GAMMA - 1) + kinetic + magnetic
        return (0., 0., 0., mass, energy, 0., 0., 0.)
    if name == SHEET:
        # The two reversals enclose half the box. The kinetic energy
        # of vx=.1 sin(2 pi y) cos(2 pi z) uses both transverse averages.
        energy = .05*b2 / (GAMMA - 1) + .5*b2 + .5*.01/4
        return (0., 0., 0., 1., energy, 0., 0., 0.)
    # Matsumoto et al. Appendix D, https://arxiv.org/abs/2008.08984 .
    # The r < .1 sphere lies entirely in the fine slab. Count midpoints,
    # not cell centers, and distinguish the two unit field orientations.
    n = 8*WIDTH
    r2 = [((i+.5)/n - .5)**2 for i in range(n) if abs((i+.5)/n - .5) < .1]
    hot = sum(x + y + z < .01 for x in r2 for y in r2 for z in r2)
    energy = .5 + (.1 + 9.9*hot/n**3) / (GAMMA - 1)
    field = (1., 0., 0.) if name == AXIAL else (1/math.sqrt(3),)*3
    return (0., 0., 0., 1., energy, *field)


def inspect(name, path, s):
    require(s["dimensions"] == 3 and s["order"] == 1 and s["nx"] == s["ny"] == s["nz"] == WIDTH,
            "wrong domain or scheme")
    require(s["cells"] == 5760 and s["fine_cells"] == 4608, "unexpected mixed hierarchy")
    require(s["t"] == CASES[name] and s["steps"] > 1, "incorrect endpoint")
    require(s["divB_max"] < 1.e-10 and s["psi_max"] == 0 and s["bx_error"] < 1.e-10,
            "CT constraint violation")
    close(s["gamma"], GAMMA)
    fields = [0.]*8
    magnetic = kinetic = angular = abs_bx = max_vz = 0.
    rho_min = p_min = math.inf
    seen = set()
    mirror = {}
    z_mode = 0.
    with path.open() as stream:
        for row in csv.DictReader(stream):
            q = {k: float(v) for k, v in row.items()}
            require(all(map(math.isfinite, q.values())), "nonfinite field")
            close(q["time"], CASES[name])
            n = WIDTH * (2 if refined(name, q["x"]) else 1)
            h = 1/n
            close(q["h"], h)
            cell = tuple(math.floor(n * q[k]) for k in "xyz")
            require((n, cell) not in seen, "overlapping leaves")
            seen.add((n, cell))
            for k, i in zip("xyz", cell):
                require(0 <= i < n, "cell outside box")
                close(q[k], (i + .5)*h)
            require(q["rho"] > 0 and q["p"] > 0, "inadmissible state")
            rho_min, p_min = min(rho_min, q["rho"]), min(p_min, q["p"])
            u = state(GAMMA, *(q[k] for k in ("rho", "vx", "vy", "vz", "p", "Bx", "By", "Bz")))
            close(u[4], q["E"])
            for i, v in enumerate(u):
                fields[i] += h**3 * v
            pm = .5 * sum(b*b for b in u[5:])
            magnetic += h**3 * pm
            kinetic += h**3 * .5 * sum(m*m for m in u[:3]) / u[3]
            angular += h**3 * ((q["x"]-.5)*u[1] - (q["y"]-.5)*u[0])
            abs_bx += h**3 * abs(u[5])
            max_vz = max(max_vz, abs(q["vz"]))
            if name in (OBLIQUE, AXIAL):
                # The x-only refinement preserves y/z interchange.
                i, j, k = cell
                if j != k:
                    key = (n, i, min(j, k), max(j, k))
                    values = (q["rho"], q["p"], pm)
                    if key in mirror:
                        for a, b in zip(mirror.pop(key), values):
                            close(a, b, 2.e-10)
                    else:
                        mirror[key] = values
            if name == OT:
                z_mode += h**3 * q["Bx"] * math.sin(2 * math.pi * q["z"])
    require(len(seen) == s["cells"] and not mirror, "missing leaf or symmetry partner")
    close(s["min_rho"], rho_min)
    close(s["min_p"], p_min)
    close(s["magnetic_energy"], magnetic)
    close(s["kinetic_energy"], kinetic)
    close(s["thermal_energy"], fields[4] - magnetic - kinetic)
    close(s["Lz"], angular)
    close(s["mean_abs_Bx"], abs_bx)
    close(s["max_abs_vz"], max_vz)
    require(max_vz > 1.e-8, "no z response")
    if name == OT:
        require(abs(z_mode) > 1.e-6, "missing z-dependent Orszag-Tang field")
    if name == SHEET:
        # Gardiner & Stone, section 5.5, https://arxiv.org/abs/astro-ph/0501557
        require(abs_bx > 1.e-8 and magnetic < .5/(4*math.pi), "inert current sheet")
    if name in (OBLIQUE, AXIAL):
        require(rho_min < .9, "blast cavity did not form")
    expected = initial(name)
    for key, actual, start in zip(FIELDS, fields, expected):
        close(s["x0_" + key], 0.)
        close(s["x1_" + key], 0.)
        close(s["initial_" + key], start)
        close(s[key], actual)
        close(s[key + "_error"], 0.)
        if key.startswith("B"):
            # Flux through a periodic cut is conserved. At a hanging face
            # the two tangential cell centers do not align.
            close(s["cut_" + key], start)
            close(s["offset_" + key], actual - start)
        else:
            close(actual, start)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--three", help="optional three-locality launcher")
    args = parser.parse_args()
    driver = str(args.driver.resolve())

    def run(folder, name, sites, output):
        folder.mkdir()
        cmd = shlex.split(args.three if sites == 3 else args.launcher) if sites > 1 else []
        cmd += [driver, "--hpx:threads=1", "--hpx:use-process-mask"]
        if sites > 1:
            cmd += ["--hpx:ini=hpx.parcel.mpi.enable=1", f"--hpx:localities={sites}"]
        key = name.replace("_", "-") if sites == 2 else name
        cmd += [f"--run.problem={key}", f"--run.finalTime={CASES[name]}", "--grid.order=1",
                f"--grid.cellsPerAxis={WIDTH}", "--amr.layout=octree", "--amr.levels=1",
                "--amr.ratio=2", "--amr.blockSize=2", "--amr.threshold=0.08",
                "--amr.regridInterval=0", "--amr.subcycle=false", "--amr.partition=level",
                f"--amr.distributed={str(sites > 1).lower()}", f"--output.enabled={str(output).lower()}"]
        proc = subprocess.run(cmd, cwd=folder, env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0"),
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        rows = [line for line in proc.stdout.splitlines() if line.startswith("case=" + name + " ")]
        require(proc.returncode == 0 and len(rows) == 1, proc.stdout)
        s = {k: float(v) for k, v in (word.split("=") for word in rows[0].split()[1:])}
        require(all(map(math.isfinite, s.values())), "nonfinite diagnostic")
        require(s["localities"] == sites and s["updates"] == s["cells"] * s["steps"], rows[0])
        require(s["seam_faces"] == WIDTH**2, "missing periodic seam")
        if sites == 1:
            require(s["remote_cells"] == s["remote_faces"] == s["halo_bytes"] == s["halo_buffers"] == 0,
                    "unexpected serial halo")
        else:
            require(0 < s["remote_updates"] == s["remote_cells"] * s["steps"] < s["updates"], rows[0])
            require(s["remote_cf"] > 0 and s["remote_transverse"] > 0 and s["remote_seam"] > 0, rows[0])
            require(s["halo_bytes"] > 0 and s["halo_buffers"] >= 2*s["steps"] and
                    s["setup_bytes"] > 0 and s["setup_buffers"] >= 2 and s["report_buffers"] == sites-1, rows[0])
        path = folder / (name + ".csv")
        require(list(folder.iterdir()) == ([path] if output else []), "output policy")
        return path, s

    with tempfile.TemporaryDirectory(prefix="periodic_ct_") as root:
        for name in CASES:
            one, a = run(Path(root) / (name + "_1"), name, 1, True)
            inspect(name, one, a)
            for n in ([2, 3] if args.three else [2]):
                many, b = run(Path(root) / f"{name}_{n}", name, n, True)
                require(filecmp.cmp(one, many, shallow=False), "locality-dependent fields")
                for key in a:
                    if not key.startswith(("remote", "halo", "report", "setup", "localities")):
                        require(a[key] == b[key], f"localities changed {key}")
                if n == 2:
                    _, silent = run(Path(root) / (name + "_silent"), name, n, False)
                    for key in b:
                        if key != "report_bytes":
                            require(silent[key] == b[key], f"silent changed {key}")
                    close(b["report_bytes"] - silent["report_bytes"], 64*b["remote_cells"])
                print("PASS", name, n, "sites", " ".join(k + "=" + str(b[k]) for k in
                    ("steps", "remote_cells", "remote_faces", "remote_cf", "remote_seam", "halo_bytes",
                     "halo_buffers", "report_bytes", "divB_max", "min_p", "min_rho", "max_abs_vz",
                     "magnetic_energy", "mean_abs_Bx")), "max residual",
                    max(abs(a[k + "_error"]) for k in FIELDS), flush=True)


if __name__ == "__main__":
    main()
