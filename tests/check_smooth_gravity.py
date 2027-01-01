"""Check smooth isolated benchmarks, including volume-weighted AMR reductions."""

import argparse
import csv
import math
import os
from pathlib import Path
import subprocess
import tempfile


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def oblate_midpoint_mass(n, adaptive):
    # Enumerate the positive octant independently. The refined cube ends at
    # 1/4, so the two midpoint lattices do not tile the body at one spacing.
    def octant(lo, h):
        for i in range(n//2):
            for j in range(n//2):
                for k in range(n//2):
                    if max(i, j, k) < lo:
                        continue
                    ij = (i+.5)**2 + (j+.5)**2
                    m2 = (h/(3/8))**2 * (ij + (k+.5)**2/.19)
                    yield h**3 * max(0., 1-m2)**6
    total = math.fsum(octant(n//4 if adaptive else 0, 1/n))
    if adaptive:
        total += math.fsum(octant(0, .5/n))
    return 8 * (15015/1024) * total


def verify(csv_path, name, summary, adaptive, n):
    oblate = name.startswith("maclaurin")
    single = "_single" in name
    direction = (1/3, 2/3, 2/3) if "_oblique" in name else (1, 0, 0)
    masses = [0., 0.]
    num_phi = den_phi = num_g = den_g = 0.
    h0 = 1/n
    # Ratios eliminate the unknown discrete normalization of each component.
    scale = [None, None]
    a = 3/8
    c = a * math.sqrt(.19)
    count = 0
    with csv_path.open() as stream:
        for row in csv.DictReader(stream):
            count += 1
            h = float(row["h"]) if adaptive else h0
            dv = h**3
            x = tuple(float(row[d]) for d in "xyz")
            rho = float(row["rho"])
            if oblate:
                m2 = (x[0]**2+x[1]**2)/a**2 + (x[2]/c)**2
                expected = (15015/1024) * max(0., 1-m2)**6
                require(abs(rho-expected) < 1.e-13, (name, x, rho, expected))
                masses[0] += rho*dv
            else:
                for k, center in enumerate((1,) if single else (1, -2)):
                    r2 = sum((8*v-center*d)**2 for v, d in zip(x, direction))
                    if r2 < 1:
                        q6 = (1-r2)**6
                        if scale[k] is None or q6 > scale[k][1]:
                            scale[k] = (rho/q6, q6)
                        require(math.isclose(rho, scale[k][0]*q6, rel_tol=2.e-11, abs_tol=2.e-12),
                                (name, x, rho, scale[k]))
                        masses[k] += rho*dv
                        break
                else:
                    require(rho == 0., (name, x, rho))
            phi = float(row["phi"])
            exact = float(row["phi_exact"])
            num_phi += dv*(phi-exact)**2
            den_phi += dv*exact**2
            for d in ("gx", "gy", "gz"):
                exact = float(row[d+"_exact"])
                num_g += dv*(float(row[d])-exact)**2
                den_g += dv*exact**2
    require(count == (15*n**3//8 if adaptive else n**3), (name, count))
    if oblate:
        require(math.isclose(masses[0], oblate_midpoint_mass(n, adaptive), rel_tol=1.e-11), masses)
        # The W16 mixed mesh has a 0.134% midpoint bias. Check convergence
        # towards the continuum integral separately on the finer lattice.
        if not adaptive or n >= 32:
            require(math.isclose(masses[0], 4*math.pi*a*a*c/3, rel_tol=.001), masses)
    else:
        require(abs(masses[0]-2) < 1.e-11 and abs(masses[1]-(0 if single else 1)) < 1.e-11, masses)
    if adaptive:
        require(summary["field"] == "auxiliary" and summary["localities"] == "1", summary)
        for key in ("grid_mass", "mass"):
            require(abs(float(summary[key])-sum(masses)) < 1.e-11, (key, summary))
    for key, measured in (("phi", math.sqrt(num_phi/den_phi)), ("g", math.sqrt(num_g/den_g))):
        reference = float(summary[key+"_relative_l2"])
        require(0 < measured < .5 and math.isclose(measured, reference,
                rel_tol=1.e-11 if adaptive else 6.e-9), (name, key, measured, reference))
    require(0 <= float(summary["residual"]) < 1.e-10, summary)
    print(name, n, "adaptive" if adaptive else "uniform", "OK")


def exercise(driver, problem, adaptive, n):
    with tempfile.TemporaryDirectory() as folder:
        args = [str(driver), "--hpx:threads=1", "--hpx:use-process-mask",
                "--run.problem="+problem, "--run.mode=smooth", f"--grid.cellsPerAxis={n}",
                "--grid.order=2", "--grid.boxLength=1", "--gravity.multipoleDegree=8",
                "--output.enabled=true"]
        if adaptive:
            args.extend(["--amr.levels=1", "--amr.layout=octree", "--amr.threshold=0.5",
                         "--amr.blockSize=4", "--amr.ratio=2", "--amr.partition=level",
                         "--amr.subcycle=false", "--amr.regridInterval=0"])
        log = subprocess.run(args, cwd=folder, env=dict(os.environ, OCTOII_CUDA="0"),
                             text=True, check=True, stdout=subprocess.PIPE, timeout=90).stdout
        reports = [dict(s.split("=", 1) for s in line.split() if "=" in s)
                   for line in log.splitlines() if line.startswith("case=")]
        suffixes = ("_single", "_oblique", "") if problem == "binary_potential" else ("",)
        names = [problem+s+"_smooth" for s in suffixes]
        require([r["case"] for r in reports] == names, log)
        for name, report in zip(names, reports):
            path = Path(folder)/(name+("_amr_rank0" if adaptive else "")+".csv")
            verify(path, name, report, adaptive, n)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--adaptive", action="store_true")
    opts = parser.parse_args()
    for case in ("binary_potential", "maclaurin_spheroid"):
        exercise(opts.driver.resolve(), case, opts.adaptive, 16)
    if opts.adaptive:
        exercise(opts.driver.resolve(), "maclaurin_spheroid", True, 32)
