"""Verify 3D stationary monopoles, including every leaf and remote Morton cut."""

import argparse
import csv
import filecmp
from functools import cache
import hashlib
from itertools import product
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_gaussian_fv import MEAN, average, check


CASES = ("gaussian_pulse_3d_p0", "gaussian_pulse_3d_m0", "radiation_3d_p0", "radiation_3d_m0")
RATIO = 2


@cache
def reference(i, n, width, end, coupled):
    x = (i + .5) / n
    if not coupled:
        return average(x, 1 / n), 0., 1
    # Integral of the initial cosine, followed by backward Euler in E
    # with G eliminated using the local gas + R * radiation budget.
    wave = math.sin(math.tau * (i + 1) / n) - math.sin(math.tau * i / n)
    e = 1.e-4 * (1 + .25 * wave * n / math.tau)
    budget = .01 + RATIO * e
    t, steps = 0., 0
    while t < end:
        dt = min(end - t, .6 * RATIO / (2 * width))
        k = 10 * dt / RATIO
        lo, hi = 0., budget / RATIO
        for _ in range(64):
            mid = (lo + hi) / 2
            emission = 1.e-4 * ((budget - RATIO * mid) / .01)**4
            if mid - e > k * (emission - mid):
                hi = mid
            else:
                lo = mid
        e = (lo + hi) / 2
        t += dt
        steps += 1
    return e, budget - RATIO * e, steps


def octants(coupled):
    # The selected jump thresholds split two whole x bands of parent blocks.
    split = (1, 4) if coupled else (2, 3)
    for i, j, k in product(range(6), repeat=3):
        if i in split:
            for a, b, c in product(range(2), repeat=3):
                yield (1, 4 * i + 2 * a, 4 * j + 2 * b, 4 * k + 2 * c)
        else:
            yield (0, 2 * i, 2 * j, 2 * k)


def morton(block):
    level, *lo = block
    center = [(v + 1) << (1 - level) for v in lo]
    return sum(((v >> b) & 1) << (3 * b + d) for d, v in enumerate(center) for b in range(5))


def inspect(path, width, coupled, end, work, report):
    tree = width == 12
    # Octree leaves are 2^3. The buffered patch tests have one full y-z
    # fine band and two four-cell-wide coarse end patches.
    expected = set(octants(coupled)) if tree else {(0, 0, 0, 0), (0, width - 4, 0, 0), (1, 8, 0, 0)}
    check(len(expected) == int(work["patches"]), "Patch count")
    columns = ("Hx,Hy,Hz,rho,vx,vy,vz,gas_energy" if coupled else "Fx,Fy,Fz")
    count, worst = 0, 0.
    low, high = math.inf, -math.inf
    integrals = []
    with path.open() as stream:
        rows = csv.reader(stream)
        check(next(rows) == f"x,y,z,E,{columns},level,dx".split(","), "Wrong Cartesian columns")
        while expected:
            first = next(rows)
            level = int(first[-2])
            n = width << level
            origin = tuple(round(float(v) * n - .5) for v in first[:3])
            key = (level, *origin)
            check(key in expected, f"Unexpected or repeated patch {key}")
            expected.remove(key)
            nx, ny, nz = (2, 2, 2) if tree else (n - 16 if level else 4, n, n)
            ox, oy, oz = origin
            sums = []
            for k in range(oz, oz + nz):
                for j in range(oy, oy + ny):
                    for i in range(ox, ox + nx):
                        row = first if (i, j, k) == origin else next(rows)
                        x, y, z, e, fx, fy, fz, *gas, l, h = map(float, row)
                        check(l == level and h == 1 / n and
                              (x, y, z) == ((i + .5) * h, (j + .5) * h, (k + .5) * h), "Cell coordinates")
                        check(fx == fy == fz == 0 and e > 0 and math.isfinite(e), "Isotropic state")
                        exact, heat, steps = reference(i, n, width, end, coupled)
                        check(steps == int(report["steps"]), "Wrong source clock")
                        worst = max(worst, abs(e - exact))
                        if coupled:
                            check(gas[:4] == [1., 0., 0., 0.] and len(gas) == 5 and
                                  abs(gas[-1] - heat) < 2.e-15, "Stationary gas")
                            low, high = min(low, gas[-1]), max(high, gas[-1])
                        else:
                            check(not gas, "Unexpected gas fields")
                        sums.append(h**3 * (gas[-1] + RATIO * e if coupled else e))
                        count += 1
                    integrals.append(math.fsum(sums))
                    sums.clear()
        check(next(rows, None) is None, "Excess profile rows")
    check(count == int(work["cells"]) and width**3 < count < (2 * width)**3, "Mixed 3D leaves")
    check(worst < (2.e-16 if coupled else 2.e-14), f"Radiation error {worst}")
    if coupled:
        check(low < .01 - 1.e-7 and high > .01 + 1.e-7 and int(report["steps"]) > 1,
              "Missing material exchange")
        check(float(report["momentum"]) == 0 and float(report["radiation.clightRsla"]) == RATIO,
              "Stationary diagnostics")
    total = math.fsum(integrals)
    check(abs(total - float(report["energy"])) < 2.e-14 and
          abs(total - (.01 + RATIO * 1.e-4 if coupled else MEAN)) < 2.e-14, "Volume integral")
    print("verified", path.name, "width", width, "cells", count, "max_error", worst, flush=True)


def owners(traffic, sites, output, width, coupled):
    check(traffic["halo_bytes"] == traffic["halo_buffers"] == 0, "Unexpected halo exchange")
    check(traffic["transfer_buffers"] == 2 * (sites - 1), "Non-batched owner transfer")
    if width == 12:
        # Equal-volume octree blocks split evenly along the Morton curve.
        ordered = sorted(octants(coupled), key=morton)
        stride = len(ordered) // sites
        patches = (sites - 1) * stride
        cells = 8 * patches
        planes = 0
        for start in range(stride, len(ordered), stride):
            planes += len({(l, x + dx) for l, x, _, _ in ordered[start:start + stride] for dx in (0, 1)})
        geometry = 4 * patches
    else:
        # In the two-site cut, the exact midpoint tie includes the fine band on site zero.
        patches = sites - 1
        cells = 4 * width**2
        planes = 4
        if sites == 3:
            planes += 2 * width - 16
            cells += (2 * width - 16) * (2 * width)**2
        geometry = 7 * patches
    size = 26 * (sites - 1) + geometry + (16 if coupled and output else 8) * planes
    check(traffic["remote_cells"] == cells and traffic["remote_patches"] == patches and
          traffic["transfer_bytes"] == size, f"Expected {patches} patches, {cells} cells, {size} B: {traffic}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--case", choices=CASES)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--three", help="optional three-locality HPX launcher")
    parser.add_argument("--work", type=Path, help="new directory for logs")
    args = parser.parse_args()
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    if args.work:
        args.work.mkdir()
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def run(root, name, layout, sites, output=True):
        coupled = name.startswith("radiation_")
        tree = layout == "octree"
        width, threshold, end = ((12, .46 if coupled else .35, .12) if tree else
                                 (36, .173, .023) if coupled else (20, .35, .023))
        label = f"{name}-{layout}-{sites}" + ("" if output else "-silent")
        folder = root / label
        folder.mkdir()
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={name}", f"--grid.cellsPerAxis={width}", f"--run.finalTime={end}",
            f"--output.enabled={str(output).lower()}", f"--radiation.clightRsla={RATIO}",
            f"--amr.layout={layout}", "--amr.levels=1", "--amr.ratio=2",
            f"--amr.threshold={threshold}", "--amr.subcycle=false", "--amr.regridInterval=0"]
        if tree:
            cmd.append("--amr.blockSize=2")
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]
        result = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=90)
        if args.work:
            (args.work / (label + ".log")).write_text(result.stdout)
        check(result.returncode == 0 and "angular_degree=0" in result.stdout, result.stdout)

        def fields(prefix):
            line = next((s for s in result.stdout.splitlines() if s.startswith(prefix)), None)
            check(line, result.stdout)
            return dict(item.split("=", 1) for item in line.split() if "=" in item)

        work, report = fields("amr dimensions=3 "), fields("steps=")
        check(work["layout"] == layout and work["finest_level"] == "1" and
              work["stepping"] == "synchronized" and work["layout_changes"] == "0", work)
        check(int(work["fine_steps"]) == int(report["steps"]) and
              int(work["cell_updates"]) == (int(work["cells"]) * int(report["steps"]) if coupled else 0), work)
        path = folder / (name + ".csv")
        check(path.exists() == output, "Output flag")
        if sites == 1:
            inspect(path, width, coupled, end, work, report)
        else:
            traffic = {k: int(v) for k, v in fields(f"localities={sites} ").items()}
            owners(traffic, sites, output, width, coupled)
            print(label, traffic, flush=True)
        return (work, report), path

    hashes = {}
    for name in ([args.case] if args.case else CASES):
        for layout in ("octree", "patch"):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                ref, profile = run(root, name, layout, 1)
                with profile.open("rb") as f:
                    sha = hashlib.sha256()
                    for chunk in iter(lambda: f.read(65536), b""):
                        sha.update(chunk)
                    digest = sha.hexdigest()
                key = (name.startswith("radiation_"), layout)
                check(hashes.setdefault(key, digest) == digest, "M0 and P0 differ")
                for sites in (2, 3):
                    if launch[sites]:
                        diagnostics, path = run(root, name, layout, sites)
                        check(diagnostics == ref and filecmp.cmp(profile, path, shallow=False), "Owner mismatch")
                check(run(root, name, layout, 2, False)[0] == ref, "Silent budget mismatch")
        print("PASS", name, "Cartesian mixed owners", flush=True)


if __name__ == "__main__":
    main()
