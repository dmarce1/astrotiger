"""Cartesian P1 CLI controls. Run beside check_amr_gaussian_fv.py."""

import argparse
from array import array
import csv
from functools import cache
from itertools import product
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_gaussian_fv import MEAN, average, check


NAME = "gaussian_pulse_3d_p1"
# Width, levels, final time, RSLA
CASES = {"octree": (12, 1, .023, 1), "patch": (20, 1, .091, 2), "uniform": (8, 0, .11, 2)}


def line(case):
    """Independent conservative flux divergence in physical E,F variables."""
    width, levels, end, ratio = CASES[case]
    cells = []
    for i in range(width):
        level = int(levels and 4 <= i < width - 4)
        for k in range(1 << level):
            cells.append((level, (i << level) + k))
    dx = [1 / (width << l) for l, _ in cells]
    e = [average((i + .5) * h, h) for (_, i), h in zip(cells, dx)]
    f = [0.] * len(e)
    indices = range(len(e))
    time, steps = 0., 0
    while time < end:
        dt = min(end - time, .3 * min(dx) * ratio)
        # Unlike the slab solver, the Cartesian solver uses unit-speed
        # Rusanov dissipation, also for the angular flux component.
        a = [.5 * (f[i-1] + f[i] + (e[i-1] - e[i])) for i in indices]
        b = [.5 * ((e[i-1] + e[i]) / 3 + (f[i-1] - f[i])) for i in indices]
        for i, h in enumerate(dx):
            j = (i + 1) % len(e)
            e[i] += dt / (ratio * h) * (a[i] - a[j])
            f[i] = (f[i] + dt / (ratio * h) * (b[i] - b[j])) / (1 + 5 * dt / ratio)
        time += dt
        steps += 1
    return dict(zip(cells, zip(e, f))), steps


def morton(patch):
    l, x, y, z, *_ = patch
    center = [(v + 1) << (1 - l) for v in (x, y, z)]
    return sum(((v >> bit) & 1) << (3 * bit + axis)
               for axis, v in enumerate(center) for bit in range(5))


def blocks(case):
    if case == "patch":
        return [(0, 0, 0, 0, 4, 20, 20), (1, 8, 0, 0, 24, 40, 40), (0, 16, 0, 0, 4, 20, 20)]
    width = CASES[case][0]
    boxes = []
    for x, y, z in product(range(0, width, 2), repeat=3):
        if case == "octree" and 4 <= x < 8:
            for i, j, k in product((0, 2), repeat=3):
                boxes.append((1, 2*x + i, 2*y + j, 2*z + k, 2, 2, 2))
        else:
            boxes.append((0, x, y, z, 2, 2, 2))
    return sorted(boxes, key=morton)


@cache
def ownership(case, sites):
    # Independently enumerate the positive fine-grid faces, merging
    # duplicates of the same coarse face and donor cell per peer.
    counts = {
        "patch": {2: (2, 1), 3: (1, 1, 1)},
        "octree": {2: (360, 360), 3: (240, 240, 240)},
        "uniform": {2: (32, 32), 3: (21, 22, 21)},
    }[case][sites]
    width, levels, *_ = CASES[case]
    n = width << levels
    ranks, depth = bytearray(n**3), bytearray(n**3)
    donor = array("i", [-1]) * n**3
    off_console = samples = 0
    boxes = iter(blocks(case))
    for rank, count in enumerate(counts):
        planes = set()
        for _ in range(count):
            l, x, y, z, nx, ny, nz = next(boxes)
            if rank:
                off_console += nx * ny * nz
                planes.update((l, i) for i in range(x, x + nx))
            m = 1 << (levels - l)
            for i in range(x*m, (x+nx)*m):
                for j in range(y*m, (y+ny)*m):
                    for k in range(z*m, (z+nz)*m):
                        p = i + n * (j + n * k)
                        ranks[p], depth[p] = rank, l
                        donor[p] = i//m + n * (j//m + n * (k//m + n*l))
        samples += len(planes)
    check(next(boxes, None) is None and -1 not in donor, "Reference partition")
    faces, exports, peers = set(), set(), set()
    for p, this in enumerate(ranks):
        for stride in (1, n, n*n):
            q = p + (stride if p // stride % n < n-1 else -(n-1) * stride)
            other = ranks[q]
            if other == this:
                continue
            faces.add((donor[p], donor[q], stride, depth[p] != depth[q]))
            exports.update(((donor[p], other), (donor[q], this)))
            peers.update(((this, other), (other, this)))
    return off_console, samples, len(faces), sum(f[-1] for f in faces), len(exports), len(peers)


def inspect(path, case, work, report):
    profile, steps = line(case)
    width, levels, *_ = CASES[case]
    boxes = {box[:4]: box[4:] for box in blocks(case)}
    check(len(boxes) == int(work["patches"]) and work["stepping"] == "synchronized" and
          int(work["finest_level"]) == levels and work["layout_changes"] == "0" and
          work["layout"] == ("patch" if case == "patch" else "octree"), work)
    sums, count, fine, error = [], 0, 0, 0.
    lo = hi = 0.
    with path.open() as stream:
        rows = csv.reader(stream)
        check(next(rows) == "x,y,z,E,Fx,Fy,Fz,level,dx".split(","), "Cartesian profile header")
        while boxes:
            first = next(rows)
            level = int(first[-2])
            h = 1 / (width << level)
            origin = tuple(round(float(v) / h - .5) for v in first[:3])
            nx, ny, nz = boxes.pop((level, *origin))
            ox, oy, oz = origin
            for z in range(oz, oz+nz):
                for y in range(oy, oy+ny):
                    row_sum = []
                    for x in range(ox, ox+nx):
                        row = first if (x, y, z) == origin else next(rows)
                        a, b, c, e, fx, fy, fz, l, dx = map(float, row)
                        check((a, b, c, l, dx) == ((x+.5)*h, (y+.5)*h, (z+.5)*h, level, h), "Cell geometry")
                        check(math.isfinite(e) and e > 0 and abs(fx) <= e and fy == fz == 0, "P1 state")
                        u, v = profile[level, x]
                        error = max(error, abs(e-u), abs(fx-v))
                        lo, hi = min(lo, fx), max(hi, fx)
                        row_sum.append(e * dx**3)
                        count += 1
                        fine += level
                    sums.append(math.fsum(row_sum))
        check(next(rows, None) is None, "Excess Cartesian cells")
    total = math.fsum(sums)
    check(error < 2.e-14 and lo < -.001 and hi > .001, f"FV error {error}, Fx range {lo}..{hi}")
    check(abs(total - MEAN) < 2.e-14 and abs(total - float(report["energy"])) < 2.e-14, "3D energy")
    check(int(work["cells"]) == count and int(work["fine_cells"]) == fine and
          int(work["cell_updates"]) == count * steps and
          int(work["fine_steps"]) == int(report["steps"]) == steps, work)
    print("verified", case, "cells", count, "steps", steps, "max_error", error, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--three", help="optional three-locality HPX launcher")
    parser.add_argument("--work", type=Path, help="new directory to retain logs and CSV")
    args = parser.parse_args()
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def run(root, case, sites, output=True, reject=False):
        native = case == "native"
        width, levels, end, rsla = CASES["uniform" if native else case]
        folder = root / f"{case}-{sites}" / ("reject" if reject else "profile" if output else "silent")
        folder.mkdir(parents=True)
        name = NAME.replace("_", "-") if sites == 3 else NAME
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={name}", f"--grid.cellsPerAxis={width}", f"--run.finalTime={end}",
            f"--grid.order={3 if reject else 1}", f"--radiation.clightRsla={rsla}",
            f"--output.enabled={str(output).lower()}"]
        if not native:
            layout = "patch" if case == "patch" else "octree"
            cmd += [f"--amr.layout={layout}", f"--amr.levels={levels}", "--amr.ratio=2",
                    "--amr.threshold=.35", "--amr.subcycle=false", "--amr.regridInterval=0"]
            if layout == "octree":
                cmd.append("--amr.blockSize=2")
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]
        result = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=90)
        (folder / "driver.log").write_text(result.stdout)
        path = folder / (NAME + ".csv")
        if reject:
            check(result.returncode != 0 and NAME + " AMR requires grid.order=1" in result.stdout
                  and not path.exists(), result.stdout)
            return
        check(result.returncode == 0 and "angular_degree=1" in result.stdout, result.stdout)
        check(path.exists() == output, "Output flag")

        def fields(prefix):
            line = next((s for s in result.stdout.splitlines() if s.startswith(prefix)), None)
            check(line, result.stdout)
            return dict(x.split("=", 1) for x in line.split() if "=" in x)

        report = fields("steps=")
        if native:
            return report, path
        work = fields("amr dimensions=3 ")
        if sites == 1:
            inspect(path, case, work, report)
        else:
            remote, samples, faces, mixed, exports, peers = ownership(case, sites)
            steps = int(report["steps"])
            expected = dict(remote_cells=remote, remote_faces=faces, remote_mixed_faces=mixed,
                            active_mixed_faces=mixed, halo_bytes=16 * exports * steps,
                            halo_buffers=peers * steps, transfer_buffers=2 * (sites - 1),
                            transfer_bytes=61 * (sites - 1) + samples * (16 if output else 8),
                            validation_reductions=3 + 2 * steps)
            traffic = {k: int(v) for k, v in fields(f"localities={sites} ").items()}
            check(all(traffic[k] == v for k, v in expected.items()), f"{traffic} vs {expected}")
            check(remote > 0 and (case == "uniform" or mixed > 0), "Missing remote work")
            print(folder.parent.name, folder.name, traffic, flush=True)
        return (work, report), path

    with tempfile.TemporaryDirectory() as tmp:
        root = args.work or Path(tmp)
        if args.work:
            root.mkdir()
        run(root, "octree", 2, reject=True)
        for case in CASES:
            diagnostics, path = run(root, case, 1)
            profile = path.read_bytes()
            for sites in (2, 3):
                if launch[sites]:
                    actual, other = run(root, case, sites)
                    check(actual == diagnostics and other.read_bytes() == profile, "HPX parity")
            check(run(root, case, 2, False)[0] == diagnostics, "Silent diagnostics")
            if case == "uniform":
                native, old = run(root, "native", 1)
                check(native["steps"] == diagnostics[1]["steps"], "Native clock")
                stripped = [row.rsplit(b",", 2)[0] for row in profile.splitlines()]
                check(sorted(stripped) == sorted(old.read_bytes().splitlines()), "Native PnCartesian profile")
        print("PASS Cartesian P1 profiles, mixed owners and uniform parity")


if __name__ == "__main__":
    main()
