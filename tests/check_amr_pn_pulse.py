"""Independent FV1 characteristic checks for gaussian_pulse_p1 on fixed AMR."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_gaussian_fv import MEAN, average, check, telegraph


NAME = "gaussian_pulse_p1"
# W80 has eight coarse blocks either side of eight fine ones. The
# three-site cuts hit both refinement transitions. W96 has three patches.
# W64 level zero also permits a direct comparison with PnDG<1>.
CASES = {
    "octree": (80, 1, 2, .09, .023, 1),
    "patch": (96, 1, 3, .061, .023, 2),
    "uniform": (64, 0, 2, .05, .023, 2),
}


def reference(width, levels, ratio, threshold, end, rsla):
    # Both thresholds mark all four-cell blocks in the central band.
    # The patch cluster includes one extra block at each end.
    cells = []
    for i in range(width):
        level = int(levels and 32 <= i < width - 32)
        scale = ratio**level
        dx = 1 / (width * scale)
        for k in range(scale):
            cells.append(((i * scale + k + .5) * dx, dx, level))
    e = [average(x, h) for x, h, _ in cells]
    f = [0.] * len(cells)
    # Transport E +/- sqrt(3) F independently on their +/- characteristics.
    # Recombine before the implicit scattering solve. The upwind speeds
    # are constant, while the Courant numbers vary from cell to cell.
    a = 1 / math.sqrt(3)
    time, steps = 0., 0
    while time < end:
        dt = min(end - time, .6 * rsla / (width * ratio**levels))
        right = [v + w / a for v, w in zip(e, f)]
        left = [v - w / a for v, w in zip(e, f)]
        for j, (_, h, _) in enumerate(cells):
            c = dt * a / (h * rsla)
            plus = right[j] + c * (right[j - 1] - right[j])
            minus = left[j] + c * (left[(j + 1) % len(cells)] - left[j])
            e[j] = .5 * (plus + minus)
            f[j] = .5 * a * (plus - minus) / (1 + 5 * dt / rsla)
        time += dt
        steps += 1
    return cells, e, f, steps


def inspect(path, case, diagnostics):
    mesh, report = diagnostics
    settings = CASES[case]
    _, levels, _, _, end, rsla = settings
    cells, energy, flux, steps = reference(*settings)
    check(int(mesh["cells"]) == len(cells) and int(mesh["finest_level"]) == levels, mesh)
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          int(mesh["patches"]) == (3 if case == "patch" else len(cells) // 4) and
          mesh["stepping"] == "synchronized" and mesh["layout_changes"] == "0", mesh)
    check(int(mesh["fine_steps"]) == int(report["steps"]) == steps and
          int(mesh["cell_updates"]) == len(cells) * steps, mesh)
    with path.open() as stream:
        rows = csv.DictReader(stream)
        check(rows.fieldnames == ["x", "E", "F", "E_telegraph", "F_telegraph", "level", "dx"], "CSV fields")
        rows = [{k: float(v) for k, v in row.items()} for row in rows]
    check(len(rows) == len(cells), "Incomplete mesh")
    worst = 0.
    for row, cell, e, f in zip(rows, cells, energy, flux):
        x, h, level = cell
        check((row["x"], row["dx"], row["level"]) == cell, f"Wrong geometry {row} vs {cell}")
        check(0 < row["E"] and abs(row["F"]) <= row["E"], "Nonphysical state")
        worst = max(worst, abs(row["E"] - e), abs(row["F"] - f))
        u, v = telegraph(x, h, end / rsla)
        check(abs(row["E_telegraph"] - u) < 2.e-14 and abs(row["F_telegraph"] - v) < 2.e-14,
              f"Wrong reference at {x}")
    check(worst < 2.e-14 and max(flux) > .01, f"P1 characteristic error {worst}")
    total = math.fsum(r["dx"] * r["E"] for r in rows)
    check(abs(total - MEAN) < 2.e-14 and abs(total - float(report["energy"])) < 2.e-14, "Energy")
    for field in ("E", "F"):
        error = math.sqrt(math.fsum(r["dx"] * (r[field] - r[field + "_telegraph"])**2 for r in rows))
        check(math.isclose(error, float(report["telegraph_l2_" + field]), rel_tol=1.e-10), field)
    print("verified", case, "steps", steps, "cells", len(rows), "max_error", worst, flush=True)


def counters(case, sites, output, steps, traffic):
    # Counts are for remote owners only. Equal-sized blocks split in x.
    # In the two-site patch case the midpoint tie retains the fine band
    # on the console. The three-site patch case has one patch per owner.
    cells, boxes, mixed = {
        "octree": {2: (48, 12, 0), 3: (64, 16, 2)},
        "patch": {2: (32, 1, 1), 3: (128, 2, 2)},
        "uniform": {2: (32, 8, 0), 3: (44, 11, 0)},
    }[case][sites]
    size = 29 * (sites - 1) + 6 * boxes + (16 * cells if output else 24 * boxes)
    check(traffic["transfer_buffers"] == 2 * (sites - 1) and traffic["transfer_bytes"] == size and
          traffic["remote_cells"] == cells, f"Expected {cells} remote, {size} B, got {traffic}")
    check(traffic["halo_bytes"] == 32 * sites * steps and
          traffic["halo_buffers"] == sites * (1 if sites == 2 else 2) * steps and
          traffic["validation_reductions"] == steps + 1 and traffic["remote_mixed_faces"] == mixed and
          traffic["mixed_faces"] == (0 if case == "uniform" else 2), traffic)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--one", default="")
    parser.add_argument("--three", help="optional three-locality HPX launcher")
    parser.add_argument("--work", type=Path, help="new directory to retain logs and CSV")
    args = parser.parse_args()
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def run(root, case, sites, output=True, reject=False):
        native = case == "native"
        w, levels, ratio, threshold, end, rsla = CASES["uniform" if native else case]
        folder = root / f"{case}-{sites}" / ("reject" if reject else "profile" if output else "silent")
        folder.mkdir(parents=True)
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={NAME}", f"--grid.cellsPerAxis={w}", f"--run.finalTime={end}",
            f"--grid.order={3 if reject else 1}", f"--radiation.clightRsla={rsla}",
            f"--output.enabled={str(output).lower()}"]
        if not native:
            layout = "patch" if case == "patch" else "octree"
            cmd += [f"--amr.layout={layout}", f"--amr.levels={levels}", f"--amr.ratio={ratio}",
                    f"--amr.threshold={threshold}", "--amr.subcycle=false", "--amr.regridInterval=0"]
            if layout == "octree":
                cmd.append("--amr.blockSize=4")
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
        diagnostics = fields("amr dimensions=1 "), report
        if sites == 1:
            inspect(path, case, diagnostics)
        else:
            traffic = {k: int(v) for k, v in fields(f"localities={sites} ").items()}
            counters(case, sites, output, int(report["steps"]), traffic)
            print(folder.parent.name, folder.name, traffic, flush=True)
        return diagnostics, path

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
                check(stripped == old.read_bytes().splitlines(), "Native PnDG profile mismatch")
        print("PASS gaussian_pulse_p1 FV1 characteristics, mixed owners and native uniform parity")


if __name__ == "__main__":
    main()
