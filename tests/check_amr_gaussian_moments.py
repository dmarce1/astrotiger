"""Independent gray entropy and transport checks for the fixed axial FV1 runs."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_gaussian_fv import MEAN, SIGMA, average, check, telegraph


FIELDS = ["E", "F", "Pxx", "Qxxx", "Rxxxx"]
# Both cuts surround the central band. W80 gives two remote level
# transitions on three sites, W96 gives at least one even with two.
CASES = {
    "octree": (80, 1, 2, .09, .011, 1),
    "patch": (96, 1, 3, .061, .013, 2),
    "uniform": (256, 0, 2, .05, .011, 2),
}


def quadrature(n):
    # Independent Gauss-Legendre rule for dmu/2.
    for j in range(n):
        x = math.cos(math.pi * (j + .75) / (n + .5))
        for _ in range(12):
            a, b = 1., x
            for k in range(2, n + 1):
                a, b = b, ((2*k - 1)*x*b - (k - 1)*a) / k
            derivative = n * (a - x*b) / (1 - x*x)
            if abs(b / derivative) < 2.e-16:
                break
            x -= b / derivative
        yield [x**k for k in range(9)], 1 / ((1 - x*x) * derivative**2)


RULE = list(quadrature(24))


def closure(u):
    # Monreal & Frank, arXiv:0812.3063, (14)-(15). Recover the gray
    # intensity proportional to (sum a_k mu^k)^(-4). These short pulse
    # runs stay close enough to isotropy for undamped Newton iteration.
    m = len(u)
    a = [1.] + [0.] * (m - 1)
    for _ in range(16):
        moments, gram = [0.] * (m + 1), [0.] * (2*m - 1)
        for powers, weight in RULE:
            p = sum(v * x for v, x in zip(a, powers))
            check(p > 0, "Nonpositive angular denominator")
            intensity = weight / p**4
            for j in range(m + 1):
                moments[j] += intensity * powers[j]
            for j in range(2*m - 1):
                gram[j] += 4 * intensity / p * powers[j]
        residual = [moments[j] - v / u[0] for j, v in enumerate(u)]
        if max(map(abs, residual)) < 8.e-15:
            return u[0] * moments[m]
        # Positive definite moment matrix, at most 5 by 5.
        rows = [gram[i:i + m] + [r] for i, r in enumerate(residual)]
        for i, row in enumerate(rows):
            check(row[i] > 0, "Singular reference Hessian")
            for other in rows[i + 1:]:
                factor = other[i] / row[i]
                for j in range(i + 1, m + 1):
                    other[j] -= factor * row[j]
        delta = [0.] * m
        for i in reversed(range(m)):
            row = rows[i]
            delta[i] = (row[m] - sum(row[j] * delta[j] for j in range(i + 1, m))) / row[i]
            a[i] += delta[i]
    raise RuntimeError(f"Unresolved reference closure {u}")


def reference(n, width, levels, ratio, threshold, end, rsla):
    cells, states = [], []
    for i in range(width):
        level = int(levels and 32 <= i < width - 32)
        scale = ratio**level
        h = 1 / (width * scale)
        for k in range(scale):
            x = (i * scale + k + .5) * h
            cells.append((x, h, level))
            e = average(x, h) if levels else 1.e-4 + math.exp(-.5 * ((x - .5) / SIGMA)**2)
            states.append([e / (j + 1) if j % 2 == 0 else 0. for j in range(n + 1)])
    time, steps = 0., 0
    while time < end:
        dt = min(end - time, .6 * rsla / (width * ratio**levels))
        tau = dt / rsla
        # Form unsplit physical fluxes. The conservative LF stencil
        # combines adjacent means and the centered flux difference.
        flux = [u[1:] + [closure(u)] for u in states]
        result = []
        for i, (_, h, _) in enumerate(cells):
            r = (i + 1) % len(cells)
            c = tau / h
            u = [(1 - c)*v + .5*c*(states[i-1][j] + states[r][j] + flux[i-1][j] - flux[r][j])
                 for j, v in enumerate(states[i])]
            for j in range(1, n + 1):
                iso = u[0] / (j + 1) if j % 2 == 0 else 0.
                u[j] = (u[j] + 5*tau*iso) / (1 + 5*tau)
            result.append(u)
        states = result
        time += dt
        steps += 1
    return cells, states, steps


def realizable(u):
    # Strict interior of the truncated Hausdorff cone on [-1,1].
    # Test the leading minors of H and H-H_shift2 (even degree)
    # or the two localizing matrices H +/- H_shift1 (odd degree).
    check(all(map(math.isfinite, u)) and u[0] > 0, u)
    f, p = u[1] / u[0], u[2] / u[0]
    check(f*f < p < 1, u)
    if len(u) == 4:
        q = u[3] / u[0]
        for s in (-1, 1):
            check((1 + s*f) * (p + s*q) > (f + s*p)**2, u)
    if len(u) == 5:
        q, r = u[3] / u[0], u[4] / u[0]
        check((p - f*f) * (r - p*p) > (q - f*p)**2 and (1 - p) * (p - r) > (f - q)**2, u)


def inspect(path, n, case, diagnostics):
    mesh, report = diagnostics
    settings = CASES[case]
    _, levels, _, _, end, rsla = settings
    cells, states, steps = reference(n, *settings)
    check(int(mesh["cells"]) == len(cells) and int(mesh["finest_level"]) == levels, mesh)
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          int(mesh["patches"]) == (3 if case == "patch" else len(cells) // 4) and
          mesh["stepping"] == "synchronized" and mesh["layout_changes"] == "0", mesh)
    check(int(mesh["fine_steps"]) == int(report["steps"]) == steps and
          int(mesh["cell_updates"]) == len(cells) * steps, mesh)
    fields = FIELDS[:n + 1]
    with path.open() as stream:
        rows = csv.DictReader(stream)
        check(rows.fieldnames == ["x"] + fields + ["E_telegraph", "F_telegraph", "level", "dx"], "CSV fields")
        rows = [{k: float(v) for k, v in row.items()} for row in rows]
    check(len(rows) == len(cells), "Incomplete mesh")
    worst = [0.] * len(fields)
    for row, cell, ref in zip(rows, cells, states):
        x, h, level = cell
        check((row["x"], row["dx"], row["level"]) == cell, f"Wrong geometry {row} vs {cell}")
        realizable([row[k] for k in fields])
        for j, k in enumerate(fields):
            worst[j] = max(worst[j], abs(row[k] - ref[j]))
        e, f = telegraph(x, h, end / rsla)
        check(abs(row["E_telegraph"] - e) < 2.e-14 and abs(row["F_telegraph"] - f) < 2.e-14,
              f"Wrong reference at {x}")
    # The native inversion terminates at O(3e-13) in normalized moments.
    check(max(worst) < 1.e-12 and max(r["F"] for r in rows) > .01, f"M{n} errors {worst}")
    for j, field in enumerate(fields):
        integral = math.fsum(r["dx"] * r[field] for r in rows)
        target = 0. if j % 2 else MEAN / (j + 1)
        check(abs(integral - target) < 2.e-14, (field, integral))
        if j < 2:
            check(abs(integral - float(report[("energy", "flux")[j]])) < 2.e-14, report)
            error = math.sqrt(math.fsum(r["dx"] * (r[field] - r[field + "_telegraph"])**2 for r in rows))
            check(math.isclose(error, float(report["telegraph_l2_" + field]), rel_tol=1.e-10), field)
    print(f"M{n}", case, "steps", steps, "cells", len(rows), "max_errors", worst, flush=True)


def counters(n, case, sites, output, steps, traffic):
    cells, boxes, mixed = {
        "octree": {2: (48, 12, 0), 3: (64, 16, 2)},
        "patch": {2: (32, 1, 1), 3: (128, 2, 2)},
        "uniform": {2: (128, 32, 0), 3: (172, 43, 0)},
    }[case][sites]
    size = 33 * (sites - 1) + 6 * boxes + (8 * (n + 1) * cells if output else 32 * boxes)
    check(traffic["transfer_buffers"] == 2 * (sites - 1) and traffic["transfer_bytes"] == size and
          traffic["remote_cells"] == cells, f"Expected {cells} remote, {size} B, got {traffic}")
    check(traffic["halo_bytes"] == 16 * (n + 1) * sites * steps and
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

    def run(root, n, case, sites, output=True, reject=False):
        name = f"gaussian_pulse_m{n}"
        native = case == "native"
        w, levels, ratio, threshold, end, rsla = CASES["uniform" if native else case]
        folder = root / name / f"{case}-{sites}" / ("reject" if reject else "profile" if output else "silent")
        folder.mkdir(parents=True)
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={name}", f"--grid.cellsPerAxis={w}", f"--run.finalTime={end}",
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
        path = folder / (name + ".csv")
        if reject:
            check(result.returncode != 0 and name + " AMR requires grid.order=1" in result.stdout
                  and not path.exists(), result.stdout)
            return
        check(result.returncode == 0 and path.exists() == output, result.stdout)

        def fields(prefix):
            line = next((s for s in result.stdout.splitlines() if s.startswith(prefix)), None)
            check(line, result.stdout)
            return dict(x.split("=", 1) for x in line.split() if "=" in x)

        report = fields("steps=")
        if native:
            return report, path
        check(fields("angular_degree=")["angular_degree"] == str(n), "Wrong degree")
        diagnostics = fields("amr dimensions=1 "), report
        if sites == 1:
            inspect(path, n, case, diagnostics)
        else:
            traffic = {k: int(v) for k, v in fields(f"localities={sites} ").items()}
            counters(n, case, sites, output, int(report["steps"]), traffic)
            print(name, folder.parent.name, folder.name, traffic, flush=True)
        return diagnostics, path

    with tempfile.TemporaryDirectory() as tmp:
        root = args.work or Path(tmp)
        if args.work:
            root.mkdir()
        for n in (2, 3, 4):
            run(root, n, "octree", 2, reject=True)
            for case in CASES:
                diagnostics, path = run(root, n, case, 1)
                profile = path.read_bytes()
                for sites in (2, 3):
                    if launch[sites]:
                        actual, other = run(root, n, case, sites)
                        check(actual == diagnostics and other.read_bytes() == profile, "HPX parity")
                check(run(root, n, case, 2, False)[0] == diagnostics, "Silent diagnostics")
                if case == "uniform":
                    native, old = run(root, n, "native", 1)
                    check(native["steps"] == diagnostics[1]["steps"], "Native clock")
                    stripped = [row.rsplit(b",", 2)[0] for row in profile.splitlines()]
                    check(stripped == old.read_bytes().splitlines(), f"Native M{n} profile mismatch")
            print(f"PASS Gaussian M{n} FV1 independent closure, mixed owners and native parity", flush=True)


if __name__ == "__main__":
    main()
