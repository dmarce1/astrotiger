"""Independent moving P1 characteristics and material exchange on periodic AMR."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


NAME = "radiation_p1"
WIDTH, END = 48, .047
# layout, threshold, c/chat, first and past-last refined coarse indices,
# patch counts. Patch clustering adds a guard tile to each end of the tags.
CASES = {
    "uniform": ("octree", 2., 2, 0, 0, 12),
    "seam": ("octree", .1, 1, 0, 24, 18),
    "interior": ("patch", .86, 2, 4, 20, 3),
    "idle": ("patch", .5, 2, 0, 24, 2),
}


def check(ok, context):
    if not ok:
        raise AssertionError(context)


def exchange(e0, h0, g0, m0, dt, ratio):
    # In code units c=rho=1. Project the gray mixed-frame source in
    # Jiang (2021, arXiv:2102.02212, eqs. 2-8) directly onto 1 and mu.
    # Fixed point in (E,H) with gas eliminated by conservation, independent
    # of the production tridiagonal factorization and thermal root solve.
    e, h = e0, h0
    for _ in range(80):
        g = g0 - ratio * (e - e0)
        b = m0 - ratio * (h - h0)
        heat = g - .5 * b * b
        q = 1 - b * b
        check(heat > 0 and q > 0, (heat, b))
        blackbody = 1.e-4 * (heat / .01)**4
        comoving = (e - 2 * b * h + b * b * e / 3) / q
        emission = 10 * blackbody + 30 * comoving
        a = dt / (ratio * math.sqrt(q))
        en = (e0 + a * (40 * b * h + emission)) / (1 + 40 * a)
        hn = (h0 + a * (40 * b * e / 3 + b * emission)) / (1 + 40 * a)
        if max(abs(en - e), abs(hn - h)) < 1.e-19:
            return e, h, g, b
        e, h = en, hn
    raise ArithmeticError("P1 source iteration did not converge")


def reference(case):
    _, _, ratio, first, last, _ = CASES[case]
    cells = []
    for i in range(WIDTH):
        level = int(first <= i < last)
        scale = 1 << level
        dx = 1. / (WIDTH * scale)
        for k in range(scale):
            cells.append(((i * scale + k + .5) * dx, dx, level))
    state = [(1.e-4 * (1 + .25 * math.cos(math.tau * x)), 0., .01005, .01)
             for x, _, _ in cells]
    initial = math.fsum(dx * (u[2] + ratio * u[0]) for (_, dx, _), u in zip(cells, state))
    limit = .6 * min(dx for _, dx, _ in cells) * ratio
    speed = 1 / math.sqrt(3)
    steps, time = 0, 0.
    while time < END:
        dt = min(END - time, limit)
        # The two characteristics E +/- sqrt(3) H move independently.
        right = [e + h / speed for e, h, _, _ in state]
        left = [e - h / speed for e, h, _, _ in state]
        for i, (_, dx, _) in enumerate(cells):
            courant = speed * dt / (ratio * dx)
            plus = right[i] + courant * (right[i - 1] - right[i])
            minus = left[i] + courant * (left[(i + 1) % len(left)] - left[i])
            _, _, g, m = state[i]
            state[i] = exchange(.5 * (plus + minus), .5 * speed * (plus - minus), g, m, dt, ratio)
        steps += 1
        time += dt
    return cells, state, steps, initial


def inspect(case, path, mesh, report):
    cells, state, steps, initial = reference(case)
    layout, _, ratio, first, last, patches = CASES[case]
    check(mesh["layout"] == layout and int(mesh["patches"]) == patches and
          int(mesh["cells"]) == len(cells) and int(mesh["finest_level"]) == int(last > first) and
          mesh["stepping"] == "synchronized" and mesh["layout_changes"] == "0" and
          int(mesh["fine_steps"]) == int(report["steps"]) == steps and
          int(mesh["cell_updates"]) == len(cells) * steps and
          float(report["radiation.clightRsla"]) == ratio, (mesh, report))
    with path.open() as source:
        reader = csv.reader(source)
        check(next(reader) == "x,E,F,Pxx,gas_energy,gas_momentum,level,dx".split(","), path)
        rows = [tuple(map(float, row)) for row in reader]
    check(len(rows) == len(cells), path)
    worst = 0.
    for row, cell, expected in zip(rows, cells, state):
        x, e, h, p, g, b, level, dx = row
        check((x, dx, level) == cell and all(map(math.isfinite, row)), (row, cell))
        check(e > abs(h) and g > .5 * b * b and p == (1 / 3) * e, row)
        for actual, ref, atol in zip((e, h, g, b), expected, (2.e-18, 2.e-18, 5.e-17, 5.e-17)):
            error = abs(actual - ref)
            check(error <= atol, (case, cell, row, expected, error))
            worst = max(worst, error)
    for field, start in ((4, .01005), (5, .01)):
        changes = [r[field] - start for r in rows]
        check(max(map(abs, changes)) > 1.e-9, ("no material response", field))
    energy = math.fsum(r[7] * (r[4] + ratio * r[1]) for r in rows)
    momentum = math.fsum(r[7] * (r[5] + ratio * r[2]) for r in rows)
    for name, actual, expected in (("energy", energy, initial), ("momentum", momentum, .01)):
        check(abs(actual - expected) < 5.e-17 and abs(float(report[name]) - actual) < 5.e-17 and
              abs(float(report["initial_" + name]) - expected) < 5.e-17 and
              abs(float(report[name + "_residual"]) - (actual - expected)) < 5.e-17, report)
    print(case, "cells", len(cells), "steps", steps, "max_error", worst,
          "energy", energy, "momentum", momentum, flush=True)


def traffic(case, sites, output, steps, received):
    # Remote cells, boxes, and refinement jumps on the cut between owners.
    # The seam is a face too. The two-patch run has an idle third locality.
    cells, boxes, mixed = {
        "uniform": {2: (24, 6, 0), 3: (32, 8, 0)},
        "seam": {2: (36, 9, 1), 3: (48, 12, 2)},
        "interior": {2: (28, 1, 1), 3: (60, 2, 2)},
        "idle": {2: (24, 1, 2), 3: (24, 1, 2)},
    }[case][sites]
    active = min(sites, CASES[case][-1])
    # Job + reply headers, 3 shorts and one initial sum per box,
    # one flux flag per active peer, then four fields or two budget sums.
    payload = (29 * (sites - 1) + 14 * boxes + 8 * (active - 1)
               + (32 * cells if output else 16 * boxes))
    expected = dict(localities=sites, halo_bytes=32 * active * steps,
                    halo_buffers=active * (1 if active == 2 else 2) * steps,
                    transfer_bytes=payload, transfer_buffers=2 * (sites - 1), remote_cells=cells,
                    mixed_faces=2 if mixed else 0, remote_mixed_faces=mixed,
                    remote_active_mixed_faces=mixed, validation_reductions=steps + 1)
    check(all(received.get(k) == v for k, v in expected.items()), (case, received, expected))
    print(case, "output", output, received, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--three", required=True)
    parser.add_argument("--artifacts", type=Path)
    args = parser.parse_args()
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def run(root, case, sites, output=True, reject=False):
        native = case == "native"
        layout, threshold, ratio, *_ = CASES["uniform" if native else case]
        suffix = "reject" if reject else "profile" if output else "silent"
        folder = root / f"{case}-{sites}-{suffix}"
        folder.mkdir()
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={NAME}", f"--grid.cellsPerAxis={WIDTH}", f"--run.finalTime={END}",
            f"--grid.order={3 if reject else 1}", f"--radiation.clightRsla={ratio}",
            f"--output.enabled={str(output).lower()}"]
        if not native:
            cmd += [f"--amr.layout={layout}", f"--amr.levels={int(case != 'uniform')}",
                    "--amr.ratio=2", f"--amr.threshold={threshold}",
                    "--amr.subcycle=false", "--amr.regridInterval=0"]
            if layout == "octree":
                cmd.append("--amr.blockSize=4")
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1",
                    "--amr.distributed=true"]
        result = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=90)
        (folder / "driver.log").write_text(result.stdout)
        path = folder / (NAME + ".csv")
        if reject:
            check(result.returncode and NAME + " AMR requires grid.order=1" in result.stdout
                  and not list(folder.glob("*.csv")), result.stdout)
            return
        check(result.returncode == 0 and "angular_degree=1" in result.stdout, result.stdout)
        check(list(folder.glob("*.csv")) == ([path] if output else []), folder)

        def fields(prefix):
            line = next((s for s in result.stdout.splitlines() if s.startswith(prefix)), None)
            check(line, result.stdout)
            return dict(x.split("=", 1) for x in line.split() if "=" in x)

        report = fields("steps=")
        if native:
            return report, path
        mesh = fields("amr dimensions=1 ")
        if sites == 1:
            inspect(case, path, mesh, report)
        else:
            received = {k: int(v) for k, v in fields(f"localities={sites} ").items()}
            traffic(case, sites, output, int(report["steps"]), received)
        return (mesh, report), path

    with tempfile.TemporaryDirectory() as tmp:
        root = args.artifacts or Path(tmp)
        if args.artifacts:
            root.mkdir(parents=True)
        run(root, "seam", 2, reject=True)
        for case in CASES:
            diagnostics, path = run(root, case, 1)
            profile = path.read_bytes()
            for sites in (2, 3):
                actual, other = run(root, case, sites)
                check(actual == diagnostics and other.read_bytes() == profile, (case, sites, "parity"))
            check(run(root, case, 3, output=False)[0] == diagnostics, (case, "silent"))
            if case == "uniform":
                native, old = run(root, "native", 1)
                check(native["steps"] == diagnostics[1]["steps"], "Native clock")
                stripped = [row.rsplit(b",", 2)[0] for row in profile.splitlines()]
                check(stripped == old.read_bytes().splitlines(), "Native PnDG profile mismatch")
        print("PASS radiation_p1 moving gas, mixed and periodic fluxes, budgets and native parity")


if __name__ == "__main__":
    main()
