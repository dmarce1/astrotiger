"""Independent fixed-leaf Su-Olson sources, fluxes, closure and HPX controls."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import realizable
from check_amr_gray_slab import m1
from check_amr_marshak import fit


COLD = 1.e-10
# W12 and W20 split the first level transition on two and three owners,
# respectively. The patch case has two boxes, including one buffer tile.
CASES = {
    "octree": (12, 1, 2, .05, 10.25, 1),
    "cut": (20, 1, 2, .05, 9.81, 1.25),
    "patch": (16, 1, 3, .05, 10.25, 1.25),
    "uniform": (240, 0, 2, .05, .29, 1.25),
}


def reflected(u):
    return [(-1)**k * v for k, v in enumerate(u)]


def hll(l, r, tau):
    pl, al, bl = m1(*l)
    pr, ar, br = m1(*r)
    a, b = min(0., al, ar), max(0., bl, br)
    pressure = (b*pl - a*pr + a*b*(r[1] - l[1])) / (b - a)
    energy = (b*l[1] - a*r[1]) / (b - a)
    jump = a*b*(r[0] - l[0]) / (b - a)
    trial = energy + jump / max(tau, 1.)**2
    if tau > 1 and (abs(l[1] + pl - pressure) > l[0] + l[1] - trial or
                    abs(r[1] + pressure - pr) > r[0] + trial - r[1]):
        trial = energy + jump
    return [trial, pressure]


def admissible(u):
    e, h, p = u[:3]
    if len(u) == 3:
        return e > p > 0 and e*p > h*h
    # Positivity of both Hausdorff matrices for the two linear weights 1 +/- mu.
    q = u[3]
    return all(e + s*h >= 0 and p + s*q >= 0 and
               (e + s*h)*(p + s*q) >= (h + s*p)**2 for s in (-1, 1))


def lf(l, r, tau):
    # l,r include the independently recovered next moment.
    result = [.5*(x + y + a - b) for x, y, a, b in zip(l[1:], r[1:], l, r)]
    if tau > 1:
        de = l[0] - r[0]
        loss = de * (1 - 1/tau**2)
        if len(result) == 3:
            donor = [x - y + a + b for x, y, a, b in zip(l[1:], r[1:], l, r)]
        else:
            state, sign = (l, 1) if de > 0 else (r, -1)
            donor = [a + sign*x for a, x in zip(state, state[1:])]
        donor[0] -= abs(loss)
        donor[2] -= abs(loss)/3
        if admissible(donor):
            result[0] -= loss/2
            result[2] -= loss/6
    return result


def faces(states, sizes):
    low = len(states[0]) == 2
    rule = hll if low else lf
    active = states if low else [u + [fit(u)[0]] for u in states]
    padded = [reflected(active[0]), *active, reflected(active[-1])]
    widths = [sizes[0], *sizes, sizes[-1]]
    return [rule(a, b, .5*(x+y)) for a, b, x, y in zip(padded, padded[1:], widths, widths[1:])]


def reference(n, sizes, end, rsla):
    # Su & Olson (1997), DOI 10.1016/S0306-4549(96)00100-4.
    # Integrate the rectangular source by intersecting physical intervals.
    states = [[COLD, 0., COLD/3, 0.][:n+1] for _ in sizes]
    gas = [COLD] * len(sizes)
    overlap = []
    x = 0.
    for h in sizes:
        overlap.append(max(0., min(x+h, .5) - x))
        x += h
    time, count, dose, crossed = 0., 0, 0., 0.
    cut = sizes.index(max(sizes))
    while time < end:
        dt = min(.48 * min(sizes) * rsla, end - time)
        duration = min(time+dt, 10.) - min(time, 10.)
        dose += duration * math.fsum(overlap)
        flux = faces(states, sizes)
        check(abs(flux[0][0]) + abs(flux[-1][0]) < 1.e-15, "Leaking mirror")
        crossed += dt * flux[cut][0]
        z = dt/rsla
        for i, h in enumerate(sizes):
            u = [v + z*(l-r)/h for v, l, r in zip(states[i], flux[i], flux[i+1])]
            source = duration * overlap[i] / (rsla*h)
            u[0] += source
            if n > 1:
                u[2] += source/3
            gain = z*(gas[i] - u[0]) / (1 + (1 + rsla)*z)
            gas[i] -= rsla*gain
            e = u[0] + gain
            states[i] = [e, u[1]/(1+z)]
            if n > 1:
                states[i].append((u[2] + (gain + z*e)/3) / (1+z))
            if n == 3:
                states[i].append(u[3]/(1+z))
        count += 1
        time += dt
    if n == 1:
        for u in states:
            u.append(m1(*u)[0])
    return count, dose, crossed, [u + [g] for u, g in zip(states, gas)]


def inspect(path, n, case, diagnostics):
    mesh, report = diagnostics
    w, levels, ratio, _, end, rsla = CASES[case]
    fine = {"octree": 4, "cut": 4, "patch": 8, "uniform": 0}[case]
    sizes = [30/(w*ratio)] * (ratio*fine) + [30/w] * (w-fine)
    steps = int(report["steps"])
    check(int(mesh["cells"]) == len(sizes) and int(mesh["finest_level"]) == levels, mesh)
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          int(mesh["patches"]) == (2 if case == "patch" else len(sizes)//4) and
          mesh["stepping"] == "synchronized" and mesh["layout_changes"] == "0", mesh)
    check(int(mesh["fine_steps"]) == steps and int(mesh["cell_updates"]) == len(sizes)*steps, mesh)
    fields = ["E", "F_over_c", "P"] + (["Q"] if n == 3 else []) + ["material_energy"]
    with path.open() as stream:
        rows = csv.DictReader(stream)
        check(rows.fieldnames == ["x"] + fields + ["level", "dx"], "CSV fields")
        rows = [{k: float(v) for k, v in row.items()} for row in rows]
    check(len(rows) == len(sizes), "Incomplete mesh")
    for i, (row, h) in enumerate(zip(rows, sizes)):
        level = int(i < fine*ratio)
        x = (i + .5 if level else i - fine*(ratio-1) + .5)*h
        check((row["x"], row["dx"], row["level"]) == (x, h, level), row)
        check(row["material_energy"] > 0 and all(map(math.isfinite, row.values())), row)
        realizable([row[k] for k in fields[:-1]])
        if n == 1:
            check(abs(row["P"] - m1(row["E"], row["F_over_c"])[0]) < 1.e-14, row)
    e = math.fsum(h*r["E"] for h, r in zip(sizes, rows))
    gas = math.fsum(h*r["material_energy"] for h, r in zip(sizes, rows))
    dose = .5 * min(10., end)
    p = min(r["P"]/r["E"] for r in rows)
    check(abs(e - float(report["integral_E"])) < 2.e-14 and
          abs(gas - float(report["integral_material"])) < 2.e-14 and
          abs(p - float(report["min_P_over_E"])) < 1.e-14 and
          float(report["deposited"]) == dose and float(report["c_over_chat"]) == rsla, report)
    check(abs(e*rsla + gas - 30*(1+rsla)*COLD - dose) < 3.e-14 and
          0 <= float(report["energy_residual"]) < 1.e-13, report)
    if levels:
        count, energy, crossed, ref = reference(n, sizes, end, rsla)
        worst = [max(abs(r[k] - v[j]) for r, v in zip(rows, ref)) for j, k in enumerate(fields)]
        check(count == steps and abs(energy - dose) < 1.e-14 and max(worst) < 3.e-12,
              (case, n, count, energy, worst, report))
        # No source or escape in the coarse interval. Its net heating is
        # exactly the time integral of the flux across the mixed face.
        heated = math.fsum(r["dx"]*(rsla*(r["E"]-COLD) + r["material_energy"]-COLD)
                           for r in rows if r["level"] == 0)
        check(abs(heated - crossed) < 1.e-12 and (case == "patch" or heated > 0), (heated, crossed))
        print(f"M{n}", case, "steps", count, "dose", dose, "crossed", crossed,
              "max_errors", worst, flush=True)


def counters(n, case, sites, output, steps, traffic):
    cells, boxes, mixed = {
        "octree": {2: (8, 2, 1), 3: (12, 3, 0)},
        "cut": {2: (12, 3, 0), 3: (16, 4, 1)},
        "patch": {2: (8, 1, 1), 3: (8, 1, 1)},
        "uniform": {2: (120, 30, 0), 3: (160, 40, 0)},
    }[case][sites]
    size = 35*(sites-1) + 6*boxes + 8*((n+2)*cells if output else 3*boxes)
    packets = 2*(1 if case == "patch" else sites-1)*steps
    check(traffic["transfer_buffers"] == 2*(sites-1) and traffic["transfer_bytes"] == size and
          traffic["remote_cells"] == cells, f"Expected {cells} remote, {size} B, got {traffic}")
    check(traffic["halo_bytes"] == 8*(n+1)*packets and traffic["halo_buffers"] == packets and
          traffic["validation_reductions"] == steps+1 and traffic["remote_mixed_faces"] == mixed and
          traffic["mixed_faces"] == (0 if case == "uniform" else 1), traffic)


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
        name = f"su_olson_m{n}"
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
        setup = fields("angular_degree=")
        check(setup["angular_degree"] == str(n), "Wrong degree")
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
        for n in (1, 2, 3):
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
            print(f"PASS Su-Olson M{n} FV1 independent closure, mixed owners and native parity", flush=True)


if __name__ == "__main__":
    main()
