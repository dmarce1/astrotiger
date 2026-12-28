"""Check the native moving-gas slab update on uniform and mixed HPX owners."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import FIELDS, RULE, closure, realizable


# W80 tags base cells [16,24) and [56,64). Both three-site cuts hit
# refinement transitions. W40 tests the chi*dx=1 boundary.
CASES = {
    "octree": (80, 1, 2, .075, .0105, 1),
    "patch": (96, 1, 3, .061, .008, 2),
    "uniform": (64, 0, 2, .085, .021, 1),
    "edge": (40, 1, 2, .135, .007, 1),
}
TRACE = (0, 2, 4, 6, 9)


def m1(e, f):
    # Levermore pressure and the characteristic speeds of the 2x2 system.
    s = math.sqrt(4 - 3*(f/e)**2)
    p = (5 - 2*s) * e / 3
    b = 3*f / ((2 + s)*e)
    a = 1 / math.sqrt(3)
    return p, (b - a) / (1 - a*b), (b + a) / (1 + a*b)


def faces(states, n):
    # Physical flux of mu^j is the next angular moment. Invert the
    # entropy independently at each old mean, before gas exchange.
    if n == 1:
        data = [m1(*u) for u in states]
        out = []
        for i, r in enumerate(states):
            l = states[i-1]
            pl, al, bl = data[i-1]
            pr, ar, br = data[i]
            a, b = min(0., al, ar), max(0., bl, br)
            out.append([(b*fl - a*fr + a*b*(vr - vl)) / (b - a)
                        for fl, fr, vl, vr in zip((l[1], pl), (r[1], pr), l, r)])
        return out
    flux = [u[1:] + [closure(u)] for u in states]
    return [[.5*(fl + fr - (vr - vl)) for fl, fr, vl, vr in zip(flux[i-1], flux[i], states[i-1], r)]
            for i, r in enumerate(states)]


def source(u, gas, beta):
    # Check the backward Euler equations directly at the reported solution,
    # without using an iterative matter solver or the driver's temperature.
    e, f = u[:2]
    black = 1.e-4 * ((gas - .5*beta**2) / .01)**4
    if len(u) == 2:
        # Mixed-frame M1, as in He, Wibking & Krumholz (2024).
        w = (2*e + math.sqrt(4*e*e - 3*f*f)) / 3
        factor = 1 - beta*f / w
        shift = (1 + beta**2) * factor * beta * (f - w*beta)
        lorentz = 1 + .5*beta**2
        se = lorentz * (10*(black - e + beta*f + shift) - 40*shift)
        return [se, beta*se + 40*lorentz*factor*(beta*w - f)]
    # Jiang (2021), arXiv:2102.02212, Eq. 6. Integrate emission on
    # independent ordinates rather than using the native tensor formulas.
    g = 1 - beta**2
    comoving = (e - 2*beta*f + beta*beta*u[2]) / g
    gain = 10*black + 30*comoving
    weights = [(powers, weight*g*g / (1 - beta*powers[1])**3) for powers, weight in RULE]
    higher = u[1:] + [closure(u)]
    return [(gain*math.fsum(w * powers[j] for powers, w in weights)
             - 40*(v - beta*h)) / math.sqrt(g) for j, (v, h) in enumerate(zip(u, higher))]


def initial(x, dx, n, mixed):
    avg = math.cos(math.tau*x)
    if mixed:
        avg = (math.sin(math.tau*(x + dx/2)) - math.sin(math.tau*(x - dx/2))) / (math.tau*dx)
    e = 1.e-4 * (1 + .25*avg)
    return [e / (j + 1) if j % 2 == 0 else 0. for j in range(n + 1)], .01005, .01


def inspect(path, n, case, diagnostics, old, dt):
    mesh, report = diagnostics
    width, levels, ratio, _, _, rsla = CASES[case]
    names = FIELDS[:max(3, n + 1)]
    with path.open() as stream:
        data = csv.DictReader(stream)
        check(data.fieldnames == ["x"] + names + ["gas_energy", "gas_momentum", "level", "dx"],
              data.fieldnames)
        rows = [{k: float(v) for k, v in r.items()} for r in data]
    check(len(rows) == int(mesh["cells"]) and int(mesh["finest_level"]) == levels, mesh)
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          mesh["layout_changes"] == "0" and mesh["stepping"] == "synchronized", mesh)
    check(int(mesh["fine_steps"]) == int(report["steps"]) and
          int(mesh["cell_updates"]) == len(rows) * int(report["steps"]), mesh)
    check(float(report["radiation.clightRsla"]) == rsla, report)
    geometry = [(r["x"], r["dx"], r["level"]) for r in rows]
    check({r["level"] for r in rows} == set(range(levels + 1)), "Missing level")
    edge, scale = 0, ratio**levels
    for x, h, level in geometry:
        stride = ratio**(levels - int(level))
        check(h == stride/(width*scale) and abs(x - (edge + stride/2)/(width*scale)) < 3.e-16, (x, h))
        edge += stride
    check(edge == width*scale, "Incorrect leaf coverage")
    if old is None:
        prior = [initial(x, h, n, levels) for x, h, _ in geometry]
    else:
        previous, prior = old
        check(previous == geometry, "Unexpected regrid")
    flux = faces([p[0] for p in prior], n)
    states, worst, imbalance = [], 0., 0.
    for i, r in enumerate(rows):
        u = [r[k] for k in names]
        gas, mx, dx = r["gas_energy"], r["gas_momentum"], r["dx"]
        realizable(u)
        check(math.isfinite(gas) and abs(mx) < 1 and gas > .5*mx*mx, "Invalid material")
        if n == 1:
            check(abs(u[2] - m1(*u[:2])[0]) < 2.e-19, "M1 pressure")
            u.pop()
        states.append((u, gas, mx))
        a, eg, px = prior[i]
        predicted = [v + dt/(dx*rsla)*(l-rf)
                     for v, l, rf in zip(a, flux[i], flux[(i+1) % len(rows)])]
        imbalance = max(imbalance, abs(gas - eg + rsla*(u[0] - predicted[0])),
                        abs(mx - px + rsla*(u[1] - predicted[1])))
        force = source(u, gas, mx)
        worst = max(worst, *(abs(v - p - dt/rsla*s) for v, p, s in zip(u, predicted, force)))
    # M1 stops at 1e-9 relative to E, higher orders at 2e-13.
    check(worst < (2.e-13 if n == 1 else 5.e-17) and imbalance < 1.e-17,
          f"M{n} {case} source residual {worst}, local imbalance {imbalance}")
    for material, radiation, name, target in (("gas_energy", "E", "energy", .01005 + rsla*1.e-4),
                                               ("gas_momentum", "F", "momentum", .01)):
        total = math.fsum(r["dx"] * (r[material] + rsla*r[radiation]) for r in rows)
        check(abs(total - target) < 1.e-15 and abs(total - float(report[name])) < 1.e-15, report)
    check(max(abs(gas - .01005) for _, gas, _ in states) > 1.e-8 and
          max(abs(mx - .01) for _, _, mx in states) > 1.e-8 and
          max(abs(u[1]) for u, _, _ in states) > 1.e-8, "Missing gas exchange or transport")
    print(f"M{n}", case, len(rows), "steps", report["steps"], "residual", worst,
          "balance", imbalance, flush=True)
    return geometry, states


def counters(n, sites, output, diagnostics, traffic):
    mesh, report = diagnostics
    steps, cells = int(report["steps"]), int(mesh["cells"])
    remote = traffic["remote_cells"]
    check(0 < remote < cells and traffic["transfer_buffers"] == 2*(sites - 1), traffic)
    check(traffic["halo_bytes"] == 16*TRACE[n]*sites*steps and
          traffic["halo_buffers"] == sites*(1 if sites == 2 else 2)*steps and
          traffic["validation_reductions"] == steps + 1, traffic)
    fixed = 33*(sites - 1)
    if mesh["layout"] == "octree":
        check(remote % 2 == 0, traffic)
        expected = fixed + 6*(remote//2) + (8*(n + 3)*remote if output else 16*(remote//2))
        check(traffic["transfer_bytes"] == expected, traffic)
    else:
        box_bytes = traffic["transfer_bytes"] - fixed - (8*(n + 3)*remote if output else 0)
        cost = 6 if output else 22
        check(box_bytes % cost == 0 and sites - 1 <= box_bytes // cost < int(mesh["patches"]), traffic)
    check(0 <= traffic["remote_mixed_faces"] <= traffic["mixed_faces"] and
          (traffic["mixed_faces"] > 0) == (mesh["finest_level"] == "1"), traffic)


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

    def run(root, n, case, sites, t, output=True):
        name = f"radiation_m{n}"
        native = case == "native"
        w, levels, ratio, threshold, _, rsla = CASES["uniform" if native else case]
        folder = root / name / f"{case}-{sites}" / (str(t) if output else "silent")
        folder.mkdir(parents=True)
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={name}", f"--grid.cellsPerAxis={w}", f"--run.finalTime={t}",
            "--grid.order=1", f"--radiation.clightRsla={rsla}", f"--output.enabled={str(output).lower()}"]
        if not native:
            layout = "patch" if case == "patch" else "octree"
            cmd += [f"--amr.layout={layout}", f"--amr.levels={levels}", f"--amr.ratio={ratio}",
                    f"--amr.threshold={threshold}", "--amr.subcycle=false", "--amr.regridInterval=0"]
            if layout == "octree":
                cmd.append("--amr.blockSize=2")
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]
        result = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=90)
        (folder / "driver.log").write_text(result.stdout)
        path = folder / (name + ".csv")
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
        if sites > 1:
            traffic = {k: int(v) for k, v in fields(f"localities={sites} ").items()}
            counters(n, sites, output, diagnostics, traffic)
            print(name, folder.parent.name, folder.name, traffic, flush=True)
            if case == "octree" and sites == 3:
                check(traffic["remote_mixed_faces"] == 2, "Missing remote coarse/fine work")
        return diagnostics, path

    with tempfile.TemporaryDirectory() as tmp:
        root = args.work or Path(tmp)
        if args.work:
            root.mkdir()
        for n in (1, 2, 3, 4):
            for case, (width, levels, ratio, _, end, rsla) in CASES.items():
                # Reproduce every intermediate profile via a prefix run.
                # Only the final step is permitted to be shorter than CFL.
                cap = (.8 if n == 1 else .6) * (1 / (width * ratio**levels)) * rsla
                old, t, steps = None, 0., 0
                while t < end:
                    next_t = min(end, t + cap)
                    diagnostics, path = run(root, n, case, 1, next_t)
                    steps += 1
                    check(int(diagnostics[1]["steps"]) == steps, "Wrong native clock")
                    old = inspect(path, n, case, diagnostics, old, next_t - t)
                    t = next_t
                profile = path.read_bytes()
                for sites in (2, 3):
                    if launch[sites]:
                        actual, other = run(root, n, case, sites, end)
                        check(actual == diagnostics and other.read_bytes() == profile, "HPX parity")
                check(run(root, n, case, 2, end, False)[0] == diagnostics, "Silent diagnostics")
                if case == "uniform":
                    native, original = run(root, n, "native", 1, end)
                    check(native["steps"] == diagnostics[1]["steps"], "Native clock")
                    stripped = [row.rsplit(b",", 2)[0] for row in profile.splitlines()]
                    check(stripped == original.read_bytes().splitlines(), f"Native M{n} profile mismatch")
            print(f"PASS radiation_m{n} FV1 gray exchange, mixed owners and native parity", flush=True)


if __name__ == "__main__":
    main()
