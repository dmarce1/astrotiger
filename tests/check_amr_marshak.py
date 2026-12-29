"""Independent FV1 Marshak half-range transport and stationary matter checks."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import FIELDS, quadrature, realizable
from check_amr_gray_slab import m1


COLD = 1.e-12
# The optical-depth indicator tags only the first tile. Patches include
# one extra tile to the right, with no wrap across the physical baths.
CASES = {
    "octree": (12, 1, 2, .05, .19, 1),
    "patch": (16, 1, 3, .05, .215, 2),
    "cut": (24, 1, 2, .05, .215, 2),
    "uniform": (256, 0, 2, .05, .007, 2),
}
RULE = list(quadrature(40))


def fit(u):
    # Gray entropy dual (Monreal & Frank, arXiv:0812.3063, Eqs. 14-15).
    # Recover the entire angular intensity, including its normalization,
    # so the boundary integral is independent of the full-range closure.
    m = len(u)
    a = [1.] + [0.] * (m - 1)
    for _ in range(40):
        moments, gram = [0.] * (m + 1), [0.] * (2*m - 1)
        for powers, weight in RULE:
            p = sum(v*x for v, x in zip(a, powers))
            check(p > 0, "Nonpositive angular denominator")
            intensity = weight / p**4
            for j in range(m + 1):
                moments[j] += intensity * powers[j]
            for j in range(2*m - 1):
                gram[j] += 4 * intensity / p * powers[j]
        residual = [moments[j] - v / u[0] for j, v in enumerate(u)]
        if max(map(abs, residual)) < 1.e-14:
            return u[0] * moments[m], a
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
            delta[i] = (row[m] - sum(row[j]*delta[j] for j in range(i + 1, m))) / row[i]
        # Limit the relative change of the positive polynomial in one step.
        damping = max(1., max(-2*sum(d*x for d, x in zip(delta, powers)) /
                              sum(v*x for v, x in zip(a, powers)) for powers, _ in RULE))
        a = [v + d/damping for v, d in zip(a, delta)]
    raise RuntimeError(f"Unresolved reference closure {u}")


def wall(e, a, sign, bath):
    # Direct half-range integration, including the incoming isotropic bath.
    result = [0.] * len(a)
    for powers, w in RULE:
        mu = sign * (powers[1] + 1) / 2
        value = e / sum(v * mu**j for j, v in enumerate(a))**4
        for j in range(len(a)):
            result[j] += w/2 * (value * mu**(j+1) + bath * (-mu)**(j+1))
    return result


def faces(states, sizes, plain):
    degree = len(states[0]) - 1
    if degree == 1:
        data = [m1(*u) for u in states]
        left, right = (fit(states[i])[1] for i in (0, -1))
    else:
        fits = [fit(u) for u in states]
        left, right = fits[0][1], fits[-1][1]
        flux = [u[1:] + [f[0]] for u, f in zip(states, fits)]
    result = [wall(states[0][0], left, -1, 4.)]
    for i in range(1, len(states)):
        l, r = states[i-1], states[i]
        if degree == 1:
            pl, al, bl = data[i-1]
            pr, ar, br = data[i]
            a, b = min(0., al, ar), max(0., bl, br)
            tau = 0 if i in plain else 100 * (sizes[i-1] + sizes[i]) / 2
            result.append([(b*l[1] - a*r[1] + a*b*(r[0] - l[0])/max(1., tau)**2) / (b - a),
                           (b*pl - a*pr + a*b*(r[1] - l[1])) / (b - a)])
        else:
            result.append([.5*(fl + vl + fr - vr)
                           for fl, fr, vl, vr in zip(flux[i-1], flux[i], l, r)])
    result.append(wall(states[-1][0], right, 1, COLD))
    return result


def reference(n, sizes, end, ratio):
    states = [[COLD/(j+1) if j % 2 == 0 else 0. for j in range(n+1)] for _ in sizes]
    gas = [COLD] * len(sizes)
    time, steps, incident, retries = 0., 0, 0., 0
    while time < end:
        dt = min(end - time, .4 * min(sizes) * ratio)
        delta = dt / ratio
        plain = set()
        while True:
            flux = faces(states, sizes, plain)
            result, heat = [], []
            for i, dx in enumerate(sizes):
                old = states[i]
                u = [v + delta*(l-r)/dx for v, l, r in zip(old, flux[i], flux[i+1])]
                # Backward Euler: the radiation-material difference decays
                # with (1+R)*chi, while material+R*E stays constant locally.
                z = 100 * delta
                gain = z*(gas[i] - u[0]) / (1 + (1 + ratio)*z)
                heat.append(gas[i] - ratio*gain)
                result.append([u[0] + gain] + [
                    (u[j] + ((gain + z*(u[0] + gain))/(j+1) if j % 2 == 0 else 0.))/(1 + z)
                    for j in range(1, n+1)])
            bad = [i for i, u in enumerate(result) if abs(u[1]) > u[0]]
            if not bad:
                break
            # The shortened 13th step violates causality on the original
            # thick HLL flux. Replay both faces from the old solution.
            check(n == 1 and steps == 12 and bad == [12] and not plain, (steps, bad))
            e, f = result[12]
            if len(sizes) == 32:
                check(abs(f/e - 1.02224797627712) < 1.e-10, (e, f))
            print("M1 rejected", steps+1, "cell", bad[0], "F/E", f/e, flush=True)
            plain.update((12, 13))
            retries += 1
        states, gas = result, heat
        incident += dt * (flux[0][0] - flux[-1][0])
        time += dt
        steps += 1
    return steps, retries, incident, [u + [g] for u, g in zip(states, gas)]


def inspect(path, n, case, diagnostics):
    mesh, report = diagnostics
    w, levels, ratio, _, end, rsla = CASES[case]
    fine = {"octree": 4, "patch": 8, "cut": 6, "uniform": 0}[case]
    sizes = [1/(w*ratio)] * (ratio*fine) + [1/w] * (w-fine)
    steps = int(report["steps"])
    check(int(mesh["cells"]) == len(sizes) and int(mesh["finest_level"]) == levels, mesh)
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          int(mesh["patches"]) == (2 if case == "patch" else len(sizes)//(6 if case == "cut" else 4)) and
          mesh["stepping"] == "synchronized" and mesh["layout_changes"] == "0", mesh)
    check(int(mesh["fine_steps"]) == steps and int(mesh["cell_updates"]) == len(sizes)*steps, mesh)
    fields = FIELDS[:n+1] + ["material"]
    with path.open() as stream:
        rows = csv.DictReader(stream)
        check(rows.fieldnames == ["x"] + fields + ["level", "dx"], "CSV fields")
        rows = [{k: float(v) for k, v in row.items()} for row in rows]
    check(len(rows) == len(sizes), "Incomplete mesh")
    for i, (row, h) in enumerate(zip(rows, sizes)):
        level = int(i < fine*ratio)
        x = (i + .5 if level else i - fine*(ratio-1) + .5)*h
        check((row["x"], row["dx"], row["level"]) == (x, h, level), row)
        u = [row[k] for k in fields[:-1]]
        check(abs(u[1]) < u[0] and row["material"] > 0 and all(map(math.isfinite, row.values())), row)
        if n > 1:
            realizable(u)
    total = math.fsum(h*(rsla*r["E"] + r["material"]) for r, h in zip(rows, sizes))
    incident = float(report["net_incident"])
    check(0 < incident <= end and abs(total - float(report["energy"])) < 1.e-14 and
          abs(total - incident - (1 + rsla)*COLD) < 1.e-14, report)
    for side, i in (("left", 0), ("right", -1)):
        check(math.isclose(rows[i]["material"], float(report["material_" + side]), rel_tol=1.e-14), report)
    if levels:
        count, retries, budget, ref = reference(n, sizes, end, rsla)
        check(retries == int(report["flux_retries"]) == int(n == 1 and case in ("cut", "patch")),
              (case, retries, report))
        if retries:
            # Resolve the small, corrected leading edge independently of
            # the absolute norm at the hot wall.
            for i in (11, 12, 13):
                for k, target in zip(fields, ref[i]):
                    check(abs(rows[i][k] - target) < 1.e-9 * ref[i][0], (i, k, rows[i], ref[i]))
        worst = [max(abs(r[k] - v[j]) for r, v in zip(rows, ref)) for j, k in enumerate(fields)]
        check(steps == count and abs(incident - budget) < 1.e-12 and max(worst) < 2.e-12,
              (n, case, count, budget, worst, report))
        if case == "octree":
            check(rows[8]["E"] > COLD and rows[8]["material"] > COLD, "Front did not cross owner cut")
        print(f"M{n}", case, "steps", count, "incident", budget, "max_errors", worst, flush=True)


def counters(n, case, sites, output, steps, traffic):
    cells, boxes, mixed = {
        "octree": {2: (8, 2, 1), 3: (12, 3, 0)},
        "cut": {2: (12, 2, 0), 3: (18, 3, 1)},
        "patch": {2: (8, 1, 1), 3: (8, 1, 1)},
        "uniform": {2: (128, 32, 0), 3: (172, 43, 0)},
    }[case][sites]
    size = 35*(sites-1) + 6*boxes + 8*((n+2)*cells if output else boxes+1)
    packets = 2*(1 if case == "patch" else sites-1)*steps
    check(traffic["transfer_buffers"] == 2*(sites-1) and traffic["transfer_bytes"] == size and
          traffic["remote_cells"] == cells, f"Expected {cells} remote, {size} B, got {traffic}")
    retries = int(n == 1 and case in ("patch", "cut"))
    check(traffic["halo_bytes"] == 8*(n+1)*packets and traffic["halo_buffers"] == packets and
          traffic["validation_reductions"] == steps+1+retries and traffic["remote_mixed_faces"] == mixed and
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
        name = "marshak" if n == 1 else f"marshak_m{n}"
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
                cmd.append("--amr.blockSize=6" if case == "cut" else "--amr.blockSize=4")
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
        report["flux_retries"] = setup["flux_retries"]
        check(int(report["flux_retries"]) == int(n == 1 and case in ("cut", "patch")), report)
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
        for n in (1, 2, 3, 4):
            run(root, n, "octree", 2, reject=True)
            for case in CASES:
                if case == "cut" and n != 1:
                    continue
                diagnostics, path = run(root, n, case, 1)
                profile = path.read_bytes()
                for sites in (2, 3):
                    if launch[sites]:
                        actual, other = run(root, n, case, sites)
                        check(actual == diagnostics and other.read_bytes() == profile, "HPX parity")
                check(run(root, n, case, 2, False)[0] == diagnostics, "Silent diagnostics")
                if case == "uniform":
                    native, old = run(root, n, "native", 1)
                    check(all(native[k] == diagnostics[1][k] for k in ("steps", "net_incident", "material_left", "material_right")), "Native clock and boundary budget")
                    stripped = [row.rsplit(b",", 2)[0] for row in profile.splitlines()]
                    check(stripped == old.read_bytes().splitlines(), f"Native M{n} profile mismatch")
            print(f"PASS Marshak M{n} FV1 independent closure, mixed owners and native parity", flush=True)


if __name__ == "__main__":
    main()
