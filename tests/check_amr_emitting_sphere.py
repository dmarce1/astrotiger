"""Radial emitting sphere controls for mixed HPX owners and the native solver."""

import argparse
import csv
from functools import lru_cache
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import quadrature, realizable
from check_amr_gray_slab import m1
from check_amr_su_olson import admissible, hll


CASES = {
    "octree": (16, 1, 2, .05, .055, 1.),
    "opaque": (16, 1, 2, .05, .055, 2.),
    "large": (16, 1, 2, .05, 3.e304, 3.e306),
    "patch": (16, 1, 3, .05, .055, 1.5),
    "uniform": (64, 0, 2, .05, .019, 1.),
}
SOLID = 4*math.pi
RADIAL = [(x[1], w) for x, w in quadrature(8)]
ANGULAR = [(x[1], w) for x, w in quadrature(16)]
FULL = [(x[1], w) for x, w in quadrature(64)]
EXACT = ["E_exact", "H_exact", "P_exact", "Q_exact", "R_exact"]


@lru_cache(maxsize=256)
def shell(a, b, chi):
    # Murchikova et al. (2017), Eqs. 29-30. Integrate chord intensities
    # in the native 8 x 16 cell quadrature, resolving the grazing angle.
    moments = [0.] * 5
    for node, weight in RADIAL:
        r = ((a+b) + node*(b-a))/2
        wr = 3 * weight * r*r / (a*a + a*b + b*b)
        limb = math.sqrt(max(0., 1 - 1/(r*r)))
        for side in ((1,) if r > 1 else (-1, 1)):
            for x, w in ANGULAR:
                t = (1+x)/2
                mu = side*(limb + (1-limb)*t*t)
                z = r*mu
                half = math.sqrt(max(0., 1-r*r + z*z))
                chord = 2*half if r > 1 else half + z
                value = wr * w * (1-limb)*t * -math.expm1(-chi*chord)
                for j in range(5):
                    moments[j] += value * mu**j
    return moments


def poly(a, x):
    value = 0.
    for v in reversed(a):
        value = value*x + v
    return value


@lru_cache(maxsize=512)
def entropy(u):
    # Fit the normalized gray entropy law independently (Monreal & Frank,
    # arXiv:0812.3063). Center the powers at the outgoing pole for beams.
    m, e = len(u), u[0]
    shift = 1 if u[1] > .65*e else 0
    target = [math.fsum(math.comb(j, k)*(-shift)**(j-k)*u[k] for k in range(j+1))/e
              for j in range(m)]
    coeff = [1.] + [0.]*(m-1)
    for _ in range(100):
        sums = [0.] * m
        hessian = [0.] * (2*m-1)
        points = []
        for mu, weight in FULL:
            x = mu - shift
            p = poly(coeff, x)
            check(p > 0, "Invalid reference intensity")
            v = weight / p**4
            points.append((x, p, v))
            for j in range(2*m-1):
                if j < m:
                    sums[j] += v
                hessian[j] += 4*v/p
                v *= x
        error = [s-t for s, t in zip(sums, target)]
        if max(map(abs, error)) < 4.e-14:
            high = e*math.fsum(v*(x+shift)**m for x, _, v in points)
            return high, coeff, shift
        a = [hessian[i:i+m] + [v] for i, v in enumerate(error)]
        for i, row in enumerate(a):
            check(row[i] > 0, "Singular entropy reference")
            for other in a[i+1:]:
                f = other[i]/row[i]
                for j in range(i+1, m+1):
                    other[j] -= f*row[j]
        delta = [0.] * m
        for i in reversed(range(m)):
            delta[i] = (a[i][m] - sum(a[i][j]*delta[j] for j in range(i+1, m))) / a[i][i]
        divisor = max(1., max(-2*poly(delta, x)/p for x, p, _ in points))
        coeff = [c + d/divisor for c, d in zip(coeff, delta)]
    raise RuntimeError(f"Unresolved angular reference at {u}")


def close(u):
    return m1(*u)[0] if len(u) == 2 else entropy(tuple(u))[0]


def vacuum(u, high):
    # Subtract the incoming tail from the known full flux. For a beam
    # underresolved on the mapped hemispheres use the original polar
    # support, as the native discrete full/half consistency test requires.
    e, f = u[0], u[1]/u[0]
    if len(u) == 2:
        beta = 3*f/(2 + math.sqrt(4-3*f*f))
        def shape(mu):
            return 3*(1-beta*beta)**3 / ((3+beta*beta)*(1-beta*mu)**4)
    else:
        _, coeff, shift = entropy(tuple(u))
        def shape(mu):
            return 1 / poly(coeff, mu-shift)**4

    def integrate(rule):
        return [math.fsum(w*shape(mu)*mu**j for mu, w in rule) for j in range(1, len(u)+1)]

    target = u[1:] + [high]
    minus = integrate([(-(1+x)/2, w/2) for x, w in FULL])
    plus = integrate([((1+x)/2, w/2) for x, w in FULL])
    if len(u) > 2 and max(abs(l+r-v/e) for l, r, v in zip(minus, plus, target)) > 1.e-11:
        minus = integrate([(mu, w) for mu, w in FULL if mu < 0])
    return [v - e*l for v, l in zip(target, minus)]


def interior(l, r, tau):
    if len(l) == 3:
        return hll(l[:2], r[:2], tau)
    # For a spherical shell the thick-cell guard is on the combined
    # intermediate state, including the isotropic pressure correction.
    out = [.5*(x + a + y - b) for x, a, y, b in zip(l[1:], l, r[1:], r)]
    if tau > 1:
        loss = (l[0] - r[0])*(1 - 1/tau**2)
        donor = [x+a-y+b for x, a, y, b in zip(l[1:], l, r[1:], r)]
        donor[0] -= abs(loss)
        donor[2] -= abs(loss)/3
        if admissible(donor):
            out[0] -= loss/2
            out[2] -= loss/6
    return out


def geometry(case):
    w, _, ratio, *_ = CASES[case]
    lo, hi = (0, 0) if case == "uniform" else (0, 12) if case == "patch" else (4, 8)
    for j in range(w):
        level = int(lo <= j < hi)
        scale = ratio**level
        h = 2/(w*scale)
        for k in range(scale):
            i = j*scale + k
            yield i*h, (i+1)*h, h, level


def reference(n, mesh, end, ratio, chi):
    cells = [shell(a, b, chi)[:n+1] for a, b, _, _ in mesh]
    dtmax = .24 * min(c[2] for c in mesh) / (1/ratio)
    deposited, escaped, time, steps = 0., 0., 0., 0
    while time < end:
        dt = min(dtmax, end-time)
        closed = [u + [close(u)] for u in cells]
        faces = [[0.]*(n+1)]
        for i in range(1, len(cells)):
            a, _, dr, _ = mesh[i]
            depth = 0. if a >= 1 else chi*(mesh[i-1][2]+dr)/2
            faces.append(interior(closed[i-1], closed[i], depth))
        faces.append(vacuum(cells[-1], closed[-1][-1]))
        escaped += dt * SOLID * 4 * faces[-1][0]
        for i, (a, b, _, _) in enumerate(mesh):
            # r^2 dr times the k-th moment equation has geometric source
            # k*r*(M[k-1]-M[k+1]) dr. Integrate it over the entire shell.
            vol = (b**3-a**3)/3
            depth = chi*dt/ratio if b <= 1 else 0.
            for k in range(n+1):
                curvature = k*(b*b-a*a)/2 * (closed[i][k-1] - closed[i][k+1])
                net = a*a*faces[i][k] - b*b*faces[i+1][k] + curvature
                before = cells[i][k] + dt*net/(ratio*vol)
                source = 0. if k%2 else depth/(k+1)
                cells[i][k] = (before + source)/(1 + depth)
                if k == 0:
                    deposited += SOLID*vol*ratio*(cells[i][k] - before)
        time += dt
        steps += 1
    if n == 1:
        for u in cells:
            u.append(close(u))
    return steps, cells, deposited, escaped


def inspect(path, n, case, diagnostics):
    mesh, report = diagnostics
    w, levels, _, _, end, rsla = CASES[case]
    chi = 7500 if case in ("opaque", "large") else 8
    cells = list(geometry(case))
    steps = int(report["steps"])
    check(int(mesh["cells"]) == len(cells) and int(mesh["finest_level"]) == levels, mesh)
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          int(mesh["patches"]) == (2 if case == "patch" else len(cells)//4) and
          mesh["stepping"] == "synchronized" and mesh["layout_changes"] == "0", mesh)
    check(int(mesh["fine_steps"]) == steps and int(mesh["cell_updates"]) == len(cells)*steps, mesh)
    fields = ["E", "F_over_c", "P"] + (["Q"] if n == 3 else [])
    with path.open() as stream:
        rows = csv.DictReader(stream)
        check(rows.fieldnames == ["r"] + fields + EXACT + ["luminosity_over_c", "level", "dx"], "CSV fields")
        rows = [{k: float(v) for k, v in row.items()} for row in rows]
    check(len(rows) == len(cells), "Incomplete mesh")
    # Compare the huge RSLA step with a unit-speed calculation. Keep
    # source, escape and volume sums in those same units.
    scale = rsla if case == "large" else 1.
    physical = rsla / scale
    energy, initial, error = 0., 0., 0.
    for row, (a, b, h, level) in zip(rows, cells):
        check(abs(row["r"] - (a+b)/2) < 1.e-15 and row["dx"] == h and row["level"] == level, row)
        check(all(map(math.isfinite, row.values())), row)
        realizable([row[k] for k in fields])
        exact = shell(a, b, chi)
        check(max(abs(row[k]-v) for k, v in zip(EXACT, exact)) < 2.e-13, (row, exact))
        check(abs(row["luminosity_over_c"] - SOLID*row["r"]**2*row["F_over_c"]) < 2.e-14, row)
        volume = SOLID*(b**3-a**3)/3
        energy += physical * volume * row["E"]
        initial += physical * volume * exact[0]
        error += volume * abs(row["E"] - exact[0])
    deposited, escaped = (float(report[k])/scale for k in ("deposited", "escaped"))
    check(float(report["c_over_chat"]) == rsla and escaped > 0 and
          abs(initial - float(report["initial_energy"])/scale) < 2.e-12 and
          abs(energy - float(report["energy"])/scale) < 2.e-12 and
          abs(energy - initial - deposited + escaped) < 2.e-12 and
          abs(error * 3/(8*SOLID) - float(report["E_L1"])) < 1.e-13 and
          0 <= float(report["energy_residual"]) < 1.e-12, report)
    # Analytic limb intensity is 1-exp(-2*chi*mu) on the outward half.
    # Integrate the exponentially small tail using its integer moments.
    z = 2*chi
    surface = [.5*(1/(k+1) - math.factorial(k)/z**(k+1) *
                    (1 - math.exp(-z)*sum(z**i/math.factorial(i) for i in range(k+1))))
               for k in range(5)]
    check(abs(surface[n+1]/surface[0] - float(report["surface_exact"])) < 1.e-13 and
          abs(close(surface[:n+1])/surface[0] - float(report["surface_closure"])) < 1.e-11, report)
    if levels:
        count, ref, source, escape = reference(n, cells, end/scale, physical, chi)
        worst = [max(abs(r[k] - v[j]) for r, v in zip(rows, ref)) for j, k in enumerate(fields)]
        check(steps == count and max(worst) < 1.e-11 and
              abs(source-deposited) < 2.e-11 and abs(escape-escaped) < 2.e-11,
              (case, n, count, worst, source, escape, report))
        print(f"M{n}", case, "steps", steps, "source", source, "escape", escape,
              "max_errors", worst, flush=True)


def counters(n, case, sites, output, steps, traffic):
    cells, boxes, heated, mixed = {
        "octree": {2: (8, 2, 0, 1), 3: (12, 3, 1, 0)},
        "patch": {2: (4, 1, 0, 1), 3: (4, 1, 0, 1)},
        "uniform": {2: (32, 8, 0, 0), 3: (44, 11, 3, 0)},
    }["octree" if case in ("opaque", "large") else case][sites]
    size = 35*(sites-1) + 6*boxes + 8*(1+heated+((n+1)*cells if output else 3*boxes))
    packets = 2*(1 if case == "patch" else sites-1)*steps
    check(traffic["transfer_buffers"] == 2*(sites-1) and traffic["transfer_bytes"] == size and
          traffic["remote_cells"] == cells, f"Expected {cells} remote, {size} B, got {traffic}")
    check(traffic["halo_bytes"] == 8*(n+1)*packets and traffic["halo_buffers"] == packets and
          traffic["validation_reductions"] == steps+1 and traffic["remote_mixed_faces"] == mixed and
          traffic["mixed_faces"] == (0 if case == "uniform" else 1 if case == "patch" else 2), traffic)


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
        name = f"emitting_sphere_m{n}"
        native = case.startswith("native")
        w, levels, ratio, threshold, end, rsla = CASES["uniform" if native else case]
        if case in ("native_large", "native_unit"):
            w, _, _, _, end, rsla = CASES["large"]
            if case == "native_unit":
                end, rsla = end/rsla, 1.
        folder = root / name / f"{case}-{sites}" / ("reject" if reject else "profile" if output else "silent")
        folder.mkdir(parents=True)
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={name}", f"--grid.cellsPerAxis={w}", f"--run.finalTime={end}",
            f"--grid.order={3 if reject else 1}", f"--radiation.clightRsla={rsla}",
            f"--output.enabled={str(output).lower()}"]
        if case in ("opaque", "large", "native_large", "native_unit"):
            cmd.append("--run.mode=opaque")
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
                if case == "large":
                    check(diagnostics[1]["steps"] == "1", diagnostics)
                    unit, small = run(root, n, "native_unit", 1)
                    huge, large = run(root, n, "native_large", 1)
                    check(unit["steps"] == huge["steps"] == "1" and
                          0 <= float(huge["energy_residual"]) < 1.e-12, huge)
                    with small.open() as a, large.open() as b:
                        first, second = list(csv.DictReader(a)), list(csv.DictReader(b))
                    check(len(first) == len(second) == CASES[case][0], "Native shells")
                    check(all(abs(float(x[k]) - float(y[k])) < 2.e-13
                              for x, y in zip(first, second) for k in x), "Native RSLA profile")
                if case == "uniform":
                    native, old = run(root, n, "native", 1)
                    check(native["steps"] == diagnostics[1]["steps"], "Native clock")
                    stripped = [row.rsplit(b",", 2)[0] for row in profile.splitlines()]
                    check(stripped == old.read_bytes().splitlines(), f"Native M{n} profile mismatch")
            print(f"PASS emitting sphere M{n} FV1 independent closure, mixed owners and native parity", flush=True)


if __name__ == "__main__":
    main()
