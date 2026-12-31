"""Independent finite-volume checks for the periodic, moving gray pulse."""

import sys
import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_emitting_sphere import FULL, close
from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import RULE, realizable
from check_amr_su_olson import admissible, hll, lf

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


C, KB = pc.SPEED_OF_LIGHT, pc.BOLTZMANN
AR = pc.RADIATION_CONSTANT
GAS = KB/(2.33*pc.HYDROGEN_MASS)
GAMMA = 5/3
# Base grid, refinement levels/ratio, final time, c/c_hat, native mode.
CASES = {
    "octree": (48, 1, 2, 4.5e-10, 1., ""),
    "patch": (72, 1, 3, 2.8e-10, 1.5, "dynamic"),
    "rest": (64, 1, 2, 3.7e-10, 2., "rest"),
    "uniform": (64, 0, 2, 5.8e-10, 1., "dynamic_rest"),
    "boost": (64, 0, 2, 5.8e-10, 1.25, "dynamic"),
}


def geometry(case):
    w, levels, ratio, *_ = CASES[case]
    # The Gaussian temperature excess has sigma=24 cm. A 5% tag
    # reaches the central two blocks. Patch mode pads one more each side.
    radius = 0 if not levels else 8 if case == "patch" else 4
    for j in range(w):
        level = int(w//2-radius <= j < w//2+radius)
        dx = 1024/(w*ratio**level)
        for k in range(ratio**level):
            yield (j*ratio**level+k+.5)*dx-512, dx, level


def initial(n, x, boost):
    # Krumholz et al. (2007) section 5.5, He et al. (2024) sections
    # 5.4–5.5. Equal temperatures and constant total isotropic pressure.
    t = 1.e7*(1+math.exp(-.5*(x/24)**2))
    p = 1.2e7*GAS - AR*(t**4 - 1.e28)/3
    e = AR*t**4
    moments = [e, 4*e*boost/(3*C)]
    while len(moments) < n+1:
        moments.append(close(moments))
    return (p/(GAS*t), boost, p), moments


def conserved(g):
    rho, v, p = g
    return rho, rho*v, p/(GAMMA-1) + .5*rho*v*v


def hllc(left, right):
    # Roe-bounded HLLC. Construct the density and energy in the star
    # region from the Rankine–Hugoniot jumps in physical units.
    dl, vl, pl = left
    dr, vr, pr = right
    wl = math.sqrt(dl)/(math.sqrt(dl)+math.sqrt(dr))
    wr = 1-wl
    u = wl*vl + wr*vr
    enthalpy = lambda v, p, d: .5*v*v + GAMMA/(GAMMA-1)*p/d
    H = wl*enthalpy(vl, pl, dl) + wr*enthalpy(vr, pr, dr)
    c = math.sqrt((GAMMA-1)*(H-.5*u*u))
    sl = min(vl-math.sqrt(GAMMA*pl/dl), u-c)
    sr = max(vr+math.sqrt(GAMMA*pr/dr), u+c)
    ql, qr = dl*(sl-vl), dr*(sr-vr)
    contact = (pr-pl+ql*vl-qr*vr)/(ql-qr)
    g, s = (left, sl) if contact >= 0 else (right, sr)
    d, v, p = g
    _, momentum, energy = conserved(g)
    if sl >= 0 or sr <= 0:
        return momentum, momentum*v+p, (energy+p)*v
    pstar = p+d*(s-v)*(contact-v)
    check(sl < contact < sr and pstar > 0, "Expected a regular HLLC star")
    rho = d*(s-v)/(s-contact)
    e = ((s-v)*energy - p*v + pstar*contact)/(s-contact)
    return rho*contact, rho*contact**2+pstar, (e+pstar)*contact


# Alldredge & Schneider (2015), arXiv:1501.03660. The discrete
# realizable set is the convex hull of the ordinate moment vectors.
# Enumerate every triangular facet instead of locating the two tight
# chords as in the solver. Each cubic is nonnegative at all nodes.
def facets(nodes):
    for sign, endpoint in ((1, nodes[0]), (-1, nodes[-1])):
        for a, b in zip(nodes, nodes[1:]):
            if endpoint not in (a, b):
                yield tuple(sign*v for v in (-a*b*endpoint, a*b+endpoint*(a+b), -a-b-endpoint, 1.))


FACETS = list(facets(sorted(mu for mu, _ in FULL)))


def angular_flux(l, r, tau):
    if len(l) == 2:
        return hll(l, r, tau)
    if len(l) == 5 and tau > 1:
        # Test the losing half-state after removing the isotropic
        # jump. Continuous positivity alone can allow a donor outside
        # the 64-point polar hull, even on the first step of W48.
        side, sign = (l, 1) if l[0] > r[0] else (r, -1)
        donor = [a + sign*b for a, b in zip(side, side[1:])]
        loss = abs(l[0]-r[0])*(1-1/tau**2)
        donor[0] -= loss
        donor[2] -= loss/3
        if admissible(donor):
            margin = min(math.fsum(v*c for v, c in zip(donor, plane)) for plane in FACETS)
            if margin < 0:
                print("M3 discrete veto", margin/donor[0], "tau", tau, flush=True)
                return lf(l, r, 0.)
    return lf(l, r, tau)


def faces(old, grid, kappa):
    m1 = len(old[0][1]) == 2
    states = [u if m1 else u+[close(u)] for _, u in old]
    result = []
    for i, (b, _) in enumerate(old):
        a = old[i-1][0]
        tau = kappa*min(a[0], b[0])*(grid[i-1][1]+grid[i][1])/2
        rad = angular_flux(states[i-1], states[i], tau)
        result.append((hllc(a, b), rad))
    return result


def source(u, gas):
    # Per unit optical depth. Evaluate the four-force at the final state
    # without relying on the nonlinear solver or the reported temperature.
    rho, v, p = gas
    beta = v/C
    black = AR*(p/(rho*GAS))**4
    e, f = u[:2]
    if len(u) == 2:
        # He et al. (2024), Eqs. 3–4. Equal absorption and flux mean.
        w = (2*e + math.sqrt(4*e*e-3*f*f))/3
        gamma = 1+.5*beta**2
        rate = gamma*(black-e+beta*f)
        return [rate, beta*rate+gamma*(1-beta*f/w)*(beta*w-f)]
    # Jiang (2021), Eq. 6. Integrate the moving blackbody on independent
    # ordinates, contracting the loss with the next angular moment.
    g = 1-beta**2
    weights = [(a, w*g*g/(1-beta*a[1])**3) for a, w in RULE]
    return [(black*math.fsum(w*a[j] for a, w in weights) - value + beta*h)/math.sqrt(g)
            for j, (value, h) in enumerate(zip(u, u[1:]+[close(u)]))]


def totals(grid, states, rsla):
    def value(pair):
        gas, u = pair
        d, m, e = conserved(gas)
        return d, m + rsla*u[1]/C, e + rsla*u[0]
    return [math.fsum(v*dx for v, (_, dx, _) in zip(component, grid))
            for component in zip(*(value(pair) for pair in states))]


def inspect(path, n, case, diagnostics, old, step, end, dt):
    mesh, report = diagnostics
    w, levels, ratio, _, rsla, mode = CASES[case]
    boost = 0. if mode.endswith("rest") else 3.e7 if mode == "dynamic" else 1.e6
    kappa = 500. if mode.startswith("dynamic") else 100.
    grid = list(geometry(case))
    initial_state = [initial(n, x, boost) for x, _, _ in grid]
    if old is None:
        old = initial_state
    names = ["E", "F_over_c", "P"] + (["Q"] if n == 3 else [])
    with path.open() as stream:
        data = csv.DictReader(stream)
        check(data.fieldnames == ["x"] + names + [
            "rho", "v", "p", "Tgas", "Trad", "x_comoving", "level", "dx"], data.fieldnames)
        rows = [{k: float(v) for k, v in r.items()} for r in data]
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          mesh["layout_changes"] == "0" and mesh["stepping"] == "synchronized" and
          int(mesh["finest_level"]) == levels and int(mesh["fine_steps"]) == step and
          int(mesh["cells"]) == len(rows) == len(grid) and int(mesh["cell_updates"]) == step*len(rows), mesh)
    check(int(report["steps"]) == step and float(report["c_over_chat"]) == rsla, report)
    flux = faces(old, grid, kappa)
    states, residual, error, mixed = [], 0., 0., 0.
    for i, (r, (x, dx, level)) in enumerate(zip(rows, grid)):
        check(all(map(math.isfinite, r.values())) and (r["x"], r["dx"], r["level"]) == (x, dx, level), r)
        check(abs(r["x_comoving"]-math.remainder(x-boost*end, 1024)) < 2.e-13, r)
        u = [r[k] for k in names]
        realizable(u)
        if n == 1:
            pressure_m1 = u.pop()
            check(math.isclose(pressure_m1, close(u), rel_tol=1.e-14), r)
        gas = rho, v, pressure = r["rho"], r["v"], r["p"]
        check(rho > 0 and pressure > 0 and abs(v) < C and
              math.isclose(r["Tgas"], pressure/(rho*GAS), rel_tol=1.e-14) and
              math.isclose(r["Trad"], (u[0]/AR)**.25, rel_tol=1.e-14), r)
        states.append((gas, u))
        g0, u0 = old[i]
        left, right = flux[i], flux[(i+1) % len(grid)]
        if level != grid[i-1][2]:
            mixed += abs(left[0][0])+abs(left[1][0])/C
        pred = [x0 + dt/dx*(l-rh) for x0, l, rh in zip(conserved(g0), left[0], right[0])]
        rad = [x0 + C*dt/(dx*rsla)*(l-rh) for x0, l, rh in zip(u0, left[1], right[1])]
        mass, momentum, energy = conserved(gas)
        error = max(error, abs(mass-pred[0])/rho,
                    abs(momentum-pred[1]+rsla*(u[1]-rad[1])/C)/math.sqrt(rho*pressure),
                    abs(energy-pred[2]+rsla*(u[0]-rad[0]))/energy)
        depth = C*dt*kappa*rho/rsla
        # Stiff source residuals are amplified by the optical depth. Scale
        # by the diagonal of the backward Euler equation.
        residual = max(residual, *(abs(actual-predicted-depth*s)/((1+depth)*u[0])
                       for actual, predicted, s in zip(u, rad, source(u, gas))))
    check(error < 3.e-12 and residual < (2.e-9 if n == 1 else 3.e-12),
          (case, n, step, "conservation", error, "implicit", residual))
    check((mixed > 0) == bool(levels), (case, mixed))
    before, after = totals(grid, initial_state, rsla), totals(grid, states, rsla)
    for key, start, finish, scale in zip(("mass", "momentum", "energy"), before, after,
                                         (before[0], max(abs(before[1]), before[2]/C), before[2])):
        check(max(abs(start-finish), abs(float(report[key])-finish),
                  abs(float(report["initial_"+key])-start)) < 3.e-12*scale, (key, start, finish, report))
    peak = max(r["Tgas"] for r in rows)
    change = max(abs(r["v"]-boost) for r in rows)
    check(change > 0 and float(report["max_delta_v"]) == change and float(report["max_Tgas"]) == peak and
          0 <= float(report["energy_residual"]) < 3.e-12, report)
    print(f"M{n}", case, len(grid), step, "implicit", residual, "balance", error, "mixed", mixed, flush=True)
    return states


def counters(n, case, sites, output, diagnostics, traffic):
    mesh, report = diagnostics
    steps, cells = int(report["steps"]), int(mesh["cells"])
    remote = traffic["remote_cells"]
    mixed = traffic["remote_mixed_faces"]
    check(0 < remote < cells and traffic["transfer_buffers"] == 2*(sites-1), traffic)
    check(traffic["halo_bytes"] == 16*sites*((n+5)*steps+1) and
          traffic["halo_buffers"] == sites*(1 if sites == 2 else 2)*steps and
          traffic["validation_reductions"] == steps+1, traffic)
    if CASES[case][1]:
        check(traffic["mixed_faces"] == 2 and 0 < mixed <= 2 and
              traffic["remote_active_mixed_faces"] == mixed, traffic)
    else:
        check(traffic["mixed_faces"] == mixed == traffic["remote_active_mixed_faces"] == 0, traffic)
    # The first cut on a mixed octree is the periodic seam, observed
    # by rank 0. Patch cuts occur after the leftmost block, on peers.
    boxes = (2 if sites == 3 else 1) if case == "patch" else remote//4
    peer_flags = mixed if case == "patch" else max(mixed-1, 0)
    expected = 29*(sites-1) + 6*boxes + 8*(peer_flags + ((n+5)*remote if output else 8*boxes))
    check(traffic["transfer_bytes"] == expected, (traffic, expected))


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

    def run(root, n, case, sites, end, output=True, native=False, reject=False, alias=False):
        name = f"advected_pulse_m{n}"
        requested = "advected_pulse" if alias else name
        w, levels, ratio, _, rsla, mode = CASES[case]
        label = "reject" if reject else "native" if native else str(end) if output else "silent"
        folder = root / requested / f"{case}-{sites}" / label
        folder.mkdir(parents=True)
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={requested}", f"--grid.cellsPerAxis={w}", f"--run.finalTime={end}",
            f"--grid.order={3 if reject else 1}", f"--radiation.clightRsla={rsla}",
            f"--output.enabled={str(output).lower()}"]
        if mode:
            cmd.append(f"--run.mode={mode}")
        if not native:
            layout = "patch" if case == "patch" else "octree"
            cmd += [f"--amr.layout={layout}", f"--amr.levels={levels}", f"--amr.ratio={ratio}",
                    "--amr.threshold=0.05", "--amr.subcycle=false", "--amr.regridInterval=0"]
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
        if sites > 1:
            traffic = {k: int(v) for k, v in fields(f"localities={sites} ").items()}
            counters(n, case, sites, output, diagnostics, traffic)
            print(name, folder.parent.name, folder.name, traffic, flush=True)
        return diagnostics, path

    with tempfile.TemporaryDirectory() as tmp:
        root = args.work or Path(tmp)
        if args.work:
            root.mkdir()
        for n in (1, 2, 3):
            run(root, n, "octree", 2, CASES["octree"][3], reject=True)
            for case, (w, levels, ratio, end, rsla, _) in CASES.items():
                # Reconstruct every prefix. In these cases radiation sets the
                # CFL. Round a prefix down if the seconds-to-code conversion
                # would otherwise advance one ulp into the next step.
                cap = .48*(1024/(w*ratio**levels))/(1/rsla)
                old, clock, step = None, 0., 0
                while clock < end*C:
                    target = min(clock+cap, end*C)
                    t = end if target == end*C else target/C
                    while t*C > target:
                        t = math.nextafter(t, 0.)
                    diagnostics, path = run(root, n, case, 1, t)
                    step += 1
                    old = inspect(path, n, case, diagnostics, old, step, t, (target-clock)/C)
                    clock = target
                profile = path.read_bytes()
                for sites in (2, 3):
                    if launch[sites]:
                        actual, other = run(root, n, case, sites, end)
                        check(actual == diagnostics and other.read_bytes() == profile, "HPX parity")
                check(run(root, n, case, 2, end, False)[0] == diagnostics, "Silent diagnostics")
                if case == "octree" and n == 1:
                    actual, other = run(root, n, case, 2, end, alias=True)
                    check(actual == diagnostics and other.read_bytes() == profile, "M1 alias")
                if not levels:
                    native, other = run(root, n, case, 1, end, native=True)
                    check(native["steps"] == diagnostics[1]["steps"], "Native clock")
                    stripped = [row.rsplit(b",", 2)[0] for row in profile.splitlines()]
                    check(stripped == other.read_bytes().splitlines(), f"Native M{n} profile mismatch")
            print(f"PASS advected pulse M{n} transport, gas exchange, mixed owners and native parity", flush=True)


if __name__ == "__main__":
    main()
