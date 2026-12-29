"""Check mixed periodic radiative acoustic waves against an independent eigenmode."""

import argparse
import cmath
import csv
from functools import lru_cache
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_advected_pulse import AR, C, GAMMA, angular_flux, conserved, hllc
from check_amr_emitting_sphere import close
from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import RULE, quadrature, realizable


# Width, levels, refinement ratio, time in cm/c, c/c_hat, mode, threshold.
CASES = {
    "octree": (48, 1, 2, .013, 1., "", .8),
    "patch": (96, 1, 3, .006, 1.5, "thick", .95),
    "thick": (64, 1, 2, .019, 2., "thick", .9),
    "uniform": (48, 0, 2, .024, 1., "", .8),
    "uniform_thick": (64, 0, 2, .026, 1.5, "thick", .9),
}
P, AMP, K = .01, 1.e-6, math.tau


def geometry(case):
    w, levels, ratio, *_ = CASES[case]
    # Base blocks of four cells around the two density extrema. Buffered
    # patch tiles reach one block beyond the tagged tiles at each end.
    radius = 0 if not levels else 12 if case == "patch" else 8
    for j in range(w):
        level = int(min(j, w-1-j, abs(j+.5-w/2)) < radius)
        scale = ratio**level
        dx = 1/(w*scale)
        for k in range(scale):
            yield (j*scale+k+.5)*dx, dx, level


@lru_cache(maxsize=None)
def eigenmode(n, chi, energy, ratio):
    # Jiang et al. (2014), section 5.6. Linearize at isotropy using the
    # N+1 Gauss ordinates. Their top Legendre polynomial vanishes, so the
    # truncated angular response is diagonal in ordinate space (Lewis &
    # Miller, Computational Methods of Neutron Transport, Ch. 3). Determine
    # the gas pressure from total energy and the speed from total momentum.
    nodes = list(quadrature(n+1))

    def solve(z, e):
        def radiation(p):
            rays = [(a, w*4*e*chi*(p/P-1+z*a[1])/(chi+1j*K*(a[1]-ratio*z))) for a, w in nodes]
            return [sum(a[j]*v for a, v in rays) for j in range(max(n+1, 3))]

        def imbalance(p):
            u = radiation(p)
            return (GAMMA*P-p)*z/(GAMMA-1) + u[1]-ratio*z*u[0]

        a, b = imbalance(0), imbalance(P)
        p = P*a/(a-b)
        u = radiation(p)
        return p+u[2]-z*(z+ratio*u[1]), p, u[:n+1]

    # Follow the right-going gas branch with complex secant steps.
    z = complex(math.sqrt(GAMMA*P))
    for i in range(1, 17):
        e = energy*i/16
        old = z+.0001j
        prev = solve(old, e)[0]
        for _ in range(24):
            error, p, u = solve(z, e)
            if abs(error) < 2.e-15:
                break
            old, z, prev = z, z-error*(z-old)/(error-prev), error
        else:
            raise RuntimeError("Acoustic root failed to converge")
        check(z.real > 0 and z.imag < 0, z)
    return z, p, u


def initial(x, mode, energy):
    z, p, u = mode
    wave = AMP*cmath.exp(1j*K*x)
    def delta(value):
        return (wave*value).real
    return (1+wave.real, delta(z), P+delta(p)), [
        delta(v) + (0 if j % 2 else energy/(j+1)) for j, v in enumerate(u)]


def fit(grid, states):
    # Weighted least squares on centre samples. Solve the two real normal
    # equations directly, without the driver's complex mirror correction.
    c, s, cs, a, b = [], [], [], [], []
    for (x, h, _), (gas, _) in zip(grid, states):
        co, si = math.cos(K*x), -math.sin(K*x)
        y = (gas[0]-1)/AMP
        c.append(h*co*co)
        s.append(h*si*si)
        cs.append(h*co*si)
        a.append(h*y*co)
        b.append(h*y*si)
    cc, ss, cross, real, imag = map(math.fsum, (c, s, cs, a, b))
    return complex(real*ss-imag*cross, imag*cc-real*cross)/(cc*ss-cross*cross)


def wave_check(report, z, signal, t):
    exact = cmath.exp(-1j*K*t*z)
    measured = z.real - cmath.phase(signal/exact)/(K*t)
    expected = dict(phase_speed=z.real, damping=-K*z.imag, measured_speed=measured,
                    measured_damping=-math.log(abs(signal))/t, measured_amplitude=abs(signal),
                    mode_error=abs(signal-exact))
    for key, value in expected.items():
        # The density samples resolve a one-ppm signal. Phase and log
        # amplitude are both divided by the small measurement interval.
        tol = 3.e-12 if key in ("phase_speed", "damping") else 2.e-9
        if key in ("measured_speed", "measured_damping"):
            tol /= t
        check(abs(float(report[key])-value) < tol, (key, report, value))
    check(abs(signal-exact) < .01, (signal, exact))


def fluxes(states, grid, chi):
    moments = [u if len(u) == 2 else u+[close(u)] for _, u in states]
    return [(hllc(states[i-1][0], gas),
             angular_flux(moments[i-1], moments[i], chi*(grid[i-1][1]+grid[i][1])/2))
            for i, (gas, _) in enumerate(states)]


def source(u, gas, energy):
    # Absorption and extinction coincide. Check the implicit equations
    # from the new state in units of the background rest energy density.
    rho, beta, p = gas
    black = energy*(p/(P*rho))**4
    e, f = u[:2]
    if len(u) == 2:
        w = (2*e + math.sqrt(4*e*e-3*f*f))/3
        gamma = 1+.5*beta**2
        rate = gamma*(black-e+beta*f)
        return [rate, beta*rate+gamma*(1-beta*f/w)*(beta*w-f)]
    g = 1-beta**2
    weights = [(a, w*g*g/(1-beta*a[1])**3) for a, w in RULE]
    return [(black*math.fsum(w*a[j] for a, w in weights) - value + beta*h)/math.sqrt(g)
            for j, (value, h) in enumerate(zip(u, u[1:]+[close(u)]))]


def totals(grid, states, rsla):
    def value(pair):
        gas, u = pair
        d, m, e = conserved(gas)
        return d, m + rsla*u[1], e + rsla*u[0]
    return [math.fsum(v*dx for v, (_, dx, _) in zip(component, grid))
            for component in zip(*(value(pair) for pair in states))]


def inspect(path, n, case, diagnostics, old, step, t, dt):
    mesh, report = diagnostics
    _, levels, _, _, rsla, variant, _ = CASES[case]
    chi, energy = (10., .1) if variant == "thick" else (.01, .01)
    mode = eigenmode(n, chi, energy, rsla)
    grid = list(geometry(case))
    initial_state = [initial(x, mode, energy) for x, _, _ in grid]
    if old is None:
        old = initial_state
    names = ["E", "F_over_c", "P"] + (["Q"] if n == 3 else [])
    with path.open() as stream:
        data = csv.DictReader(stream)
        check(data.fieldnames == ["x"] + names + [
            "rho", "v", "p", "Tgas", "Trad", "level", "dx"], data.fieldnames)
        rows = [{k: float(v) for k, v in r.items()} for r in data]
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          mesh["layout_changes"] == "0" and mesh["stepping"] == "synchronized" and
          int(mesh["finest_level"]) == levels and int(mesh["fine_steps"]) == step and
          int(mesh["cells"]) == len(rows) == len(grid) and int(mesh["cell_updates"]) == step*len(rows), mesh)
    check(int(report["steps"]) == step and float(report["c_over_chat"]) == rsla, report)
    scale = AR*1.e28/energy
    density = scale/C**2
    flux = fluxes(old, grid, chi)
    states, residual, error, mixed = [], 0., 0., 0.
    for i, (r, (x, dx, level)) in enumerate(zip(rows, grid)):
        check(all(map(math.isfinite, r.values())) and (r["x"], r["dx"], r["level"]) == (x, dx, level), r)
        u = [r[k]/scale for k in names]
        realizable(u)
        if n == 1:
            pressure_m1 = u.pop()
            check(math.isclose(pressure_m1, close(u), rel_tol=1.e-14), r)
        gas = rho, v, pressure = r["rho"]/density, r["v"]/C, r["p"]/scale
        check(rho > 0 and pressure > 0 and abs(v) < 1 and
              math.isclose(r["Tgas"], 1.e7*pressure/(rho*P), rel_tol=1.e-14) and
              math.isclose(r["Trad"], (r["E"]/AR)**.25, rel_tol=1.e-14), r)
        states.append((gas, u))
        g0, u0 = old[i]
        left, right = flux[i], flux[(i+1) % len(grid)]
        if level != grid[i-1][2]:
            mixed += abs(left[0][0])+abs(left[1][0])
        pred = [x0 + dt/dx*(l-rh) for x0, l, rh in zip(conserved(g0), left[0], right[0])]
        rad = [x0 + dt/(dx*rsla)*(l-rh) for x0, l, rh in zip(u0, left[1], right[1])]
        mass, momentum, eg = conserved(gas)
        error = max(error, abs(mass-pred[0])/rho,
                    abs(momentum-pred[1]+rsla*(u[1]-rad[1]))/math.sqrt(rho*pressure),
                    abs(eg-pred[2]+rsla*(u[0]-rad[0]))/eg)
        depth = dt*chi/rsla
        residual = max(residual, *(abs(actual-predicted-depth*s)/((1+depth)*u[0])
                       for actual, predicted, s in zip(u, rad, source(u, gas, energy))))
    check(error < 3.e-12 and residual < (2.e-9 if n == 1 else 3.e-12),
          (case, n, step, "conservation", error, "implicit", residual))
    check((mixed > 0) == bool(levels), (case, mixed))
    before, after = totals(grid, initial_state, rsla), totals(grid, states, rsla)
    for key, start, finish, unit, size in zip(("mass", "momentum", "energy"), before, after,
                                             (density, density*C, scale), (1., before[2], before[2])):
        check(max(abs(start-finish), abs(float(report[key])/unit-finish),
                  abs(float(report["initial_"+key])/unit-start)) < 3.e-12*size, (key, start, finish, report))
    check(0 <= float(report["energy_residual"]) < 3.e-12, report)
    wave_check(report, mode[0], fit(grid, states), t)
    print(f"M{n}", case, len(grid), step, "implicit", residual, "balance", error, "mixed", mixed,
          "mode_error", report["mode_error"], flush=True)
    return states


def counters(n, case, sites, output, diagnostics, traffic):
    mesh, report = diagnostics
    steps, cells = int(report["steps"]), int(mesh["cells"])
    remote = traffic["remote_cells"]
    mixed = traffic["remote_mixed_faces"]
    check(0 < remote < cells and traffic["transfer_buffers"] == 2*(sites-1), traffic)
    check(traffic["halo_bytes"] == 16*sites*(n+5)*steps and
          traffic["halo_buffers"] == sites*(1 if sites == 2 else 2)*steps and
          traffic["validation_reductions"] == steps+1, traffic)
    if CASES[case][1]:
        check(traffic["mixed_faces"] == 4 and 0 < mixed <= sites and
              traffic["remote_active_mixed_faces"] == mixed, traffic)
    else:
        check(traffic["mixed_faces"] == mixed == traffic["remote_active_mixed_faces"] == 0, traffic)
    if case == "patch":
        # Patches hold 36, 24, 72, 24, 36 cells respectively.
        boxes, peer_flags = sites, sites-1
        check(remote == (60 if sites == 2 else 132), traffic)
    else:
        boxes, peer_flags = remote//4, max(mixed-1, 0)
        if case == "octree" and sites == 2:
            check(remote == 40 and mixed == 2, traffic)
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
        name = f"radiative_acoustic_m{n}"
        requested = "radiative_acoustic" if alias else name
        w, levels, ratio, _, rsla, mode, threshold = CASES[case]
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
            for case, (w, levels, ratio, end, rsla, _, _) in CASES.items():
                # Radiation sets the CFL for these states and ratios.
                # Each prefix ends at an exact code timestep boundary.
                cap = .48*(1/(w*ratio**levels))/(1/rsla)
                old, clock, step = None, 0., 0
                while clock < end:
                    t = min(clock+cap, end)
                    diagnostics, path = run(root, n, case, 1, t)
                    step += 1
                    old = inspect(path, n, case, diagnostics, old, step, t, t-clock)
                    clock = t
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
                    for key in ("phase_speed", "damping", "measured_speed", "measured_damping",
                                "mode_error", "measured_amplitude"):
                        check(math.isclose(float(native[key]), float(diagnostics[1][key]),
                                           rel_tol=1.e-8, abs_tol=2.e-12), (key, native, diagnostics))
                    stripped = [row.rsplit(b",", 2)[0] for row in profile.splitlines()]
                    check(stripped == other.read_bytes().splitlines(), f"Native M{n} profile mismatch")
            print(f"PASS radiative acoustic M{n} transport, gas exchange, mixed owners and native parity", flush=True)


if __name__ == "__main__":
    main()
