"""Independent CGS balances for the gray pressure tube and Ensman wall shocks."""

import sys
import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_advected_pulse import (AR, C, GAMMA, GAS, KB, angular_flux,
                                      conserved, hllc, source, totals)
from check_amr_emitting_sphere import close
from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import realizable
from check_amr_su_olson import admissible, hll, lf

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


SHOCK_GAS = KB/(.5*pc.HYDROGEN_MASS)
SHOCK_OPACITY = 3.115/7.78
# Width, levels, refinement, threshold, RSLA, tube and shock end times.
CASES = {
    "octree": (24, 1, 2, .75, 1, 1.1e-10, .09),
    "third": (40, 1, 2, .85, 2, 1.3e-10, .1),
    "patch": (32, 1, 3, .75, 2, 1.e-10, .085),
    "uniform": (16, 0, 2, .75, 1, 2.3e-10, .175),
}


def geometry(case, tube):
    w, levels, ratio, *_ = CASES[case]
    # Each mixed case covers the two leftmost B4 tiles. A patch
    # adds one right buffer tile and stops at the left physical wall.
    fine = 0 if not levels else 12 if case == "patch" else 8
    for j in range(w):
        level = int(j < fine)
        size = w * ratio**level
        dx = (128 if tube else 7.e10)/size
        for k in range(ratio**level):
            yield (j*ratio**level+k+.5-(0 if tube else size/2))*dx, dx, level


def seed(n, gas, e, h):
    u = [e, h]
    while len(u) < n+1:
        u.append(close(u))
    return gas, u


T0 = 2.75e7
PRESSURE = GAS*T0 + AR*T0**4/3


def reservoir(n, x):
    # Wibking & Krumholz (2022), Eqs. 59-60. Invert the integral of
    # dx/dT = 4 a R T^4 / [s (P - a T^4/3)] independently of the RK4 march.
    slope = -.005*GAS*T0*(4*AR*T0**3)/(GAS + 4*AR*T0**3/3)
    limit = (3*PRESSURE/AR)**.25
    y0 = T0/limit
    target = x*slope/(12*GAS*limit)
    lo, hi = 0., y0
    for _ in range(64):
        y = .5*(lo+hi)
        d = y-y0
        integral = .5*(math.atanh(d/(1-y*y0))+math.atan(d/(1+y*y0)))-d
        if integral < target:
            lo = y
        else:
            hi = y
    t = T0 if x == 0 else limit*.5*(lo+hi)
    e = AR*t**4
    p = PRESSURE-e/3
    return seed(n, (p/(GAS*t), 0., p), e, -slope/300)


def initial(n, name, x, dx):
    if name == "pressure_tube":
        return reservoir(n, x)
    # Ensman (1994). Three Gauss points integrate the fourth power of
    # the linear temperature ramp exactly, including partially refined tiles.
    rho = 7.78e-10
    v = -2.e6 if name == "supercritical_shock" else -6.e5
    t = 85 - 75*(.5+x/7.e10)
    d = 37.5*dx/7.e10*math.sqrt(.6)
    e = AR*(5*(t-d)**4+8*t**4+5*(t+d)**4)/18
    return seed(n, (rho, v, rho*SHOCK_GAS*t), e, 4*v*e/(3*C))


def radiation_face(l, r, tau, courant):
    if courant <= .5 or tau <= 1 or len(l) == 5:
        return angular_flux(l, r, tau)
    if len(l) == 2:
        fe, fh = hll(l, r, tau)
        k = 2*courant
        if (l[0]+k*(l[1]-fe) < abs(l[1]+k*(close(l)-fh)) or
                r[0]+k*(fe-r[1]) < abs(r[1]+k*(fh-close(r)))):
            return hll(l, r, 0.)
        return fe, fh
    # High-Courant M2 checks the losing incoming half-state.
    result = lf(l, r, 0.)
    loss = (l[0]-r[0])*(1-1/tau**2)
    side, sign = (l, 1) if loss > 0 else (r, -1)
    donor = [a+sign*b for a, b in zip(side, side[1:])]
    donor[0] -= abs(loss)
    donor[2] -= abs(loss)/3
    if admissible(donor):
        result[0] -= loss/2
        result[2] -= loss/6
    return result


def tracer(gas):
    return (gas[2]/(GAMMA-1))**(1/GAMMA)


def faces(n, tube, name, grid, old, dt, rsla, kappa):
    if tube:
        left, right = reservoir(n, 0.), reservoir(n, 128.)
    else:
        (rho, v, p), u = old[0]
        left = (rho, -v, p), [(-1)**j*z for j, z in enumerate(u)]
        right = initial(n, name, 3.5e10, 0.)
    extended = [left]+old+[right]
    h = [dx for _, dx, _ in grid]
    widths = [h[0]]+h+[h[-1]]
    moments = [u if n == 1 else u+[close(u)] for _, u in extended]
    for i, ((a, _), (b, _)) in enumerate(zip(extended, extended[1:])):
        hl, hr = widths[i:i+2]
        tau = .5*(hl+hr)*kappa*min(a[0], b[0])
        gas = hllc(a, b)
        # HLLC advects the specific entropy tracer with the mass flux.
        upwind = a if gas[0] >= 0 else b
        entropy_flux = gas[0]*tracer(upwind)/upwind[0]
        rad = radiation_face(moments[i], moments[i+1], tau, C*dt/(rsla*min(hl, hr)))
        yield gas+(entropy_flux,), rad


def incident(face):
    gas, rad = face
    return gas[0], gas[1]+rad[1], gas[2]+C*rad[0]


def inspect(path, name, n, case, diagnostics, old, step, dt, net):
    mesh, report = diagnostics
    _, levels, _, _, rsla, *_ = CASES[case]
    tube = name == "pressure_tube"
    kappa, gas_constant = (100., GAS) if tube else (SHOCK_OPACITY, SHOCK_GAS)
    grid = list(geometry(case, tube))
    start = [initial(n, name, x, dx) for x, dx, _ in grid]
    if old is None:
        old = start
    names = ["E", "F_over_c" if tube else "F", "P"] + (["Q"] if n == 3 else [])
    if tube:
        header = ["x"] + names + ["rho", "v", "p", "Tgas", "Trad"]
    else:
        header = ["x", "E", "F", "P", "rho", "v", "gas_energy", "Tgas", "Trad",
                  "E_initial", "F_initial", "Tgas_initial"]
        if n == 3:
            header += ["Q", "Q_initial"]
    with path.open() as stream:
        data = csv.DictReader(stream)
        check(data.fieldnames == header+["level", "dx"], data.fieldnames)
        rows = [{k: float(v) for k, v in r.items()} for r in data]
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          mesh["layout_changes"] == "0" and mesh["stepping"] == "synchronized" and
          int(mesh["finest_level"]) == levels and int(mesh["fine_steps"]) == step and
          int(mesh["patches"]) == (2 if case == "patch" else len(grid)//4) and
          int(mesh["cells"]) == len(rows) == len(grid) and int(mesh["cell_updates"]) == step*len(rows), mesh)
    check(int(report["steps"]) == step and float(report["c_over_chat"]) == rsla, report)
    flux = list(faces(n, tube, name, grid, old, dt, rsla, kappa))
    for k, (lo, hi) in enumerate(zip(incident(flux[0]), incident(flux[-1]))):
        net[k] += dt*(lo-hi)
    states, residual, error, mixed, cold = [], 0., 0., 0., 0
    for i, (r, (x, dx, level)) in enumerate(zip(rows, grid)):
        check(all(map(math.isfinite, r.values())) and r["level"] == level and
              math.isclose(r["dx"], dx, rel_tol=2.e-15) and abs(x-r["x"]) < 1.e-14*dx, r)
        u = [r[k]/(C if k == "F" else 1) for k in names]
        realizable(u)
        if n == 1:
            pressure_m1 = u.pop()
            check(math.isclose(pressure_m1, close(u), rel_tol=1.e-14), r)
        rho, v = r["rho"], r["v"]
        if tube:
            pressure = r["p"]
        else:
            pressure = (GAMMA-1)*(r["gas_energy"]-.5*rho*v*v)
            gref, ref = start[i]
            check(math.isclose(r["E_initial"], ref[0], rel_tol=2.e-14) and
                  math.isclose(r["F_initial"], ref[1]*C, rel_tol=2.e-14) and
                  math.isclose(r["Tgas_initial"], gref[2]/(gref[0]*gas_constant), rel_tol=2.e-12), r)
            if n == 3:
                check(abs(r["Q_initial"]-ref[3]) < 2.e-12*ref[0], r)
        gas = rho, v, pressure
        # At 20 km/s thermal energy is recovered by subtracting the
        # much larger bulk kinetic energy from the printed total.
        check(rho > 0 and pressure > 0 and abs(v) < C and
              math.isclose(r["Tgas"], pressure/(rho*gas_constant), rel_tol=2.e-12) and
              math.isclose(r["Trad"], (u[0]/AR)**.25, rel_tol=2.e-14), r)
        states.append((gas, u))
        g0, u0 = old[i]
        left, right = flux[i], flux[i+1]
        if i and level != grid[i-1][2]:
            mixed += abs(left[0][0])+abs(left[1][0])/C
        pred = [x0 + dt/dx*(l-rh) for x0, l, rh in zip(conserved(g0), left[0], right[0])]
        rad = [x0 + C*dt/(dx*rsla)*(l-rh) for x0, l, rh in zip(u0, left[1], right[1])]
        mass, momentum, energy = conserved(gas)
        error = max(error, abs(mass-pred[0])/rho,
                    abs(momentum-pred[1]+rsla*(u[1]-rad[1])/C)/math.sqrt(rho*pressure),
                    abs(energy-pred[2]+rsla*(u[0]-rad[0]))/energy)
        depth = C*dt*kappa*rho/rsla
        # The pulse four-force uses p/(rho*GAS) for the gas temperature.
        # Convert the pressure argument for fully ionized hydrogen.
        # radiationThermalEnergy switches at 0.1 before exchange.
        # radiationUpdatedTau resynchronizes at 0.001 afterwards. The
        # printed pressure is therefore not the cold stage temperature.
        check(pressure/(GAMMA-1) > .001*energy, ("unsynced tracer", r))
        stage_pressure = pressure
        if pred[2] - .5*pred[1]**2/pred[0] < .1*pred[2]:
            cold += 1
            tau = tracer(g0) + dt/dx*(left[0][3]-right[0][3])
            recoil = rsla*(rad[1]-u[1])/C
            work = recoil*(pred[1]+.5*recoil)/pred[0]
            heat = tau**GAMMA + rsla*(rad[0]-u[0]) - work
            check(heat > 0, ("nonpositive exchange heat", r))
            stage_pressure = (GAMMA-1)*heat
        rates = source(u, (rho, v, stage_pressure*(GAS/gas_constant)))
        residual = max(residual, *(abs(actual-predicted-depth*s)/((1+depth)*u[0])
                       for actual, predicted, s in zip(u, rad, rates)))
    check(error < 3.e-12 and residual < (2.e-9 if n == 1 else 3.e-12),
          (name, case, n, step, "conservation", error, "implicit", residual))
    check((mixed > 0) == bool(levels) and (cold > 0) == (not tube), (case, mixed, cold))
    before, after = totals(grid, start, rsla), totals(grid, states, rsla)
    for key, a, b, delta, scale in zip(("mass", "momentum", "energy"), before, after, net,
                                       (before[0], max(abs(before[1]), before[2]/C), before[2])):
        check(max(abs(a+delta-b), abs(float(report[key])-b), abs(float(report["initial_"+key])-a),
                  abs(float(report["boundary_"+key])-delta)) < 3.e-12*scale, (key, a, b, delta, report))
    check(float(report["max_Tgas"]) == max(r["Tgas"] for r in rows) and
          0 <= float(report["energy_residual"]) < 3.e-12, report)
    if tube:
        drift = max(abs((r["p"]+r["P"])/PRESSURE-1) for r in rows)
        check(abs(float(report["max_pressure_drift"])-drift) < 1.e-14 and
              float(report["max_delta_v"]) == max(abs(r["v"]) for r in rows), report)
    else:
        check(float(report["rho_left"]) == rows[0]["rho"] and net[0] > 0 and net[2] > 0, report)
    print(name, n, case, step, "implicit", residual, "balance", error, "mixed", mixed, "cold", cold, flush=True)
    return states


def counters(n, name, case, sites, output, diagnostics, traffic):
    mesh, report = diagnostics
    active = min(sites, int(mesh["patches"]))
    steps, cells = int(report["steps"]), int(mesh["cells"])
    remote = traffic["remote_cells"]
    mixed = traffic["remote_mixed_faces"]
    check(0 < remote < cells and traffic["transfer_buffers"] == 2*(sites-1), traffic)
    traces = (n+5)*steps + (name == "pressure_tube")
    check(traffic["halo_bytes"] == 16*(active-1)*traces and
          traffic["halo_buffers"] == 2*(active-1)*steps and
          traffic["validation_reductions"] == steps+1, traffic)
    expect = int(case == "patch" or (case == "octree" and sites == 2) or (case == "third" and sites == 3))
    check(traffic["mixed_faces"] == CASES[case][1] and
          mixed == traffic["remote_active_mixed_faces"] == expect, traffic)
    boxes = 1 if case == "patch" else remote//4
    # Each peer gets a job and returns one reply. Three initial sums
    # per block, one remote wall budget, one activity flag per mixed cut.
    expected = 30*(sites-1)+6*boxes+8*(mixed+3+3*boxes+((n+5)*remote if output else 6*boxes))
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
        name = f"{problem}_m{n}"
        requested = problem if alias else name
        w, levels, ratio, threshold, rsla, *_ = CASES[case]
        label = "reject" if reject else "native" if native else str(end) if output else "silent"
        folder = root / requested / f"{case}-{sites}" / label
        folder.mkdir(parents=True)
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={requested}", f"--grid.cellsPerAxis={w}", f"--run.finalTime={end}",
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
        if sites > 1:
            traffic = {k: int(v) for k, v in fields(f"localities={sites} ").items()}
            counters(n, problem, case, sites, output, diagnostics, traffic)
            print(name, folder.parent.name, folder.name, traffic, flush=True)
        return diagnostics, path

    with tempfile.TemporaryDirectory() as tmp:
        root = args.work or Path(tmp)
        if args.work:
            root.mkdir()
        for problem in ("pressure_tube", "subcritical_shock", "supercritical_shock"):
            tube = problem == "pressure_tube"
            for n in (1, 2, 3):
                run(root, n, "octree", 2, CASES["octree"][5 if tube else 6], reject=True)
                for case, (w, levels, ratio, _, rsla, t1, t2) in CASES.items():
                    end = t1 if tube else t2
                    # Radiation determines the CFL in all these controls.
                    # Stay just below each interior prefix to avoid a tiny
                    # extra step after the conversion back to code time.
                    cap = (.48*128 if tube else .75*7.e10)*rsla/(w*ratio**levels*C)
                    old, step, net = None, 0, [0., 0., 0.]
                    clock = 0.
                    while clock < end:
                        target = min(clock+cap, end)
                        t = end if target == end else target*(1-2.e-15)
                        diagnostics, path = run(root, n, case, 1, t)
                        step += 1
                        old = inspect(path, problem, n, case, diagnostics, old, step, target-clock, net)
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
                        check(stripped == other.read_bytes().splitlines(), f"Native {problem} M{n} mismatch")
                print(f"PASS {problem} M{n} transport, sources, boundaries and native parity", flush=True)


if __name__ == "__main__":
    main()
