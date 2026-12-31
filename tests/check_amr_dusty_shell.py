"""Check the radial dusty shell in physical units on independent HPX runs."""

import sys
import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_advected_pulse import AR, C, GAMMA, GAS, conserved, source
from check_amr_emitting_sphere import close, vacuum
from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import realizable
from check_amr_planar_radiation import seed
from check_amr_radiating_blast import AREA, angular, gas_flux, totals, volume

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


# Skinner & Ostriker (2013), Eqs. 107, 112 and the atmosphere below
# Eq. 112 (https://arxiv.org/abs/1306.0010). All distances in cm.
W, B = 24, 4
R0 = 5*pc.PARSEC
T0 = R0/2.e5
MASS, POWER, KAPPA = 5.e5*pc.SOLAR_MASS, 2.e42, 20.
MIN_RHO = 1.e-8*3*MASS/(AREA*R0**3)
MIN_P = GAMMA*MIN_RHO*(2.e5)**2
WIDTH = math.sqrt(2)*.3*R0
SIGMA = .3*R0/math.sqrt(8*math.log(2))
NAMES = [f"dusty_shell_m{n}" for n in (1, 2, 3)]


def geometry(layout, threshold):
    # Tag the base centres and round out to whole blocks. The patch
    # layout pads the tagged region by one additional coarse block.
    tagged = sum(math.exp(-(4*(i+.5)/W)**2) >= threshold for i in range(W))
    blocks = (tagged+B-1)//B + int(layout == "patch" and tagged > 0)
    for j in range(W):
        level = int(j < blocks*B)
        scale = 1 << level
        dr = 4*R0/(W*scale)
        for k in range(scale):
            i = j*scale + k
            yield i*dr, (i+1)*dr, dr, level


def tail(r):
    x = r/WIDTH
    return math.erfc(x) + 2*x*math.exp(-x*x)/math.sqrt(math.pi)


def initial(n, grid):
    # Native diffusion column at each actual leaf centre, including
    # half its own optical depth. The emitting Gaussian is broader
    # than the material shell and has a separate volume integral.
    column = 0.
    states = []
    for a, b, dr, _ in reversed(grid):
        r = (a+b)/2
        rho = max(MIN_RHO, MASS*math.exp(-.5*((r-R0)/SIGMA)**2) /
                  (math.sqrt(2*math.pi)*SIGMA*AREA*r*r))
        h = POWER*(1-tail(r))/(C*AREA*r*r)
        increment = 3*KAPPA*rho*h*dr
        e = h/.95 + column + increment/2
        column += increment
        p = max(MIN_P, rho*GAS*(e/AR)**.25)
        states.append(seed(n, (rho, 0., p), e, h))
    return states[::-1]


def faces(grid, states):
    # The origin has zero area. The outer diode admits no gas inflow
    # and vacuum admits no incident radiation, even for outward H.
    yield (0., 0., 0.), [0.]*len(states[0][1])
    for i in range(1, len(grid)):
        l, u = states[i-1]
        r, v = states[i]
        tau = KAPPA*min(l[0], r[0])*(grid[i-1][2]+grid[i][2])/2
        yield gas_flux(l, r), angular(u+[close(u)], v+[close(v)], tau)
    g, u = states[-1]
    yield gas_flux(g, (g[0], abs(g[1]), g[2])), vacuum(u, close(u))


def read_profile(path, n, grid):
    names = ["r", "E", "F_over_c", "P"] + (["Q"] if n == 3 else [])
    with path.open() as stream:
        data = csv.DictReader(stream)
        check(data.fieldnames == names+["rho", "v", "p", "Tgas", "Trad", "gas_energy", "level", "dr"],
              data.fieldnames)
        rows = [{k: float(v) for k, v in row.items()} for row in data]
    check(len(rows) == len(grid), (path, len(rows), len(grid)))
    states = []
    for row, (a, b, dr, level) in zip(rows, grid):
        check(all(map(math.isfinite, row.values())) and row["level"] == level and
              math.isclose(row["dr"], dr, rel_tol=3.e-15) and abs(row["r"]-(a+b)/2) < 3.e-14*dr, row)
        u = [row[key] for key in names[1:n+2]]
        if n == 1:
            check(u[0] > abs(u[1]) and math.isclose(row["P"], close(u), rel_tol=2.e-14), row)
        else:
            realizable(u)
        gas = row["rho"], row["v"], row["p"]
        rho, v, p = gas
        check(rho >= MIN_RHO*(1-1.e-14) and abs(v) < C and p > 0 and
              math.isclose(row["gas_energy"], conserved(gas)[2], rel_tol=2.e-11) and
              math.isclose(row["Tgas"], p/(rho*GAS), rel_tol=2.e-13) and
              math.isclose(row["Trad"], (u[0]/AR)**.25, rel_tol=2.e-14), row)
        states.append((gas, u))
    return states


def balance(grid, old, states, rsla, dt, budget):
    flux = list(faces(grid, old))
    gout, rout = flux[-1]
    surface = AREA*(4*R0)**2*dt
    budget["boundary_mass"] -= surface*gout[0]
    budget["gas_escape"] += surface*gout[2]
    budget["escape_integral"] += surface*C*rout[0]
    error = implicit = mixed = 0.
    for i, (a, b, dr, level) in enumerate(grid):
        g0, u0 = old[i]
        gas, u = states[i]
        gl, rl = flux[i]
        gr, rr = flux[i+1]
        if i and level != grid[i-1][-1]:
            mixed += abs(rl[0])
        dv = volume(a, b)
        left, right = AREA*a*a*dt/dv, AREA*b*b*dt/dv
        rho, mom, energy = [x+left*l-right*r for x, l, r in zip(conserved(g0), gl, gr)]
        mom += (right-left)*g0[2]
        # Add stationary atmosphere BEFORE the implicit exchange. The
        # post-exchange pressure need not equal or exceed the floor.
        check(rho > 0, (i, rho))
        mass = max(0., MIN_RHO-rho)
        rho += mass
        heat = max(0., MIN_P/(GAMMA-1) + .5*mom*mom/rho - energy)
        energy += heat
        budget["floor_mass"] += dv*mass
        budget["floor_heat"] += dv*heat
        # The angular integral for moment j has geometric source
        # j*(M[j-1]-M[j+1])/r. Integrate in physical shell volume.
        high = u0+[close(u0)]
        pred = [x + C/rsla*(left*l-right*r + j*(right-left)*(high[j-1]-high[j+1])/2)
                for j, (x, l, r) in enumerate(zip(u0, rl, rr))]
        emitted = POWER*dt*(tail(a)-tail(b))
        budget["source_integral"] += emitted
        pred[0] += emitted/(dv*rsla)
        if len(u) > 2:
            pred[2] += emitted/(3*dv*rsla)
        d, m, e = conserved(gas)
        error = max(error, abs(d-rho)/d,
                    abs(m-mom+rsla*(u[1]-pred[1])/C)/(math.sqrt(d*gas[2])+rsla*u[0]/C),
                    abs(e-energy+rsla*(u[0]-pred[0]))/(e+rsla*u[0]))
        depth = C*dt*KAPPA*d/rsla
        implicit = max(implicit, *(abs(x-y-depth*s)/((1+depth)*u[0])
                                   for x, y, s in zip(u, pred, source(u, gas))))
    return error, implicit, mixed


def inspect(path, n, layout, diagnostics, grid, start, old, rsla, step, elapsed, dt, budget):
    mesh, report = diagnostics
    refined = max(c[3] for c in grid)
    patches = 1+refined if layout == "patch" else len(grid)//B
    check(mesh["layout"] == layout and int(mesh["finest_level"]) == refined and
          mesh["layout_changes"] == "0" and mesh["stepping"] == "synchronized" and
          int(mesh["patches"]) == patches and int(mesh["cells"]) == len(grid) and
          int(mesh["fine_steps"]) == step and int(mesh["cell_updates"]) == step*len(grid), mesh)
    check(int(report["steps"]) == step and float(report["c_over_chat"]) == rsla, report)
    states = read_profile(path, n, grid)
    error, residual, mixed = balance(grid, old, states, rsla, dt, budget)
    print(path.parent.name, "M", n, "step", step, "balance", error, "implicit", residual,
          "mixed", mixed, budget, flush=True)
    check((mixed > 0) == bool(refined) and error < 2.e-11 and residual < 2.e-9,
          (path, error, residual, mixed))

    def verify(key, value, tol=2.e-11, absolute=0.):
        check(math.isclose(float(report[key]), value, rel_tol=tol, abs_tol=absolute),
              (path, key, report[key], value, absolute))

    before = totals(grid, start, rsla)
    mass, energy = totals(grid, states, rsla)
    # Small atmosphere increments can disappear in a global energy
    # comparison. Allow roundoff on the atmosphere's own mass and heat.
    vol = volume(0., 4*R0)
    dm, de = vol*MIN_RHO*5.e-14, vol*MIN_P/(GAMMA-1)*5.e-14
    # Boundary gas flux is much smaller than the heat injected into
    # the full atmosphere. Scale its tolerance to a sound crossing.
    swept = AREA*(4*R0)**2*elapsed*2.e5
    allowances = {"boundary_mass": swept*MIN_RHO*2.e-12, "gas_escape": swept*MIN_P*2.e-12,
                  "floor_mass": dm, "floor_heat": de}
    for key, value in budget.items():
        verify(key, value, 2.e-9, allowances.get(key, 0.))
    injected = POWER*elapsed
    escaped = budget["escape_integral"] + budget["gas_escape"]
    verify("source_integral", injected)
    verify("boundary_energy", -escaped, 2.e-10)
    check(budget["escape_integral"] > 0 and
          abs(mass-before[0]-budget["boundary_mass"]-budget["floor_mass"]) < 2.e-11*mass and
          abs(energy-before[1]+escaped-injected-budget["floor_heat"]) < 2.e-11*energy, (path, budget))
    for key, initial_value, value in zip(("mass", "energy"), before, (mass, energy)):
        verify("initial_"+key, initial_value)
        verify(key, value)
        check(0 <= float(report[key+"_residual"]) < 2.e-11, report)
    weights = [volume(a, b)*gas[0]/mass for (a, b, _, _), (gas, _) in zip(grid, states)]
    radius = math.fsum(w*(a+b)/2 for w, (a, b, _, _) in zip(weights, grid))/R0
    speed = math.fsum(w*gas[1] for w, (gas, _) in zip(weights, states))
    thin = math.sqrt(2*POWER*KAPPA/(AREA*R0*C)*max(0., 1-1/radius))
    verify("r_over_r0", radius, 1.e-8)
    verify("mean_speed", speed, 1.e-8)
    verify("thin_speed_at_r", thin, 1.e-8)
    verify("atmosphere_mass_fraction", budget["floor_mass"]/MASS, 1.e-8, dm/MASS)
    verify("atmosphere_energy_fraction", budget["floor_heat"]/before[1], 1.e-8, de/before[1])
    return states


def counters(n, layout, sites, output, diagnostics, traffic):
    mesh, report = diagnostics
    active = min(sites, int(mesh["patches"]))
    steps = int(report["steps"])
    remote = traffic["remote_cells"]
    # The first exchange also carries the initial opacity. Later steps
    # recover it from the transported density. A third patch peer is idle.
    # W24 leaves 12 exterior cells on the coarse patch. Octree has
    # eight equal blocks split 4+4 or 3+3+2 in radial order.
    expected_remote = 12 if layout == "patch" else (4 if sites == 2 else 5)*B
    check(remote == expected_remote and traffic["transfer_buffers"] == 2*(sites-1) and
          traffic["halo_bytes"] == 16*(active-1)*((n+5)*steps+1) and
          traffic["halo_buffers"] == 2*(active-1)*steps and
          traffic["validation_reductions"] == steps+1, traffic)
    mixed = int(layout == "patch" or sites == 2)
    check(traffic["mixed_faces"] == 1 and
          traffic["remote_mixed_faces"] == traffic["remote_active_mixed_faces"] == mixed, traffic)
    boxes = 1 if layout == "patch" else remote//B
    result = (n+5)*remote if output else 4*boxes
    expected = 37*(sites-1)+6*boxes+8*(mixed+3+5*boxes+result)
    check(traffic["transfer_bytes"] == expected, (traffic, expected))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--three", help="three-locality HPX launcher")
    parser.add_argument("--artifacts", type=Path, help="new directory to retain logs and profiles")
    parser.add_argument("--case", choices=NAMES)
    parser.add_argument("--layout", choices=["octree", "patch"])
    args = parser.parse_args()
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def run(folder, n, layout, threshold, rsla, end, sites=1, output=True, native=False):
        folder.mkdir(parents=True)
        name = NAMES[n-1]
        cmd = shlex.split(launch[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={name}", f"--grid.cellsPerAxis={W}", "--grid.order=1",
            f"--run.finalTime={end}", f"--radiation.clightRsla={rsla}",
            f"--output.enabled={str(output).lower()}"]
        if not native:
            cmd += [f"--amr.layout={layout}", "--amr.levels=1", "--amr.ratio=2",
                    "--amr.partition=level", "--amr.subcycle=false", "--amr.regridInterval=0",
                    f"--amr.threshold={threshold}"]
            if layout == "octree":
                cmd.append(f"--amr.blockSize={B}")
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]
        result = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=90)
        (folder/"driver.log").write_text(result.stdout)
        path = folder/(name+".csv")
        check(result.returncode == 0 and path.exists() == output, (folder, result.stdout))

        def fields(prefix):
            line = next((s for s in result.stdout.splitlines() if s.startswith(prefix)), None)
            check(line, result.stdout)
            return dict(x.split("=", 1) for x in line.split() if "=" in x)

        if native:
            return fields("steps="), path
        degree = fields("angular_degree=")
        check(degree["angular_degree"] == str(n), result.stdout)
        report = degree if "steps" in degree else fields("steps=")
        diagnostics = fields("amr dimensions=1 "), report
        if sites > 1:
            traffic = {k: int(v) for k, v in fields(f"localities={sites} ").items()}
            counters(n, layout, sites, output, diagnostics, traffic)
            print(name, layout, sites, "output", output, traffic, flush=True)
        return diagnostics, path

    def exercise(root, n, layout, threshold, rsla, end):
        grid = list(geometry(layout, threshold))
        start = old = initial(n, grid)
        budget = dict(boundary_mass=0., gas_escape=0., escape_integral=0.,
                      floor_mass=0., floor_heat=0., source_integral=0.)
        # Obtain the pre-step states for each boundary integral by running
        # successive CFL prefixes. Stay just below an interior CFL cut to
        # avoid a spurious last step in the physical-time conversion.
        cap = .24*min(cell[2] for cell in grid)*rsla/(C*T0)
        clock, step = 0., 0
        while clock < end:
            target = min(end, clock+cap)
            request = end if target == end else target*(1-4.e-15)
            step += 1
            diagnostics, path = run(root/f"step{step}", n, layout, threshold, rsla, request)
            old = inspect(path, n, layout, diagnostics, grid, start, old, rsla, step,
                          target*T0, (target-clock)*T0, budget)
            clock = target
        if threshold > 1:
            native, other = run(root/"native", n, layout, threshold, rsla, end, native=True)
            check(native["steps"] == str(step) and float(native["c_over_chat"]) == rsla, native)
            profile = [row.rsplit(b",", 3)[0] for row in path.read_bytes().splitlines()]
            check(profile == other.read_bytes().splitlines(), (root, "native profile mismatch"))
            return
        check(step > 1 and budget["floor_heat"] > 0, (root, step, budget))
        for sites in (2, 3):
            if launch[sites]:
                actual, other = run(root/f"sites{sites}", n, layout, threshold, rsla, end, sites)
                check(actual == diagnostics and path.read_bytes() == other.read_bytes(),
                      (root, sites, "HPX parity", diagnostics, actual))
        silent, _ = run(root/"silent", n, layout, threshold, rsla, end, 2, output=False)
        check(silent == diagnostics, (root, "silent diagnostics", diagnostics, silent))

    with tempfile.TemporaryDirectory() as tmp:
        root = args.artifacts or Path(tmp)
        if args.artifacts:
            root.mkdir()
        for n, name in enumerate(NAMES, 1):
            if args.case and args.case != name:
                continue
            exercise(root/name/"unrefined", n, args.layout or "octree", 2., 1, 1.e-7)
            for layout, rsla in (("octree", 1), ("patch", 2)):
                if not args.layout or layout == args.layout:
                    exercise(root/name/layout, n, layout, .35, rsla, 3.4e-7*rsla)
            print("PASS", name, "radial transport, floor and boundary budgets, HPX parity", flush=True)


if __name__ == "__main__":
    main()
