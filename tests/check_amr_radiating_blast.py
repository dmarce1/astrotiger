"""Verify the moving radiating blast on physical shells in CGS units."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_advected_pulse import AR, C, FACETS, GAMMA, GAS, conserved, source
from check_amr_emitting_sphere import close, interior
from check_amr_ensman import RADIAL
from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import realizable
from check_amr_planar_radiation import SHOCK_GAS, SHOCK_OPACITY, seed


RADIUS, CORE, AREA = 1.e13, 1.e12, 4*math.pi
CV = SHOCK_GAS/(GAMMA-1)
# Width, levels, refinement, threshold, RSLA, seconds.
CASES = {
    "octree": (24, 1, 2, .02, 1, 4.),
    "third": (40, 1, 2, .25, 2, 5.),
    "patch": (32, 1, 3, .12, 2, 4.),
    "uniform": (16, 0, 2, .02, 1, 7.),
}


def geometry(case):
    w, levels, ratio, *_ = CASES[case]
    # The normalized Gaussian tags five centres. Round out to B4 tiles
    # and add one outer guard tile in the patch layout.
    fine = 0 if not levels else 12 if case == "patch" else 8
    for j in range(w):
        level = int(j < fine)
        scale = ratio**level
        dr = RADIUS/(w*scale)
        for k in range(scale):
            i = j*scale + k
            yield i*dr, (i+1)*dr, dr, level


def volume(a, b):
    return AREA*(b**3-a**3)/3


def initial(n, a, b):
    # Octo-Tiger hydro_benchmarks.hpp. Integrate LTE heat before adding
    # the initial gas impulse. Never difference near-unit enclosed masses
    # in the outer shells.
    def tail(x):
        return math.erfc(x) + 2*x*math.exp(-x*x)/math.sqrt(math.pi)

    power = 1.e34/(AREA*C)
    scale = 3*SHOCK_OPACITY*1.e-6*power/(8*CORE)
    edges = [a, CORE, b] if a < CORE < b else [a, b]
    terms = []
    for lo, hi in zip(edges, edges[1:]):
        for node, w in RADIAL:
            x = (lo+hi+(hi-lo)*node[1])/2
            r = max(x, CORE)
            d = 1.e-6*(CORE/r)**7
            h = power*x/r**3
            e = power/RADIUS**2 + scale*((CORE/r)**8 - (CORE/RADIUS)**8 +
                                         4*max(0., 1-(x/CORE)**2))
            e = max(e, h*(1+1.e-12))
            weight = w*(hi-lo)*x*x*AREA/volume(a, b)
            terms.append([weight*y for y in (d, d*CV*(e/AR)**.25, e, h)])
    rho, heat, e, h = map(math.fsum, zip(*terms))
    heat += 1.e47*(tail(a/CORE)-tail(b/CORE))/((1-tail(RADIUS/CORE))*volume(a, b))
    if n >= 2:
        e = max(e, h/.99)
    return seed(n, (rho, 0., heat*(GAMMA-1)), e, h)


def gas_flux(left, right):
    # Roe-bounded HLLC in CGS. Also cover a fan with no physical star.
    dl, vl, pl = left
    dr, vr, pr = right
    u, v = conserved(left), conserved(right)
    fl = u[1], u[1]*vl+pl, (u[2]+pl)*vl
    fr = v[1], v[1]*vr+pr, (v[2]+pr)*vr
    wl = math.sqrt(dl)/(math.sqrt(dl)+math.sqrt(dr))
    va = wl*vl + (1-wl)*vr
    ha = wl*(u[2]+pl)/dl + (1-wl)*(v[2]+pr)/dr
    ca = math.sqrt((GAMMA-1)*(ha-.5*va**2))
    sl = min(vl-math.sqrt(GAMMA*pl/dl), va-ca)
    sr = max(vr+math.sqrt(GAMMA*pr/dr), va+ca)
    if sl >= 0 or sr <= 0:
        return fl if sl >= 0 else fr
    ql, qr = dl*(sl-vl), dr*(sr-vr)
    contact = (pr-pl+ql*vl-qr*vr)/(ql-qr)
    pressure = pl+ql*(contact-vl) if -ql <= qr else pr+qr*(contact-vr)
    if not (sl < contact < sr and pressure > 0 and ql < 0 < qr):
        return tuple((sr*f-sl*g+sl*sr*(y-x))/(sr-sl) for f, g, x, y in zip(fl, fr, u, v))
    s, q, speed, p, energy = (sl, ql, vl, pl, u[2]) if contact >= 0 else (sr, qr, vr, pr, v[2])
    mass = q*contact/(s-contact)
    star = ((s-speed)*energy - p*speed + pressure*contact)/(s-contact)
    return mass, mass*contact+pressure, (star+pressure)*contact


def angular(l, r, tau):
    # Check all facets of the discrete M3 hull at the combined
    # intermediate state before accepting a thick-face correction.
    if len(l) == 5 and tau > 1:
        donor = [a+b+x-y for a, b, x, y in zip(l, r, l[1:], r[1:])]
        loss = abs(l[0]-r[0])*(1-1/tau**2)
        donor[0] -= loss
        donor[2] -= loss/3
        if any(math.fsum(c*x for c, x in zip(f, donor)) < 0 for f in FACETS):
            tau = 0.
    return interior(l, r, tau)


def edges(grid, old, n):
    yield (0., 0., 0.), [0.]*(n+1)
    gas, u = old[-1]
    ghost = gas, [(-1)**j*x if u[1] < 0 else x for j, x in enumerate(u)]
    widths = [dr for _, _, dr, _ in grid]
    for i, ((l, a), (r, b)) in enumerate(zip(old, old[1:]+[ghost])):
        k = min(i+1, len(grid)-1)
        tau = SHOCK_OPACITY*min(l[0], r[0])*(widths[i]+widths[k])/2
        yield gas_flux(l, r), angular(a+[close(a)], b+[close(b)], tau)


def totals(grid, states, ratio):
    def pair(cell, state):
        dv = volume(*cell[:2])
        gas, u = state
        return dv*gas[0], dv*(conserved(gas)[2]+ratio*u[0])
    return [math.fsum(values) for values in zip(*(pair(c, s) for c, s in zip(grid, states)))]


def inspect(path, n, case, diagnostics, old, step, dt, net):
    mesh, report = diagnostics
    _, levels, _, _, rsla, _ = CASES[case]
    grid = list(geometry(case))
    start = [initial(n, a, b) for a, b, _, _ in grid]
    if old is None:
        old = start
    header = ["r", "E", "F", "P", "rho", "v", "gas_energy", "Tgas", "Trad", "luminosity",
              "E_initial", "F_initial", "Tgas_initial"]
    if n == 3:
        header += ["Q", "Q_initial"]
    with path.open() as stream:
        data = csv.DictReader(stream)
        check(data.fieldnames == header+["level", "dr"], data.fieldnames)
        rows = [{k: float(v) for k, v in r.items()} for r in data]
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          mesh["layout_changes"] == "0" and mesh["stepping"] == "synchronized" and
          int(mesh["finest_level"]) == levels and int(mesh["fine_steps"]) == step and
          int(mesh["patches"]) == (2 if case == "patch" else len(grid)//4) and
          int(mesh["cells"]) == len(rows) == len(grid) and int(mesh["cell_updates"]) == step*len(rows), mesh)
    check(int(report["steps"]) == step and float(report["c_over_chat"]) == rsla, report)
    flux = list(edges(grid, old, n))
    gout, rout = flux[-1]
    net[0] -= AREA*RADIUS**2*dt*gout[0]
    net[1] -= AREA*RADIUS**2*dt*(gout[2]+C*rout[0])
    states, residual, error, mixed = [], 0., 0., 0.
    for i, (row, (a, b, dr, level)) in enumerate(zip(rows, grid)):
        check(all(map(math.isfinite, row.values())) and row["level"] == level and
              math.isclose(row["dr"], dr, rel_tol=2.e-15) and
              abs(row["r"]-(a+b)/2) < 3.e-14*dr, row)
        u = [row["E"], row["F"]/C, row["P"]] + ([row["Q"]] if n == 3 else [])
        if n == 1:
            p1 = u.pop()
            check(u[0] > 0 and abs(u[1]) <= u[0] and
                  math.isclose(p1, close(u), rel_tol=1.e-14), row)
        else:
            realizable(u)
        rho, v = row["rho"], row["v"]
        pressure = (GAMMA-1)*(row["gas_energy"]-.5*rho*v*v)
        gas = rho, v, pressure
        states.append((gas, u))
        gref, ref = start[i]
        check(math.isclose(row["E_initial"], ref[0], rel_tol=2.e-13) and
              math.isclose(row["F_initial"], ref[1]*C, rel_tol=2.e-13) and
              math.isclose(row["Tgas_initial"], gref[2]/(gref[0]*SHOCK_GAS), rel_tol=2.e-12), row)
        if n == 3:
            check(abs(row["Q_initial"]-ref[3]) < 2.e-12*ref[0], row)
        check(rho > 0 and pressure > 0 and abs(v) < C and
              math.isclose(row["Tgas"], pressure/(rho*SHOCK_GAS), rel_tol=2.e-12) and
              math.isclose(row["Trad"], (u[0]/AR)**.25, rel_tol=2.e-14) and
              math.isclose(row["luminosity"], AREA*row["r"]**2*row["F"], rel_tol=2.e-14), row)
        g0, u0 = old[i]
        gl, rl = flux[i]
        gr, rr = flux[i+1]
        if i and level != grid[i-1][-1]:
            mixed += abs(gl[0])+abs(rl[0])/C
        # Independent area/volume balance. The nth moment contributes
        # n(M_{n-1}-M_{n+1}) times the integral of 1/r in a shell.
        area_l, area_r, dv = AREA*a*a, AREA*b*b, volume(a, b)
        factor = (area_r-area_l)*dt/dv
        pred = [x + dt*(area_l*l-area_r*r)/dv for x, l, r in zip(conserved(g0), gl, gr)]
        pred[1] += factor*g0[2]
        high = u0+[close(u0)]
        rad = [x + C/rsla*(dt*(area_l*l-area_r*r)/dv + .5*j*factor*(high[j-1]-high[j+1]))
               for j, (x, l, r) in enumerate(zip(u0, rl, rr))]
        error = max(error, abs(rho-pred[0])/rho,
                    abs(rho*v-pred[1]+rsla*(u[1]-rad[1])/C)/(math.sqrt(rho*pressure)+rsla*u[0]/C),
                    abs(row["gas_energy"]-pred[2]+rsla*(u[0]-rad[0]))/(row["gas_energy"]+rsla*u[0]))
        depth = C*dt*SHOCK_OPACITY*rho/rsla
        rates = source(u, (rho, v, rho*GAS*row["Tgas"]))
        residual = max(residual, *(abs(actual-estimate-depth*s)/((1+depth)*u[0])
                       for actual, estimate, s in zip(u, rad, rates)))
    print(n, case, step, "balance", error, "implicit", residual, "cut", mixed, "net", net, flush=True)
    check(error < 1.e-11 and residual < (2.e-9 if n == 1 else 1.e-9), (case, n, step, error, residual))
    check((mixed > 0) == bool(levels), (case, mixed))
    before, after = totals(grid, start, rsla), totals(grid, states, rsla)
    for key, a, b, delta in zip(("mass", "energy"), before, after, net):
        check(max(abs(a+delta-b), abs(float(report[key])-b), abs(float(report["initial_"+key])-a))
              < 1.e-11*a and math.isclose(float(report["boundary_"+key]), delta, rel_tol=2.e-10,
                                           abs_tol=1.e-24*a), (key, a, b, delta, report))
    check(float(report["max_Tgas"]) == max(r["Tgas"] for r in rows) and
          float(report["rho_left"]) == rows[0]["rho"] and net[1] < 0 and
          0 <= float(report["energy_residual"]) < 1.e-11, report)
    return states


def counters(n, case, sites, output, diagnostics, traffic):
    mesh, report = diagnostics
    active = min(sites, int(mesh["patches"]))
    steps, cells = int(report["steps"]), int(mesh["cells"])
    remote = traffic["remote_cells"]
    mixed = traffic["remote_mixed_faces"]
    check(0 < remote < cells and traffic["transfer_buffers"] == 2*(sites-1), traffic)
    traces = (n+5)*steps
    check(traffic["halo_bytes"] == 16*(active-1)*traces and
          traffic["halo_buffers"] == 2*(active-1)*steps and
          traffic["validation_reductions"] == steps+1, traffic)
    expect = int(case == "patch" or (case == "octree" and sites == 2) or (case == "third" and sites == 3))
    check(traffic["mixed_faces"] == CASES[case][1] and
          mixed == traffic["remote_active_mixed_faces"] == expect, traffic)
    boxes = 1 if case == "patch" else remote//4
    # Each peer gets a job and returns one reply. Two initial sums
    # per block, one remote wall budget, one activity flag per mixed cut.
    expected = 30*(sites-1)+6*boxes+8*(mixed+2+2*boxes+((n+5)*remote if output else 3*boxes))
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
        requested = name.replace("_", "-") if alias else name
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
            counters(n, case, sites, output, diagnostics, traffic)
            print(name, folder.parent.name, folder.name, traffic, flush=True)
        return diagnostics, path

    with tempfile.TemporaryDirectory() as tmp:
        root = args.work or Path(tmp)
        if args.work:
            root.mkdir()
        problem = "radiating_blast"
        for n in (1, 2, 3):
            run(root, n, "octree", 2, CASES["octree"][5], reject=True)
            for case, (w, levels, ratio, _, rsla, end) in CASES.items():
                # Radiation determines the CFL in all these controls.
                # Stay just below each interior prefix to avoid a tiny
                # extra step after the conversion back to code time.
                cap = (.25*RADIUS)*rsla/(w*ratio**levels*C)
                old, step, net = None, 0, [0., 0.]
                clock = 0.
                while clock < end:
                    target = min(clock+cap, end)
                    t = end if target == end else target*(1-2.e-15)
                    diagnostics, path = run(root, n, case, 1, t)
                    step += 1
                    old = inspect(path, n, case, diagnostics, old, step, target-clock, net)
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
