"""Independent fixed radial Ensman heating/cooling checks, in CGS throughout."""

import sys
import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_emitting_sphere import close, interior, vacuum
from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import quadrature, realizable

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


# The octree and cut cases split a coarse/fine face with two and three
# owners respectively. On the two-patch case the third locality is idle.
CASES = {
    "octree": (12, 1, 2, .05, 200., 1.),
    "cut": (16, 1, 2, .05, 300., 2.),
    "patch": (16, 1, 3, .05, 200., 1.5),
    "uniform": (32, 0, 2, .05, 160., 1.),
}
C, KB = pc.SPEED_OF_LIGHT, pc.BOLTZMANN
AR = pc.RADIATION_CONSTANT
CV = 3*KB/pc.HYDROGEN_MASS
R, EDGE, RHO, CHI = 2.5e14, 2.e14, 3.e-11, 1.19e-11
SOLID = 4*math.pi
RADIAL = list(quadrature(4))


def geometry(case):
    w, _, ratio, *_ = CASES[case]
    first = {"octree": 8, "cut": 8, "patch": 4, "uniform": w}[case]
    for j in range(w):
        level = int(j >= first)
        scale = ratio**level
        dr = R/(w*scale)
        for k in range(scale):
            i = j*scale + k
            yield i*dr, (i+1)*dr, dr, level


def initial(heat, n, a, b, dr):
    # Ensman (1994), ApJ 424, 275. Integrate the native shell data in
    # physical spherical volume, splitting the cut cell at the material edge.
    power = (3.16e36 if heat else 1.e38) / (SOLID*C)
    bottom = power / EDGE**2
    surface = AR*800**4 if heat else math.sqrt(3)*bottom
    dv = (b**3 - a**3)/3
    density = RHO*(1.e-10 + (1-1.e-10)*max(0., min(b, EDGE)**3-a**3)/(3*dv))
    edges = [a, EDGE, b] if a < EDGE < b else [a, b]
    terms = []
    for l, r in zip(edges, edges[1:]):
        for x, w in RADIAL:
            t = (l+r+x[1]*(r-l))/2
            if t <= EDGE:
                phi = (3-(t/dr)**2)/(2*dr) if not a else 1/t
                e = surface + 3*CHI*power*(phi - 1/EDGE)
            else:
                e = bottom*(EDGE/t)**2 + (surface-bottom)*(EDGE/t)**4
            terms.append(w*(r-l)*t**2*e/dv)
    e = math.fsum(terms)
    # Integrate F/c analytically. The central luminosity grows as r^3.
    h = power*(dr/4 if not a else b-a)/dv
    u = [e, h]
    while len(u) < n+1:
        u.append(close(u))
    return u, density, density*CV*(e/AR)**.25


def material(e, gas, rho, z, rsla):
    # Bracket temperature by the gas and radiation temperatures. Solve
    # the backward Euler balance by bisection independently of thermalRoot.
    left, right = sorted((gas/(rho*CV), (e/AR)**.25))
    for _ in range(64):
        t = (left+right)/2
        if rho*CV*t - gas > rsla*z*(e-AR*t**4)/(1+z):
            right = t
        else:
            left = t
    t = (left+right)/2
    return (e + z*AR*t**4)/(1+z), rho*CV*t


def reference(heat, n, shells, end, rsla):
    seeds = [initial(heat, n, a, b, dr) for a, b, dr, _ in shells]
    cells = [u.copy() for u, _, _ in seeds]
    gas = [g for _, _, g in seeds]
    absorbed = [0.] * len(cells)
    chi = [CHI*rho/RHO for _, rho, _ in seeds]
    dtmax = .25*min(h for _, _, h, _ in shells)*rsla/C
    time, steps, escaped, seam = 0., 0, 0., 0.
    while time < end:
        dt = min(dtmax, end-time)
        closed = [u + [close(u)] for u in cells]
        faces = [[0.]*(n+1)]
        for i in range(1, len(shells)):
            a, _, dr, level = shells[i]
            tau = min(chi[i-1], chi[i])*(shells[i-1][2]+dr)/2
            faces.append(interior(closed[i-1], closed[i], tau))
            if level != shells[i-1][3]:
                seam += dt*C*SOLID*a*a*faces[-1][0]
        faces.append(vacuum(cells[-1], closed[-1][-1]))
        escaped += dt*C*SOLID*R**2*faces[-1][0]
        for i, (a, b, _, _) in enumerate(shells):
            vol = (b**3-a**3)/3
            depth = chi[i]*C*dt/rsla
            old = closed[i]
            transported = []
            for k in range(n+1):
                curvature = k*(b*b-a*a)/2*(old[k-1] - old[k+1])
                net = a*a*faces[i][k] - b*b*faces[i+1][k] + curvature
                transported.append(old[k] + C*dt*net/(vol*rsla))
            injection = 1.e38*dt/(SOLID*vol*rsla) if heat and not i else 0.
            z = depth*(1.e-5 if heat else 1.e-7)
            e, gas[i] = material(transported[0]+injection, gas[i], seeds[i][1], z, rsla)
            # The material gains c*dt*kappa*(E_new - a_R*T_new^4).
            # Integrate that exchange directly. Differencing gas totals
            # of order 1e44 erg loses precision on a 1e39 erg flux scale.
            temperature = gas[i]/(seeds[i][1]*CV)
            absorbed[i] += rsla*z*(e-AR*temperature**4)
            cells[i][0] = e
            for k in range(1, n+1):
                gain = 0. if k % 2 else ((1+depth)*e-transported[0])/(k+1)
                cells[i][k] = (transported[k]+gain)/(1+depth)
        time += dt
        steps += 1
    if n == 1:
        for u in cells:
            u.append(close(u))
    return seeds, cells, gas, absorbed, steps, escaped, seam


def inspect(path, heat, n, case, diagnostics):
    mesh, report = diagnostics
    w, levels, _, _, end, rsla = CASES[case]
    shells = list(geometry(case))
    fields = ["E", "F", "P"] + (["Q"] if n == 3 else [])
    names = ["r", "E", "F", "P", "rho", "v", "gas_energy", "Tgas", "Trad", "luminosity",
             "E_initial", "F_initial", "Tgas_initial"]
    if n == 3:
        names += ["Q", "Q_initial"]
    with path.open() as stream:
        rows = csv.DictReader(stream)
        check(rows.fieldnames == names + ["level", "dx"], rows.fieldnames)
        rows = [{k: float(v) for k, v in row.items()} for row in rows]
    seeds, ref, gas, absorbed, steps, escape, seam = reference(heat, n, shells, end, rsla)
    check(len(rows) == len(shells) == int(mesh["cells"]), mesh)
    check(int(mesh["finest_level"]) == levels and int(report["steps"]) == steps, report)
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          int(mesh["patches"]) == (2 if case == "patch" else len(shells)//4) and
          mesh["stepping"] == "synchronized" and mesh["layout_changes"] == "0", mesh)
    check(int(mesh["fine_steps"]) == steps and int(mesh["cell_updates"]) == len(shells)*steps, mesh)
    energy, initial_energy, peak = 0., 0., 0.
    changes = []
    worst = [0.] * (len(fields)+1)
    for row, (a, b, dr, level), (u, rho, g), truth, gt, gain in zip(rows, shells, seeds, ref, gas, absorbed):
        check(abs(row["r"]-(a+b)/2) < 1.e-14*R and row["dx"] == dr and row["level"] == level, row)
        check(all(map(math.isfinite, row.values())) and row["v"] == 0., row)
        m = [row[k]/(C if k == "F" else 1) for k in fields]
        realizable(m)
        check(row["gas_energy"] > 0 and row["Tgas"] > 0 and row["Trad"] > 0, row)
        check(abs(row["rho"]/rho-1) < 1.e-12 and abs(row["Tgas"]*rho*CV/row["gas_energy"]-1) < 1.e-12 and
              abs(row["Trad"]**4*AR/m[0]-1) < 1.e-12 and
              math.isclose(row["luminosity"], SOLID*row["r"]**2*row["F"], rel_tol=1.e-13), row)
        check(abs(row["E_initial"]/u[0]-1) < 1.e-12 and abs(row["F_initial"]/(u[1]*C)-1) < 1.e-12 and
              abs(row["Tgas_initial"]*rho*CV/g-1) < 1.e-12 and
              (n != 3 or abs(row["Q_initial"]-u[3]) < 2.e-11*u[0]), row)
        for k, v in enumerate(m):
            worst[k] = max(worst[k], abs(v-truth[k])/truth[0])
        worst[-1] = max(worst[-1], abs(row["gas_energy"]/gt-1))
        dv = SOLID*(b**3-a**3)/3
        energy += dv*(row["gas_energy"]+rsla*m[0])
        initial_energy += dv*(g+rsla*u[0])
        peak = max(peak, row["Tgas"])
        check(math.isclose(g+gain, row["gas_energy"], rel_tol=1.e-13), (row, g, gain))
        if level:
            changes.append(dv*(gain+rsla*(m[0]-row["E_initial"])))
    if levels:
        # Only the coarse center is powered. The outer refined region
        # gains energy from its inner face and loses it at the vacuum face.
        cut = math.fsum(changes)
        check(seam > 0 and abs(cut+escape-seam) < 3.e-11*max(escape, seam), (case, cut, escape, seam))
    deposited = 1.e38*end if heat else 0.
    expected = dict(initial_energy=initial_energy, energy=energy, deposited=deposited,
                    escaped=escape, c_over_chat=rsla, max_Tgas=peak, rho_left=RHO,
                    outer_flux_factor=ref[-1][1]/ref[-1][0])
    for key, value in expected.items():
        tol = 6.e-9 if key == "outer_flux_factor" else 6.e-10 if key == "max_Tgas" else 2.e-11
        check(math.isclose(float(report[key]), value, rel_tol=tol), (key, report, value))
    check(abs(energy-initial_energy+escape-deposited) < 2.e-11*energy and
          0 <= float(report["energy_residual"]) < 1.e-10 and escape > 0., report)
    check(max(worst) < 2.e-11, (heat, case, n, worst))
    print("heating" if heat else "cooling", f"M{n}", case, "steps", steps, "source", deposited,
          "escape", escape, "mixed_flux_integral", seam, "scaled_errors", worst, flush=True)


def counters(n, case, sites, output, steps, traffic):
    cells, boxes, mixed = {
        "octree": {2: (8, 2, 1), 3: (12, 3, 0)},
        "cut": {2: (12, 3, 0), 3: (16, 4, 1)},
        "patch": {2: (36, 1, 1), 3: (36, 1, 1)},
        "uniform": {2: (16, 4, 0), 3: (20, 5, 0)},
    }[case][sites]
    size = 30*(sites-1) + 6*boxes + 8*(2+mixed+((n+2)*cells if output else 3*boxes))
    packets = 2*(1 if case == "patch" else sites-1)*steps
    check(traffic["transfer_buffers"] == 2*(sites-1) and traffic["transfer_bytes"] == size and
          traffic["remote_cells"] == cells, f"Expected {cells} remote, {size} B, got {traffic}")
    check(traffic["halo_bytes"] == 8*(n+1)*packets and traffic["halo_buffers"] == packets and
          traffic["validation_reductions"] == steps+1 and traffic["remote_mixed_faces"] == mixed and
          traffic["remote_active_mixed_faces"] == mixed and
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

    def run(root, tag, n, case, sites, output=True, reject=False, alias=False):
        name = f"ensman_{tag}_m{n}"
        requested = f"ensman_{tag}" if alias else name
        native = case == "native"
        w, levels, ratio, threshold, end, rsla = CASES["uniform" if native else case]
        folder = root / requested / f"{case}-{sites}" / ("reject" if reject else "profile" if output else "silent")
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
        setup = fields("angular_degree=")
        check(setup["angular_degree"] == str(n), "Wrong degree")
        diagnostics = fields("amr dimensions=1 "), report
        if sites == 1:
            inspect(path, tag == "heating", n, case, diagnostics)
        else:
            traffic = {k: int(v) for k, v in fields(f"localities={sites} ").items()}
            counters(n, case, sites, output, int(report["steps"]), traffic)
            print(name, folder.parent.name, folder.name, traffic, flush=True)
        return diagnostics, path

    with tempfile.TemporaryDirectory() as tmp:
        root = args.work or Path(tmp)
        if args.work:
            root.mkdir()
        for tag in ("heating", "cooling"):
            for n in (1, 2, 3):
                run(root, tag, n, "octree", 2, reject=True)
                for case in CASES:
                    diagnostics, path = run(root, tag, n, case, 1)
                    profile = path.read_bytes()
                    for sites in (2, 3):
                        if launch[sites]:
                            actual, other = run(root, tag, n, case, sites)
                            check(actual == diagnostics and other.read_bytes() == profile, "HPX parity")
                    check(run(root, tag, n, case, 2, False)[0] == diagnostics, "Silent diagnostics")
                    if case == "octree" and n == 1:
                        actual, other = run(root, tag, n, case, 2, alias=True)
                        check(actual == diagnostics and other.read_bytes() == profile, "M1 alias")
                    if case == "uniform":
                        native, old = run(root, tag, n, "native", 1)
                        check(native["steps"] == diagnostics[1]["steps"], "Native clock")
                        stripped = [row.rsplit(b",", 2)[0] for row in profile.splitlines()]
                        check(stripped == old.read_bytes().splitlines(), f"Native M{n} profile mismatch")
                print(f"PASS Ensman {tag} M{n} FV1 independent closure, mixed owners and native parity", flush=True)


if __name__ == "__main__":
    main()
