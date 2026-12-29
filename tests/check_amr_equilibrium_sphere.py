"""FV1 radial Gaussian bulb. Verify mixed-shell fluxes, scattering, and HPX ownership."""

import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_emitting_sphere import close, interior
from check_amr_gaussian_fv import check
from check_amr_gaussian_moments import quadrature, realizable


# Both mixed meshes split at the first level transition on two owners.
# With three localities the patch run has one idle participant.
CASES = {
    "octree": (12, 1, 2, .2, .055, 1.),
    "patch": (16, 1, 3, .2, .055, 1.5),
    "uniform": (64, 0, 2, .2, .019, 1.),
}
SOLID = 4*math.pi
POWER, SIGMA, CHI = .01, .2, 5.
RADIAL = list(quadrature(4))
SOURCE = list(quadrature(16))


def geometry(case):
    w, _, ratio, *_ = CASES[case]
    fine = {"uniform": 0, "octree": 4, "patch": 8}[case]
    for j in range(w):
        level = int(j < fine)
        scale = ratio**level
        h = 1/(w*scale)
        for k in range(scale):
            i = j*scale + k
            yield i*h, (i+1)*h, h, level


def initial(a, b, n):
    # Integrate the diffusion profile with the benchmark's four nodes.
    # Integrate the volumetric Gaussian separately from its analytic flux.
    def average(f, rule):
        vol = (b**3-a**3)/3
        return (b-a)/vol * math.fsum(w*r*r*f(r) for x, w in rule
                                     for r in [(a+b+(b-a)*x[1])/2])

    def fraction(s):
        return math.erf(s) - 2/math.sqrt(math.pi)*s*math.exp(-s*s)

    e = 1 + 3*CHI*POWER/SOLID*average(lambda r: math.erf(r/SIGMA)/r, RADIAL)
    f = POWER/SOLID*average(lambda r: fraction(r/SIGMA)/r**2, RADIAL)
    source = POWER/(math.pi**1.5*SIGMA**3)*average(lambda r: math.exp(-(r/SIGMA)**2), SOURCE)
    u = [e, f]
    for _ in range(1, n):
        u.append(close(u))
    return u, source


def reference(n, mesh, end, ratio):
    states, sources = zip(*(initial(a, b, n) for a, b, _, _ in mesh))
    cells = [u.copy() for u in states]
    dr = mesh[-1][2]
    ghost, _ = initial(1., 1.+dr, n)
    dtmax = .25*min(h for _, _, h, _ in mesh)/(1/ratio)
    time, steps, escaped, seam = 0., 0, 0., 0.
    while time < end:
        dt = min(dtmax, end-time)
        closed = [u + [close(u)] for u in cells + [ghost]]
        faces = [[0.]*(n+1)]
        for i in range(1, len(closed)):
            h = mesh[i][2] if i < len(mesh) else dr
            tau = CHI*(mesh[i-1][2] + h)/2
            faces.append(interior(closed[i-1], closed[i], tau))
            if i < len(mesh) and mesh[i-1][3] != mesh[i][3]:
                seam += dt*SOLID*mesh[i][0]**2*faces[-1][0]
        escaped += dt*SOLID*faces[-1][0]
        for i, (a, b, _, _) in enumerate(mesh):
            # Conservative shell equation in physical coordinates. Scattering
            # relaxes even moments toward isotropy without changing energy.
            vol = (b**3-a**3)/3
            z = CHI*dt/ratio
            for k in range(n+1):
                curvature = k*(b*b-a*a)/2*(closed[i][k-1] - closed[i][k+1])
                net = a*a*faces[i][k] - b*b*faces[i+1][k] + curvature
                transported = closed[i][k] + dt*net/(ratio*vol)
                if k == 0:
                    cells[i][0] = transported + dt*sources[i]/ratio
                else:
                    gain = 0. if k % 2 else (z*cells[i][0]+dt*sources[i]/ratio)/(k+1)
                    cells[i][k] = (transported + gain)/(1+z)
        time += dt
        steps += 1
    if n == 1:
        for u in cells:
            u.append(close(u))
    return states, sources, cells, steps, escaped, seam


def inspect(path, n, case, diagnostics):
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
    states, sources, ref, steps, escape, seam = reference(n, shells, end, rsla)
    check(len(rows) == len(shells) == int(mesh["cells"]), mesh)
    check(int(mesh["finest_level"]) == levels and int(report["steps"]) == steps, report)
    check(mesh["layout"] == ("patch" if case == "patch" else "octree") and
          int(mesh["patches"]) == (2 if case == "patch" else len(shells)//4) and
          mesh["stepping"] == "synchronized" and mesh["layout_changes"] == "0", mesh)
    check(int(mesh["fine_steps"]) == steps and int(mesh["cell_updates"]) == len(shells)*steps, mesh)
    energy, initial_energy, error, deposited, cut = 0., 0., 0., 0., 0.
    for row, (a, b, h, level), u, power in zip(rows, shells, states, sources):
        check(abs(row["r"] - (a+b)/2) < 1.e-15 and row["dx"] == h and row["level"] == level, row)
        check(all(map(math.isfinite, row.values())), row)
        realizable([row[k] for k in fields])
        check(row["v"] == 0 and max(abs(row[k]-1.) for k in
              ("rho", "gas_energy", "Tgas", "Tgas_initial")) < 1.e-13, row)
        check(abs(row["Trad"]**4 - row["E"]) < 1.e-13 and
              abs(row["luminosity"] - SOLID*row["r"]**2*row["F"]) < 1.e-14, row)
        check(abs(row["E_initial"] - u[0]) < 1.e-13 and abs(row["F_initial"] - u[1]) < 1.e-13 and
              (n != 3 or abs(row["Q_initial"] - u[3]) < 2.e-11), row)
        dv = SOLID*(b**3-a**3)/3
        energy += dv*rsla*row["E"]
        initial_energy += dv*rsla*u[0]
        deposited += dv*power*end
        error += dv*abs(row["E"] - u[0])
        if level:
            cut += dv*(power*end - rsla*(row["E"] - u[0]))
    if levels:
        check(abs(cut - seam) < 2.e-12 and abs(seam) > 1.e-7, (case, cut, seam))
    expected = dict(initial_energy=initial_energy, energy=energy, deposited=deposited, escaped=escape,
                    c_over_chat=rsla, max_Tgas=1., rho_left=1., diffusion_mean_abs_E=3*error/SOLID)
    check(all(abs(float(report[k])-v) < 2.e-12 for k, v in expected.items()), (report, expected))
    check(abs(energy-initial_energy+escape-deposited) < 2.e-12 and
          0 <= float(report["energy_residual"]) < 1.e-10 and deposited > 0., report)
    worst = [max(abs(r[k]-v[j]) for r, v in zip(rows, ref)) for j, k in enumerate(fields)]
    check(max(worst) < 2.e-11, (case, n, worst))
    print(f"M{n}", case, "steps", steps, "source", deposited, "escape", escape,
          "mixed_flux_integral", seam, "max_errors", worst, flush=True)


def counters(n, case, sites, output, steps, traffic):
    cells, boxes, mixed = {
        "octree": {2: (8, 2, 1), 3: (12, 3, 0)},
        "patch": {2: (8, 1, 1), 3: (8, 1, 1)},
        "uniform": {2: (32, 8, 0), 3: (44, 11, 0)},
    }[case][sites]
    size = 35*(sites-1) + 6*boxes + 8*(1+mixed+((n+1)*cells if output else 3*boxes))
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

    def run(root, n, case, sites, output=True, reject=False, alias=False):
        name = f"equilibrium_sphere_m{n}"
        requested = "equilibrium_sphere" if alias else name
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
                if case == "octree" and n == 1:
                    actual, other = run(root, n, case, 2, alias=True)
                    check(actual == diagnostics and other.read_bytes() == profile, "M1 alias")
                if case == "uniform":
                    native, old = run(root, n, "native", 1)
                    check(native["steps"] == diagnostics[1]["steps"], "Native clock")
                    stripped = [row.rsplit(b",", 2)[0] for row in profile.splitlines()]
                    check(stripped == old.read_bytes().splitlines(), f"Native M{n} profile mismatch")
            print(f"PASS equilibrium sphere M{n} FV1 independent closure, mixed owners and native parity", flush=True)


if __name__ == "__main__":
    main()
