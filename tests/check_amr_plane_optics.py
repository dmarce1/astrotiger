"""Independent finite-volume checks for the four planar optical tests.

Run the same executable at each owner count. Reconstruct the leaf geometry
from the physical tag regions and integrate the first and last updates using
the printed fields. No solver modules or third-party Python packages needed.
"""

import argparse
import csv
import filecmp
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


ENDS = {"line_source": .45, "crossing_beams": .4, "single_shadow": .5, "double_shadow": .5}
CASES = {f"{p}_m{n}": (p, n) for p in ENDS for n in range(1, 5)}
MOMENTS = ("E", "Fx", "Fy", "Pxx", "Pxy", "Pyy", "Qxxx", "Qxxy", "Qxyy", "Qyyy",
           "Rxxxx", "Rxxxy", "Rxxyy", "Rxyyy", "Ryyyy")
BUDGET = ("initial_energy", "incoming", "outgoing", "absorbed", "underflow_energy", "energy")
ZERO = (0.,)*6


def check(ok, detail):
    if not ok:
        raise RuntimeError(str(detail))


def close(a, b, label, tol=3e-12):
    check(math.isclose(a, b, rel_tol=tol, abs_tol=tol), (label, a, b))


def aperture(x, dx, center):
    # Integrate the intersection with the periodic copies of a width-.1 slit.
    offset = x - center
    shift = math.floor(offset + .5)
    return max(0., min(offset + dx/2, shift + .05) - max(offset - dx/2, shift - .05))/dx


def opacity(x, y):
    r = (x/.1)**2 + (y/.06)**2
    rho = 1 + 9/(1 + math.exp(10*(r - 1))) if r < 6 else 1.
    return rho**5.5


class Mesh:
    def __init__(self, problem, degree, one_beam, layout, mixed):
        self.line = problem == "line_source"
        self.cross = problem == "crossing_beams"
        self.single = problem == "single_shadow"
        self.shadow = self.single or problem == "double_shadow"
        self.n, self.one = degree, one_beam
        self.nx = 20
        self.ny = 20 if self.line else 80 if self.cross else 12
        self.width = 4 if self.line else 1
        self.height = .6 if self.shadow else 4
        angle = math.radians(45 if self.cross else 0 if self.single else 14)
        self.c, self.s = math.cos(angle), math.sin(angle)
        self.fields = MOMENTS[:{1: 6, 2: 6, 3: 10, 4: 15}[degree]]
        self.reference = "r" if self.line else "E_rays" if self.cross else "chi"
        self.leaves = {}
        self.cover = {}
        self.mixed = mixed
        # With B2 both W20 screen interfaces fall inside their owners
        # on the two-site Morton cut. B4 puts active subfaces across it.
        block = 4 if layout == "patch" or self.shadow else 2
        # Integer tenths of a base cell. Require positive overlap, not
        # just a shared boundary. Name a leaf by its finest lower corner.
        bounds = (80, 120, 80, 120) if self.line else (
            (40, 160, 0, 60) if self.cross else (70, 130, 36, 84))
        xl, xh, yl, yh = bounds
        for iy in range(self.ny):
            for ix in range(self.nx):
                bx, by = ix//block*block, iy//block*block
                fine = mixed and 10*bx < xh and 10*(bx+block) > xl and 10*by < yh and 10*(by+block) > yl
                span = 1 if fine else 2
                dx, dy = self.width*span/(2*self.nx), self.height*span/(2*self.ny)
                for j in range(2*iy, 2*iy+2, span):
                    for i in range(2*ix, 2*ix+2, span):
                        x = (i/2+span/4-(0 if self.cross else self.nx/2))*self.width/self.nx
                        y = (j/2+span/4-(0 if self.cross else self.ny/2))*self.height/self.ny
                        self.leaves[i, j] = (x, y, dx, dy, span)
                        for v in range(j, j+span):
                            for u in range(i, i+span):
                                self.cover[u, v] = (i, j)
        self.cap = .85 / (self.nx/self.width + self.ny/self.height) / (2 if mixed else 1)
        self.cuts = sum(self.leaves[other][4] != cell[4] for key, cell in self.leaves.items()
                        for _, sign, other, _ in self.faces(key) if sign > 0 and other is not None)

    def faces(self, key):
        i, j = key
        span = self.leaves[key][4]
        for sign, delta in ((-1, -1), (1, span)):
            for offset in range(span):
                col = i+delta
                if self.cross:
                    col %= 2*self.nx
                yield 0, sign, self.cover.get((col, j+offset)), 1/span
                yield 1, sign, self.cover.get((i+offset, j+delta)), 1/span

    def illumination(self, x, dx):
        return aperture(x, dx, .25), 0. if self.one else aperture(x, dx, .75)

    def check_angles(self, u, first):
        e, fx, fy, pxx, pxy, pyy = u[:6]
        check(e >= 0 and math.hypot(fx, fy) <= (1+1.e-11)*e, ("flux", u))
        if not e:
            check(not any(u), ("vacuum", u))
            return
        if self.n == 1:
            # Levermore Eddington tensor in the frame of the measured flux.
            a, b = fx/e, fy/e
            f2 = a*a + b*b
            chi = (3+4*f2)/(5+2*math.sqrt(4-3*f2))
            k = (3*chi-1)/(2*f2) if f2 else 0.
            d = (1-chi)/2
            for val, target in zip((pxx, pxy, pyy), (d+k*a*a, k*a*b, d+k*b*b)):
                close(val/e, target, "M1 tensor")
        if self.line:
            # Isotropic sphere moments and their first directed transport.
            if first and self.n > 1:
                expected = (e/3, 0, e/3, .6*fx, .2*fy, .2*fx, .6*fy, e/5, 0, e/15, 0, e/5)
                for val, target in zip(u[3:], expected):
                    close(val, target, "impulse scattering")
        elif self.n > 1 or self.single or self.one:
            # A mixture of the two inlet rays has just one free weight.
            c, s = self.c, self.s
            a, b = (-c, s) if self.cross else (c, -s)
            weight = e if self.single or self.one else .5*(e+(fx/c if self.cross else fy/s))
            check(-2e-12*e <= weight <= (1+2e-12)*e, ("ray weight", weight, u))
            for field, val in zip(self.fields[1:], u[1:]):
                i, j = field.count("x"), field.count("y")
                target = weight*c**i*s**j + (e-weight)*a**i*b**j
                close(val, target, field)

    def read(self, path, t, native=False, first=False):
        states = {}
        with path.open(newline="") as stream:
            rows = csv.DictReader(stream)
            columns = ["x", "y", *self.fields, self.reference]
            if not native:
                columns += ["level", "dx", "dy"]
            check(rows.fieldnames == columns, (path, rows.fieldnames))
            for row in rows:
                r = {k: float(v) for k, v in row.items()}
                check(all(map(math.isfinite, r.values())), row)
                x, y = r["x"], r["y"]
                i = math.floor((x/self.width + (0 if self.cross else .5))*2*self.nx)
                j = math.floor((y/self.height + (0 if self.cross else .5))*2*self.ny)
                key = self.cover[i, j]
                check(key not in states, ("duplicate", key))
                cx, cy, dx, dy, span = self.leaves[key]
                close(x, cx, "x")
                close(y, cy, "y")
                if not native:
                    check(r["level"] == 2-span, ("level", row))
                    close(r["dx"], dx, "dx")
                    close(r["dy"], dy, "dy")
                if self.cross:
                    target = 0.
                    if y <= self.s*t:
                        target = aperture(x-y, dx, .25) + (0. if self.one else aperture(x+y, dx, .75))
                else:
                    target = math.hypot(x, y) if self.line else opacity(x, y)
                close(r[self.reference], target, self.reference)
                states[key] = tuple(r[f] for f in self.fields)
                self.check_angles(states[key], first)
        check(states.keys() == self.leaves.keys(), ("coverage", len(states), len(self.leaves)))
        return states

    def initial(self):
        result = {}
        for key, (x, y, dx, dy, _) in self.leaves.items():
            e = .25/(dx*dy) if self.line and abs(x) < dx and abs(y) < dy else 0.
            result[key] = (e, 0., 0., e/3, 0., e/3)
        return result

    def budget(self, data, t, report, native=False):
        total = math.fsum(u[0]*self.leaves[k][2]*self.leaves[k][3] for k, u in data.items())
        close(float(report["energy"]), total, "integral", 6e-10 if native else 3e-12)
        residual = float(report["energy_residual"])
        check(0 <= residual < 1e-9, report)
        if native:
            return
        initial, incoming, outgoing, absorbed, underflow, energy = (float(report[k]) for k in BUDGET)
        # Project each unit-brightness inlet on its physical normal.
        rate = 0. if self.line else .1*self.s*(1 if self.one else 2) if self.cross else (
            .6 if self.single else 1.2*self.c + 2*self.s)
        close(initial, float(self.line), "impulse")
        close(incoming, rate*t, "inlet")
        check(absorbed > 0 if self.shadow else absorbed == 0, report)
        check(0 <= underflow < 1e-295 if self.cross else underflow == 0, report)
        close(energy+outgoing+absorbed+underflow, initial+incoming, "signed balance")

    def boundary(self, axis, sign, u, x, dx):
        e, fx, fy, xx, xy, yy = u[:6]
        flux = (fy, xy, yy) if axis else (fx, xx, xy)
        if self.line:
            loss = tuple(.5*(u[k]+sign*flux[k]) for k in range(3))
            return 0., loss
        c, s = self.c, self.s
        if self.cross and sign < 0:
            up, down = self.illumination(x, dx)
            incoming = s*(up+down)
            loss = [0.]*3
            if self.n == 1 and e:
                # Kanno, Harada & Hanawa (2013), half-range M1 escape.
                beta = 3/(2+math.sqrt(4-3*((fx/e)**2+(fy/e)**2)))
                vx, vy = beta*(fx/e), -beta*(fy/e)
                q = math.sqrt(max(vy**2, 1-vx**2))
                if q:
                    factor = (1+vy/q)**3*e/(4*(3+vx**2+vy**2))
                    loss = [factor*(3*q-vy), factor*(3*q-vy)*vx, -2*factor*q*q]
            return incoming, tuple(a-b for a, b in zip(loss, (incoming, c*s*(up-down), s*incoming)))
        if self.shadow and axis:
            if self.single:
                return 0., ZERO[:3]
            loss = max(0., min(s*e, .5*(s*e+sign*fy)))
            out = (1., fx/e, fy/e) if self.n == 1 and e else (1., c, sign*s)
            return s, tuple(loss*a-s*b for a, b in zip(out, (1., c, -sign*s)))
        if sign < 0:
            inc = c if self.single else 2*c
            return inc, (-inc, -inc*c, 0.)
        return 0., flux

    def update(self, old, new, dt, prev, report):
        # Gather a signed face integral on finest edge segments, including
        # wrapping x edges and both external faces of a corner cell.
        outgoing = absorbed = 0.
        wrapped = mixed = 0
        screen = 0.
        for key, (x, y, dx, dy, span) in self.leaves.items():
            u = old[key]
            result = list(u[:3])
            for axis, sign, neighbor, fraction in self.faces(key):
                scale = dt*fraction/(dy if axis else dx)
                if neighbor is None:
                    inc, flux = self.boundary(axis, sign, u, x, dx)
                    outgoing += scale*dx*dy*(inc+flux[0])
                else:
                    other = old[neighbor]
                    if u[0] or other[0]:
                        mixed += span != self.leaves[neighbor][4]
                        wrapped += abs(key[0]-neighbor[0]) > self.nx
                    fields = (2, 4, 5) if axis else (1, 3, 4)
                    flux = (.5*(u[k]-other[k]+sign*(u[j]+other[j])) for k, j in enumerate(fields))
                for k, f in enumerate(flux):
                    result[k] -= scale*f
            actual = new[key]
            if self.shadow:
                depth = dt*opacity(x, y)
                absorbed += depth*actual[0]*dx*dy
                if depth > 100*dt:
                    screen += depth*actual[0]*dx*dy
                result = [v/(1+depth) for v in result]
            elif self.line:
                result[1:] = [v/(1+dt) for v in result[1:]]
            for field, a, b in zip(self.fields, actual, result):
                close(a, b, (key, field))
        for field, value in (("absorbed", absorbed), ("outgoing", outgoing)):
            close(float(report[field])-float(prev.get(field, 0)), value, field)
        if prev:
            check(mixed > 0 and (wrapped > 0 if self.cross else wrapped == 0), (mixed, wrapped))
            if self.shadow:
                check(screen > 0, "no absorption inside the dense screen")
            print("Last step", "mixed", mixed, "wrap", wrapped, "screen loss", screen, flush=True)


def clock(mesh, end):
    t = prev = 0.
    steps = 0
    while t < end:
        prev = t
        t += min(mesh.cap, end-t)
        steps += 1
    return steps, prev


def traffic(mesh, sites, report):
    keys = ("remote_cells", "halo_bytes", "halo_buffers", "transfer_bytes", "transfer_buffers",
            "mixed_faces", "remote_mixed_faces", "remote_active_mixed_faces", "validation_reductions")
    stats = {k: int(report[k]) for k in keys}
    check(int(report["localities"]) == sites and 0 < stats["remote_cells"] < len(mesh.leaves), stats)
    check(all(stats[k] > 0 for k in keys[:5]), stats)
    check(stats["mixed_faces"] == mesh.cuts and
          0 < stats["remote_active_mixed_faces"] <= stats["remote_mixed_faces"] <= mesh.cuts, stats)
    return stats

def diagnostic(mesh, data, t, report):
    total = weight = 0.
    for (i, j), (x, y, dx, dy, span) in mesh.leaves.items():
        e, _, fy = data[i, j][:3]
        if mesh.line:
            if math.hypot(x, y) > t:
                total += e*dx*dy
        elif mesh.cross:
            rays = 0.
            if y <= mesh.s*t:
                rays = aperture(x-y, dx, .25) + (0. if mesh.one else aperture(x+y, dx, .75))
            total += abs(e-rays)*dx*dy/4
            if j+span == 2*mesh.ny:
                weight += fy*dx
        elif i+span == 2*mesh.nx and abs(y) <= max(.03, dy/2):
            total += dy*e
            weight += dy
    if mesh.cross:
        close(float(report["outgoing_flux"]), weight, "top flux")
        close(float(report["ray_L1"]), total, "ray norm")
    elif mesh.line:
        close(float(report["outside_front"]), total, "front")
    else:
        close(float(report["downstream_center_E"]), total/weight, "transmission")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--three", required=True)
    parser.add_argument("--case", action="append", choices=CASES)
    parser.add_argument("--layout", choices=("octree", "patch"))
    parser.add_argument("--artifacts", type=Path)
    args = parser.parse_args()
    launchers = {1: args.one, 2: args.launcher, 3: args.three}
    layouts = [args.layout] if args.layout else ["octree", "patch"]
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def run(mesh, sites, t, label, layout=None, output=True, alias=False):
        folder = root / (name + ("_one" if mesh.one else "")) / (layout or "native") / f"{label}-{sites}"
        folder.mkdir(parents=True)
        requested = name.removesuffix("_m1").replace("_", "-") if alias else name
        cmd = shlex.split(launchers[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            f"--run.problem={requested}", f"--grid.cellsPerAxis={mesh.nx}", "--grid.order=1",
            f"--run.finalTime={t}", f"--output.enabled={str(output).lower()}"]
        if mesh.one:
            cmd.append("--run.mode=one_beam")
        if layout:
            cmd += [f"--amr.layout={layout}", "--amr.levels=1", "--amr.ratio=2",
                    f"--amr.threshold={1 if mesh.mixed else 2}", "--amr.subcycle=false",
                    "--amr.regridInterval=0"]
            if layout == "octree":
                cmd.append(f"--amr.blockSize={4 if mesh.shadow else 2}")
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1",
                    "--amr.distributed=true"]
        (folder / "command.txt").write_text(shlex.join(cmd)+"\n")
        proc = subprocess.run(cmd, cwd=folder, env=env, text=True, timeout=180,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (folder / "driver.log").write_text(proc.stdout)
        path = folder / (name+".csv")
        check(not proc.returncode and set(folder.glob("*.csv")) == ({path} if output else set()),
              (folder, proc.stdout))
        report = dict(item.split("=", 1) for item in proc.stdout.split() if "=" in item)
        steps = clock(mesh, t)[0]
        check(report["problem"] == name and int(report["steps"]) == steps, (folder, report))
        if not layout:
            check("amr dimensions=" not in proc.stdout, report)
            return report, path
        expected = {"angular_degree": mesh.n, "nx": mesh.nx, "ny": mesh.ny, "dimensions": 2,
                    "cells": len(mesh.leaves), "finest_level": int(mesh.mixed), "localities": sites,
                    "mixed_faces": mesh.cuts, "layout_changes": 0, "fine_steps": steps,
                    "cell_updates": steps*len(mesh.leaves), "validation_reductions": steps+1 if sites > 1 else 0}
        check(report["layout"] == layout and report["stepping"] == "synchronized"
              and all(int(report[k]) == v for k, v in expected.items()), (folder, expected, report))
        if sites > 1:
            stats = traffic(mesh, sites, report)
            check(int(report["remote_updates"]) == steps*stats["remote_cells"]
                  and stats["transfer_buffers"] == 2*(sites-1), report)
            print(folder.name, stats, flush=True)
        return report, path

    def mixed(layout, one, t):
        mesh = Mesh(problem, degree, one, layout, True)
        previous = clock(mesh, t)[1]
        old = mesh.initial()
        before = {}
        for label, stamp in (("first", mesh.cap), ("penultimate", previous), ("final", t)):
            report, path = run(mesh, 1, stamp, label, layout)
            data = mesh.read(path, stamp, first=label == "first")
            mesh.budget(data, stamp, report)
            diagnostic(mesh, data, stamp, report)
            if label == "first":
                mesh.update(old, data, stamp, before, report)
            elif label == "penultimate":
                old, before = data, report
            else:
                mesh.update(old, data, t-previous, before, report)

        for sites in (2, 3):
            actual, other = run(mesh, sites, t, "final", layout, alias=sites == 2)
            check(filecmp.cmp(path, other, shallow=False), (path, other, "HPX parity"))
            mesh.budget(data, t, actual)
            diagnostic(mesh, data, t, actual)
            for key in BUDGET:
                close(float(actual[key]), float(report[key]), key)
        silent, _ = run(mesh, 3, t, "silent", layout, output=False, alias=True)
        diagnostics = ("ray_L1", "outgoing_flux") if mesh.cross else (
            ("outside_front",) if mesh.line else ("downstream_center_E",))
        for key in (*BUDGET, *diagnostics, "energy_residual", "steps", "halo_bytes", "halo_buffers",
                    "remote_cells", "remote_mixed_faces", "remote_active_mixed_faces"):
            check(actual[key] == silent[key], ("silent", key, actual[key], silent[key]))
        fields = 4 if degree == 1 else len(mesh.fields)
        check(int(actual["transfer_bytes"])-int(silent["transfer_bytes"]) ==
              int(actual["remote_cells"])*8*fields, ("silent payload", actual, silent))
        print("PASS mixed", name, one, layout, len(data), mesh.cuts, report["steps"], flush=True)

    with tempfile.TemporaryDirectory(prefix="plane_optics_") as tmp:
        root = args.artifacts or Path(tmp)
        if args.artifacts:
            root.mkdir(parents=True)
        for name in args.case or CASES:
            problem, degree = CASES[name]
            end = ENDS[problem]
            for one in ([False, True] if problem == "crossing_beams" else [False]):
                print("Checking", name, "one_beam" if one else "default", flush=True)
                control = Mesh(problem, degree, one, layouts[0], False)
                native, path = run(control, 1, end, "control")
                reference = control.read(path, end, native=True)
                control.budget(reference, end, native, native=True)
                report, path = run(control, 1, end, "uniform", layouts[0])
                unrefined = control.read(path, end)
                control.budget(unrefined, end, report)
                diagnostic(control, unrefined, end, report)
                for key, expected in reference.items():
                    for field, a, b in zip(control.fields, expected, unrefined[key]):
                        close(a, b, (name, key, field, "native"))
                print("PASS native", name, one, len(reference), flush=True)
                for layout in layouts:
                    mixed(layout, one, end)


if __name__ == "__main__":
    main()
