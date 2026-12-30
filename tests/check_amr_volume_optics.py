#!/usr/bin/env python3
"""Independent FV1 controls for the Cartesian crossing and shadow problems.

Jiang, Stone & Davis (2014), https://arxiv.org/pdf/1403.6126#page=13,
give the shadow benchmarks. OctoII additionally resolves the third dimension
through the aperture and the cloud. On these data M2--M4 preserve the same
two directions. Transport two scalar intensities and integrate their angular
monomials, independent of the production closure and AMR face lists.
"""

import argparse
import csv
import filecmp
import itertools
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


CROSS = "crossing_beams"
SINGLE = "single_shadow"
DOUBLE = "double_shadow"
CASES = {f"{base}_3d_m{rank}": (base, rank) for base in (CROSS, SINGLE, DOUBLE)
         for rank in range(1, 4 if base == SINGLE else 5)}
LABELS = ("E Hx Hy Hz Pxx Pxy Pxz Pyy Pyz Qxxx Qxxy Qxxz Qxyy Qxyz Qyyy Qyyz "
          "Rxxxx Rxxxy Rxxxz Rxxyy Rxxyz Rxyyy Rxyyz Ryyyy Ryyyz").split()
SIDES = ("boundary_xlo", "boundary_xhi", "boundary_ylo", "boundary_yhi")
LOSSES = ("absorbed_integral", "underflow_integral")


def check(ok, message):
    if not ok:
        raise RuntimeError(str(message))


def close(a, b, label, scale=0.):
    check(abs(a-b) <= 3e-15 + 2e-12*max(abs(b), scale), f"{label}: {a} != {b}")


def accumulate(u, factor, v):
    for k, value in enumerate(v):
        u[k] += factor*value


def m1_flux(u):
    # Kanno, Harada & Hanawa (2013), https://arxiv.org/abs/1303.6805
    # Eddington tensor in the direction of H, including its isotropic limit.
    e, *h = u
    norm = math.hypot(*h)
    f2 = (norm/e)**2 if e else 0.
    chi = (3 + 4*f2) / (5 + 2*math.sqrt(4 - 3*f2))
    iso = .5*e*(1 - chi)
    coef = (e - 3*iso)/norm**2 if norm else 0.
    return [[h[d]] + [iso*(d == j) + coef*h[d]*h[j] for j in range(3)] for d in range(3)]


def backward_y(u):
    # Outgoing lower hemisphere at the crossing inlet (Kanno et al., Eqs. 24-29).
    e, *h = u
    if not e:
        return (0.,)*4
    k = 3 / (2*e + math.sqrt(max(0., 4*e*e - 3*sum(v*v for v in h))))
    x, y, z = (v*k for v in h)
    q = math.sqrt(max(y*y, 1-x*x-z*z))
    if not q:
        return (0.,)*4
    w = e*(1 - y/q)**3 / (4*(3 + x*x + y*y + z*z))
    flux = w*(3*q + y)
    return flux, x*flux, -2*w*q*q, z*flux


class Reference:
    def __init__(self, case, one, width, mixed, ratio, end):
        base, rank = CASES[case]
        self.m1 = rank == 1
        self.one = one
        self.cross = base == CROSS
        self.single = base == SINGLE
        self.ratio = ratio
        self.end = end
        self.labels = LABELS[:(rank+1)**2]
        m = (3*width + 2)//5
        self.shape = (width, 4*width, width) if self.cross else (width, m, m)
        lengths = (1., 4., 1.) if self.cross else (1., .6, .6)
        self.h = tuple(a/b for a, b in zip(lengths, self.shape))
        self.volume = math.prod(self.h)
        self.origin = (0., 0., 0.) if self.cross else (-.5, -.3, -.3)
        angle = math.radians(45 if self.cross else 0 if self.single else 14)
        self.c, self.s = math.cos(angle), math.sin(angle)
        second = (-self.c, self.s, 0.) if self.cross else (self.c, -self.s, 0.)
        self.rays = ((self.c, self.s, 0.), second)
        self.basis = [[math.prod(ray["xyz".index(k)] for k in label[1:])
                       for label in self.labels] for ray in self.rays]
        self.states = self.basis if self.m1 else ((1., 0.), (0., 1.))
        self.zero = (0.,)*len(self.states[0])
        self.budget = dict.fromkeys(SIDES + LOSSES, 0.)
        self.cloud_loss = 0.
        self.fine = set()
        if mixed:
            # Refine the inlet tiles or the central column through the absorber.
            b = 4 if width == 20 else 2
            if self.cross:
                tags = [(width//4, 0, width//2)]
                if not one:
                    tags.append((3*width//4, 0, width//2))
            else:
                tags = [(i, m//2, m//2) for i in range(0, width, b)]
            for tag in tags:
                self.fine.update(itertools.product(*(range(q//b*b, q//b*b+b) for q in tag)))
        self.dt = .8 / sum(1/h for h in self.h) / (2 if mixed else 1)
        self.inflow = {}
        self.illuminate()

    def boundary(self, axis, high):
        # Keys use the local resolution, followed by global cell indices.
        for pos in itertools.product(*(range(n) if d != axis else [high*(n-1)]
                                       for d, n in enumerate(self.shape))):
            r = 2 if pos in self.fine else 1
            for sub in itertools.product(*(range(r) if d != axis else [high*(r-1)]
                                           for d in range(3))):
                yield (r,) + tuple(r*i + j for i, j in zip(pos, sub))

    def illuminate(self):
        def add(key, d, high, ray, rate):
            if rate:
                weight = rate*key[0]/self.h[d]
                accumulate(self.inflow.setdefault(key, list(self.zero)), weight, self.states[ray])
                self.budget[SIDES[2*d+high]] += weight*self.volume/key[0]**3

        if self.cross:
            def overlap(i, size, center):
                return max(0., min(i+1, size*(center+.05)) - max(i, size*(center-.05)))

            for key in self.boundary(1, 0):
                r, i, _, k = key
                n = r*self.shape[0]
                window = self.s*overlap(k, n, .5)
                add(key, 1, 0, 0, window*overlap(i, n, .25))
                if not self.one:
                    add(key, 1, 0, 1, window*overlap(i, n, .75))
            power = self.s*.01*(1 if self.one else 2)
        else:
            for key in self.boundary(0, 0):
                add(key, 0, 0, 0, self.c)
                if not self.single:
                    add(key, 0, 0, 1, self.c)
            if not self.single:
                for high in (0, 1):
                    for key in self.boundary(1, high):
                        add(key, 1, high, high, self.s)
            power = .36 if self.single else .72*self.c + 1.2*self.s
        close(sum(self.budget.values()), power, "incident power")
        for side in SIDES:
            self.budget[side] *= self.end*self.ratio

    def neighbors(self, key, d, sign):
        r, *pos = key
        pos[d] += sign
        size = self.shape[d]*r
        if not 0 <= pos[d] < size:
            if d == 2 or (self.cross and d == 0):
                pos[d] %= size
            else:
                return
        parent = tuple(i//r for i in pos)
        if parent not in self.fine:
            yield (1,) + parent
        elif r == 2:
            yield (2, *pos)
        else:
            for shift in itertools.product(*([int(sign < 0)] if j == d else range(2)
                                             for j in range(3))):
                yield (2,) + tuple(2*i+k for i, k in zip(pos, shift))

    def energy(self, u):
        return u[0] if self.m1 else sum(u)

    def flux(self, u):
        if self.m1:
            return m1_flux(u)
        return [[a*ray[d] for a, ray in zip(u, self.rays)] for d in range(3)]

    def escape(self, u, f, d, sign):
        if self.cross:
            if sign == 1:
                return f
            return backward_y(u) if self.m1 else self.zero
        if d == 0:
            return f if sign == 1 else self.zero
        if self.single:
            return self.zero
        if self.m1:
            rate = max(0., min(self.s, .5*(self.s + sign*u[2]/u[0])))
            return [rate*x for x in u]
        return (self.s*u[0], 0.) if sign == 1 else (0., self.s*u[1])

    def opacity(self, key):
        r, *pos = key
        x, y, z = (a + (i+.5)*dx/r for a, i, dx in zip(self.origin, pos, self.h))
        radius = (x/.1)**2 + (y/.06)**2 + (z/.06)**2
        return (1 + 9/(1 + math.exp(10*(radius - 1))))**5.5

    def advance(self, old, dt):
        # Rosdahl et al. (2013), https://arxiv.org/pdf/1304.7126#page=8.
        # Visit each non-vacuum GLF face once. A fine face covers one
        # quarter of its coarse neighbor. Vacuum pairs contribute zero.
        new = {cell: list(u) for cell, u in old.items()}
        flux = {cell: self.flux(u) for cell, u in old.items()}
        for cell, inlet in self.inflow.items():
            accumulate(new.setdefault(cell, list(self.zero)), dt, inlet)
        for cell, u in old.items():
            r = cell[0]
            for d, h in enumerate(self.h):
                f = flux[cell][d]
                for sign in (-1, 1):
                    if (d == 1 or (d == 0 and not self.cross)) and (
                            cell[d+1] == (r*self.shape[d]-1 if sign > 0 else 0)):
                        out = self.escape(u, f, d, sign)
                        accumulate(new[cell], -r*dt/h, out)
                        side = SIDES[2*d + (sign > 0)]
                        self.budget[side] -= self.ratio*dt*self.volume/(h*r*r)*self.energy(out)
                        continue
                    for other in self.neighbors(cell, d, sign):
                        if other in old and other < cell:
                            continue
                        v = old.get(other, self.zero)
                        g = flux[other][d] if other in old else self.zero
                        net = [.5*(a-b + sign*(fa+fb)) for a, b, fa, fb in zip(u, v, f, g)]
                        s = other[0]
                        weight = dt/(h*max(r, s)**2)
                        accumulate(new[cell], -weight*r**3, net)
                        if other not in new:
                            new[other] = list(self.zero)
                        accumulate(new[other], weight*s**3, net)
        result = {}
        for cell, u in new.items():
            if not any(u):
                continue
            if not self.cross:
                opacity = self.opacity(cell)
                tau = dt*opacity
                u = [x/(1 + tau) for x in u]
                loss = self.ratio*self.volume/cell[0]**3*tau*self.energy(u)
                self.budget["absorbed_integral"] += loss
                if opacity > 100:
                    self.cloud_loss += loss
            result[cell] = u
        return result

    def restrict(self, state):
        base = {}
        for (r, i, j, k), u in state.items():
            parent = (i//r, j//r, k//r)
            accumulate(base.setdefault(parent, list(self.zero)), 1/r**3, u)
        return base

    def solve(self):
        self.frames = [(0., {})]
        old, t = {}, 0.
        while t < self.end:
            dt = min(self.end-t, self.dt)
            old = self.advance(old, dt)
            t += dt
            base = self.restrict(old)
            self.frames.append((t*self.ratio, {p: self.energy(u) for p, u in base.items() if self.center(p)}))
        # At W10 the nearest uniform centers miss the dense core completely.
        if self.fine and self.end >= .30 and not self.cross:
            check(self.cloud_loss > 0, "no absorption in the dense cloud")
        self.final = base
        self.steps = len(self.frames)-1
        self.integral = self.volume*math.fsum(map(self.energy, base.values()))
        close(self.integral*self.ratio,
              math.fsum(self.budget[s] for s in SIDES) - self.budget["absorbed_integral"],
              "independent energy balance")
        return self

    def center(self, p):
        return any(i == n//2 for i, n in zip(p, self.shape))

    def fields(self, p):
        if p not in self.final:
            return (0.,)*len(self.labels)
        u = self.final[p]
        if self.m1:
            return u
        return [u[0]*a + u[1]*b for a, b in zip(*self.basis)]

    def positions(self):
        nx, ny, nz = self.shape
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    yield i, j, k


def table(path, labels, positions):
    with path.open(newline="") as stream:
        rows = csv.reader(stream)
        check(next(rows, None) == labels, f"{path}: column labels")
        for p in positions:
            row = next(rows, [])
            check(len(row) == len(labels), (path, p, row))
            yield p, row
        check(next(rows, None) is None, f"{path}: extra records")


def profile(path, ref, report):
    nx, ny, nz = ref.shape
    labels = ["x", "y", "z"] + ref.labels
    total = peak = jump = err = 0.
    plane = [0.]*(nx*ny)
    for p, row in table(path, labels, ref.positions()):
        values = list(map(float, row))
        check(all(map(math.isfinite, values)), (path, p, row))
        for v, a, i, h in zip(values, ref.origin, p, ref.h):
            close(v, a + (i+.5)*h, "cell center")
        e, x, y, z = values[3:7]
        check(e >= 0 and math.hypot(x, y, z) <= (1 + 1.e-10)*e, (path, p, row))
        expect = ref.fields(p)
        for v, target, label in zip(values[3:], expect, ref.labels):
            error = abs(v-target)
            if error > 3e-15 + 2e-12*expect[0]:
                raise RuntimeError(f"{path} {p} {label}: {v} != {target}, E={expect[0]}")
            err = max(err, error)
        a = p[0] + nx*p[1]
        if p[2]:
            jump = max(jump, abs(e-plane[a]))
        plane[a] = e
        peak = max(peak, abs(z))
        total += e
    energy = total*ref.volume
    close(energy, ref.integral, "integrated energy")
    # Native console diagnostics use 10 and 9 significant digits.
    for key, value, digits in [("radiation_integral", energy, 10), ("max_abs_Hz", peak, 9),
                               ("max_z_energy_jump", jump, 9)]:
        check(math.isclose(float(report[key]), value, rel_tol=5*10.**(-digits), abs_tol=3e-15),
              (key, report[key], value))
    if ref.cross or ref.end >= .30:
        check(jump > 0, f"{path}: no depth dependence")
    return energy, err


def inspect_files(folder, name, ref, report, reference_files):
    paths = {p.name: p for p in folder.iterdir()}
    expected = {name + ".csv"} | {f"{name}.{s}.slices.csv" for s in range(ref.steps+1)}
    check(paths.keys() == expected, (folder, paths.keys() ^ expected))
    if reference_files is not None:
        for filename, path in paths.items():
            check(filecmp.cmp(path, reference_files/filename, shallow=False),
                  f"{filename}: differing bytes at {folder}")
        return None
    energy, error = profile(paths[name + ".csv"], ref, report)
    for s, (time, plane) in enumerate(ref.frames):
        path = paths[f"{name}.{s}.slices.csv"]
        positions = filter(ref.center, ref.positions())
        for p, row in table(path, ["time", "i", "j", "k", "E"], positions):
            close(float(row[0]), time, "slice clock")
            check(tuple(map(int, row[1:4])) == p, (path, p, row))
            close(float(row[4]), plane.get(p, 0.), (path, p))
    return energy, error


def ownership(ref, sites):
    # Reconstruct the level-separated Morton cuts in base coordinates.
    # Every child group belongs to a single owner. No need to build a
    # refined volume or copy the solver's face plan.
    shape = ref.shape
    patch = shape[0] == 20
    b = 4 if patch else 2
    axis = int(ref.cross)
    boxes = [[], []]
    for lo in itertools.product(*(range(0, n, b) for n in shape)):
        fine = lo in ref.fine
        length = [b]*3
        if patch:
            pos = list(lo)
            pos[axis] -= b
            if pos[axis] >= 0 and (tuple(pos) in ref.fine) == fine:
                continue
            pos[axis] += 2*b
            while pos[axis] < shape[axis] and (tuple(pos) in ref.fine) == fine:
                length[axis] += b
                pos[axis] += b
        extent = [n//2 if fine and not (patch and d == axis) else n
                  for d, n in enumerate(length)]
        for corner in itertools.product(*(range(a, a+n, k) for a, n, k in zip(lo, length, extent))):
            key = 0
            for d in range(3):
                x = ((2*corner[d]+extent[d]) << 15)//max(shape)
                for i in range(16):
                    key |= ((x >> i) & 1) << (3*i+d)
            boxes[fine].append((key, math.prod(extent), corner, extent))

    def index(p):
        return (p[2]*shape[1]+p[1])*shape[0]+p[0]

    owner = bytearray([255])*math.prod(shape)
    for group in boxes:
        check(len(group) >= sites, "expected level-separated cuts")
        group.sort()
        remaining = sum(item[1] for item in group)
        start = 0
        for rank in range(sites):
            target = 2*remaining//(sites-rank)
            weight = 0
            while start < len(group) - (sites-rank-1):
                _, count, corner, extent = group[start]
                if weight and 2*weight+count > target:
                    break
                for p in itertools.product(*(range(a, a+n) for a, n in zip(corner, extent))):
                    owner[index(p)] = rank
                weight += count
                start += 1
            remaining -= weight
        check(remaining == 0, "incomplete partition")
    check(255 not in owner, "unowned base cell")

    faces = mixed = rows = plane = 0
    traffic, senders = {}, set()
    for p in ref.positions():
        i = index(p)
        rank = owner[i]
        if rank:
            rows += 1
            if ref.center(p):
                plane += 1
                senders.add(rank)
        fine = p in ref.fine
        for d in range(3):
            q = list(p)
            q[d] += 1
            if q[d] == shape[d]:
                if d == 1 or (d == 0 and not ref.cross):
                    continue
                q[d] = 0
            j = index(q)
            peer = owner[j]
            if peer == rank:
                continue
            other = tuple(q) in ref.fine
            faces += 4 if fine or other else 1
            mixed += 4*(fine != other)
            # One copy of a donor per destination, even at edges/corners.
            for src, dest, cell, split, side in ((rank, peer, i, fine, 1), (peer, rank, j, other, 0)):
                cells = traffic.setdefault((src, dest), set())
                if split:
                    cells.update(8*cell+c for c in range(8) if (c >> d) & 1 == side)
                else:
                    cells.add(8*cell)
    return faces, mixed, sum(map(len, traffic.values())), len(traffic), rows, plane, len(senders)


def read_fields(log, prefix):
    matches = [line for line in log.splitlines() if line.startswith(prefix)]
    check(len(matches) == 1, f"missing or duplicate {prefix} in\n{log}")
    return dict(word.split("=", 1) for word in matches[0].split() if "=" in word)


def traffic(work, ref, sites, silent):
    check(work["backend"] == "cpu", work)
    t = {key: int(v) for key, v in work.items() if key != "backend"}
    fine = len(ref.fine)
    check(t["sites"] == sites and t["steps"] == ref.steps and t["corrected"] == 0, work)
    check(t["cells"] == math.prod(ref.shape)+7*fine and t["fine_cells"] == 8*fine, work)
    if sites == 1:
        check(all(t[key] == 0 for key in ("remote_faces", "remote_mixed", "active_mixed",
              "halo_bytes", "halo_packets", "report_bytes", "report_packets")), work)
        return t
    faces, mixed, donors, peers, rows, plane, senders = ref.counts[sites]
    check(t["remote_faces"] == faces and t["remote_mixed"] == mixed > 0 and
          0 < t["active_mixed"] <= mixed*ref.steps, work)
    # Only the nonzero monomials of the two planar rays travel. M1
    # exchanges all three flux components, including Hz.
    fields = 4 if ref.m1 else sum('z' not in label for label in ref.labels)
    frames = 0 if silent else ref.steps
    sent = (2 if ref.m1 else 1) if silent else fields
    expected = dict(halo_bytes=8*fields*donors*ref.steps, halo_packets=peers*ref.steps,
                    report_bytes=8*(11*(sites-1) + sent*rows + plane*frames),
                    report_packets=sites-1 + senders*frames)
    check(all(t[k] == value for k, value in expected.items()), (work, expected))
    return t


def run(args, root, name, ref, layout, sites, files=None, silent=False):
    mode = "mixed" if ref.fine else "uniform" if layout else "native"
    folder = root / f"{layout or 'base'}_{mode}_{sites}{'_silent' if silent else ''}"
    folder.mkdir(parents=True)
    launch = {1: args.one, 2: args.launcher, 3: args.three}[sites]
    problem = name
    if sites == 2:
        problem = name.replace("_", "-")
    if sites == 3:
        base, rank = CASES[name]
        problem = base + ("_3d" if rank == 1 else f"_m{rank}_3d")
        if silent:
            problem = problem.replace("_", "-")
    command = shlex.split(launch) + [
        str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
        f"--run.problem={problem}", f"--run.finalTime={ref.end*ref.ratio}",
        f"--grid.cellsPerAxis={ref.shape[0]}", "--grid.order=1",
        f"--radiation.clightRsla={ref.ratio}", "--output.interval=1",
        f"--output.enabled={str(not silent).lower()}"]
    if ref.one:
        command.append("--run.mode=one_beam")
    if layout:
        command += [f"--amr.layout={layout}", "--amr.levels=1", "--amr.ratio=2",
                    "--amr.partition=level", "--amr.regridInterval=0", "--amr.subcycle=false",
                    f"--amr.threshold={.5 if ref.fine else 2}"]
        if layout == "octree":
            command.append("--amr.blockSize=2")
    if sites > 1:
        command += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1",
                    "--amr.distributed=true"]
    print("RUN", folder, shlex.join(command), flush=True)
    proc = subprocess.run(command, cwd=folder, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          env=dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1"),
                          timeout=180)
    folder.with_suffix(".log").write_text(proc.stdout)
    check(proc.returncode == 0, f"{folder} exit {proc.returncode}\n{proc.stdout}")
    report = read_fields(proc.stdout, "nx=")
    check(tuple(int(report[k]) for k in ("nx", "ny", "nz")) == ref.shape and
          int(report["steps"]) == ref.steps and float(report["c_over_chat"]) == ref.ratio,
          (report, ref.shape, ref.steps))
    check(0 <= float(report["energy_residual"]) < 1.e-12, report)
    if silent:
        check(not any(folder.iterdir()), f"unexpected files in {folder}")
    else:
        result = inspect_files(folder, name, ref, report, files)
        if result:
            energy, error = result
            print("PROFILE", folder.name, "integral", energy, "max_abs_error", error, flush=True)
    work = {}
    if layout:
        work = traffic(read_fields(proc.stdout, "volume_m" + name[-1] + " "), ref, sites, silent)
        ledger = read_fields(proc.stdout, "initial_integral=")
        check(float(ledger["initial_integral"]) == 0., ledger)
        for key, value in ref.budget.items():
            close(float(ledger[key]), value, (folder, key))
        net = math.fsum(float(ledger[k]) for k in SIDES) - math.fsum(float(ledger[k]) for k in LOSSES)
        close(net, ref.integral*ref.ratio, (folder, "signed balance"))
        if not silent and files is None:
            close(net, energy*ref.ratio, (folder, "CSV balance"))
        print("LEDGER", folder.name, ledger, work, "reference_cloud_loss", ref.cloud_loss, flush=True)
    return folder, {k: report[k] for k in ("radiation_integral", "max_abs_Hz",
                                           "max_z_energy_jump")}, work


def exercise(args, root, name, one):
    root = root / (name + ("_one_beam" if one else ""))
    base = Reference(name, one, 10, False, args.rsla, args.end).solve()
    run(args, root, name, base, None, 1)
    run(args, root, name, base, "octree", 1)
    for layout in ([args.layout] if args.layout else ["octree", "patch"]):
        width = args.width if layout == "octree" else 20
        ref = Reference(name, one, width, True, args.rsla, args.end).solve()
        ref.counts = {n: ownership(ref, n) for n in (2, 3)}
        folder, console, _ = run(args, root, name, ref, layout, 1)
        for sites in (2, 3):
            _, info, work = run(args, root, name, ref, layout, sites, folder)
            check(info == console, (name, sites, info, console))
        _, quiet, stats = run(args, root, name, ref, layout, 3, silent=True)
        check(quiet == console, (name, "silent", quiet, console))
        for key in ("remote_faces", "remote_mixed", "active_mixed", "halo_bytes", "halo_packets"):
            check(work[key] == stats[key], (name, key, work, stats))
        check(stats["report_bytes"] < work["report_bytes"], (stats, work))
        print("PASS", root.name, layout, ref.shape, "HPX 1/2/3 exact fields and slices, silent",
              ref.steps, "steps", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--three", required=True, help="three-locality HPX launcher")
    parser.add_argument("--case", action="append", choices=CASES)
    parser.add_argument("--layout", choices=("octree", "patch"))
    parser.add_argument("--width", type=int, choices=(10, 14), default=10, help="mixed octree width")
    parser.add_argument("--end", type=float, default=.04, help="reduced elapsed time")
    parser.add_argument("--rsla", type=float, default=1.)
    parser.add_argument("--artifacts", type=Path, help="retain logs and profiles in this directory")
    args = parser.parse_args()
    check(math.isfinite(args.rsla) and args.rsla >= 1 and 0 < args.end <= 1.2,
          "expected a finite light speed ratio >= 1 and a reduced time in (0, 1.2]")
    with tempfile.TemporaryDirectory(prefix="volume_optics_") as tmp:
        root = args.artifacts.resolve() if args.artifacts else Path(tmp)
        for name in args.case or CASES:
            exercise(args, root, name, False)
            if CASES[name][0] == CROSS:
                exercise(args, root, name, True)


if __name__ == "__main__":
    main()
