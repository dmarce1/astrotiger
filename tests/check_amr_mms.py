"""Independent FV checks for periodic three-dimensional manufactured solutions.

Use the prescribed spectrum, physical flux derivatives and solved-state
exchange residual. Only the CLI and its ordinary outputs cross the test
boundary. See Salari & Knupp, SAND2000-1444, https://www.osti.gov/biblio/759450.
"""

import argparse
import cmath
import csv
import filecmp
from functools import lru_cache
from itertools import product
import math
import operator
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


GAMMA = 5/3
FIELDS = "mx my mz rho Eg Fx Fy Fz Er".split()
HYDRO, RADIATION, COUPLED = "mms_hydro", "mms_radiation", "mms_coupled"
CASES = {HYDRO: range(5), RADIATION: range(5, 9), COUPLED: range(9)}
MEAN = (1., .20, -.15, .10, 1., .14, -.10, .08, 1.)
AMPLITUDE = (.10, .06, .06, .06, .06, .065, .065, .065, .10)
END = .04
SHORT = .001


def check(ok, reason):
    if not ok:
        raise RuntimeError(str(reason))


def close(a, b, label, tol=3.e-12):
    check(math.isclose(a, b, rel_tol=tol, abs_tol=tol*1.e-3), (label, a, b))


def dot(x, y):
    return sum(map(operator.mul, x, y))


def noise():
    # Reproduce std::mt19937_64(519), including the upper 53-bit mapping.
    mask = (1 << 64)-1
    mt = [519]
    for i in range(1, 312):
        x = mt[-1]
        mt.append((6364136223846793005*(x ^ (x >> 62))+i) & mask)
    while True:
        for i in range(312):
            x = (mt[i] & 0xffffffff80000000) | (mt[(i+1) % 312] & 0x7fffffff)
            y = mt[(i+156) % 312] ^ (x >> 1) ^ ((x & 1)*0xb5026f5aa96619e9)
            mt[i] = y
            y ^= (y >> 29) & 0x5555555555555555
            y ^= (y << 17) & 0x71d67fffeda60000
            y ^= (y << 37) & 0xfff7eee000000000
            y ^= y >> 43
            yield (y >> 11)*2.**-52-1.


def spectrum():
    # Direct 4D DFT, selecting one representative per conjugate pair.
    rng = noise()
    modes = {}
    for k in product((-1, 0, 1), repeat=4):
        r2 = dot(k, k)
        if r2 in (1, 2) and next(i for i in reversed(k) if i) > 0:
            modes[k] = .5*(1+math.cos(math.pi*math.sqrt(r2/3)))
    check(len(modes) == 16, "incorrect Fourier support")
    fields = []
    for amplitude in AMPLITUDE:
        samples = [(x, next(rng)) for x in product(range(3), repeat=4)]
        coeff = [w*sum(f*cmath.exp(-1j*math.tau*dot(k, x)/3) for x, f in samples)
                 for k, w in modes.items()]
        scale = amplitude/sum(map(abs, coeff))
        fields.append([scale*z for z in coeff])
    return [(k, [(z.real, -z.imag) for z in column])
            for k, column in zip(modes, zip(*fields))]


WAVES = spectrum()


def exact(point, trig=math):
    u = list(MEAN)
    for k, wave in WAVES:
        theta = math.tau*dot(k, point)
        c, s = trig.cos(theta), trig.sin(theta)
        for j, (a, b) in enumerate(wave):
            u[j] += a*c+b*s
    rho, v = u[0], u[1:4]
    return [rho*x for x in v] + [rho, u[4]+.5*rho*dot(v, v)] + u[5:]


def gas(u):
    v = [m/u[3] for m in u[:3]]
    return v, (GAMMA-1)*(u[4]-.5*dot(u[:3], v))


def radiation(u, trig=math):
    e = u[8]
    p = (trig.sqrt(4*e*e-3*dot(u[5:8], u[5:8]))-e)/3
    return [f/(p+e) for f in u[5:8]], p


def physical(u, d, trig=math):
    v, p = gas(u)
    beta, pr = radiation(u, trig)
    f = [x*v[d] for x in u[:4]] + [(u[4]+p)*v[d]]
    f += [x*beta[d] for x in u[5:8]] + [u[5+d]]
    f[d] += p
    f[5+d] += pr
    return f


def exchange(u, ratio):
    # Evaluate the mixed-frame four-force from physical moments, with the
    # radiation increment divided by c/chat. kappa=.2, chi=.4, emission=1.
    v, p = gas(u)
    flux, energy = u[5:8], u[8]
    h = energy+radiation(u)[1]
    v2, vf = dot(v, v), dot(v, flux)
    gamma = 1+.5*v2
    drag = [f-h*x for x, f in zip(v, flux)]
    radiation_work = (1+v2)*(1-vf/h)*dot(drag, v)
    black = (p/((GAMMA-1)*u[3]))**4
    power = .2*gamma*(energy-black-vf+radiation_work)
    force = [x*power+.4*gamma*(1-vf/h)*y for x, y in zip(v, drag)]
    return force+[0., power]+[-x/ratio for x in force]+[-power/ratio]


@lru_cache(maxsize=2048)
def forcing(point, case, ratio):
    # Differentiate the *fluxes*, not the primitive material residual
    # formulas. Martins, Sturdza & Alonso (2003), doi:10.1145/838250.838251.
    h = 1.e-24
    result = [0.]*9
    for d in range(4):
        txyz = [0., *point]
        txyz[d] += 1j*h
        u = exact(txyz, cmath)
        flux = physical(u, d-1, cmath) if d else u
        for j in CASES[case]:
            result[j] += flux[j].imag/h/(ratio if j >= 5 and d else 1.)
    if case == COUPLED:
        source = exchange(exact((0., *point)), ratio)
        result = [a-b for a, b in zip(result, source)]
    return result


# FV1 is a constant on each leaf. Integrate the squared error by separating
# Q[(a-u)^2] into a², a times Q[u], and Q[u²]. The original profile has no
# spatial frequencies above 1 per axis. Conserved fields (including rho*v²)
# have degree <=3 and their squares <=6. Hence periodic interpolation on
# 7³ and 13³ samples respectively is exact before quadrature. See NIST
# DLMF §§1.8, 3.5(v). This avoids a 125-point array for every leaf.
NODES = (0., -.5384693101056831, .5384693101056831, -.906179845938664, .906179845938664)
WEIGHTS = (128/225, .4786286704993665, .4786286704993665,
           .2369268850561891, .2369268850561891)
OFFSET = (MEAN[1], MEAN[2], MEAN[3], 1., 1.04, *MEAN[5:])


@lru_cache(maxsize=512)
def rule(m, n, i):
    # Apply the five Gauss weights to the periodic cardinal functions.
    points = [(i+.5+.5*x)/n for x in NODES]
    return [sum(w*(1+2*sum(math.cos(math.tau*k*(x-j/m)) for k in range(1, m//2+1)))
                for w, x in zip(WEIGHTS, points))/(2*m) for j in range(m)]


def contract(weights, rows):
    return [dot(weights, col) for col in zip(*rows)]


class Measure:
    def __init__(self, case, time, n, mixed):
        self.fields = CASES[case]
        self.shift = [OFFSET[f] for f in self.fields]
        self.cross = [0.]*len(self.fields)

        def samples(m, squared):
            for i, j, k in product(range(m), repeat=3):
                state = exact((time, i/m, j/m, k/m))
                v = [state[f]-OFFSET[f] for f in self.fields]
                yield [x*x for x in v]+[state[f]**2 for f in self.fields] if squared else v

        values = list(samples(13, True))
        # Whole-domain rule minus the coarse low octant plus its replacement.
        def cube(width, count):
            row = [sum(line)/width for line in zip(*(rule(13, width, i) for i in range(count)))]
            return contract([x*y*z for x, y, z in product(row, repeat=3)], values)

        integrals = cube(n, n)
        if mixed:
            integrals = [a+b-c for a, b, c in zip(integrals, cube(2*n, n), cube(n, n//2))]
        self.variance = integrals[:len(self.fields)]
        self.reference = integrals[len(self.fields):]
        self.data = list(samples(7, False))
        self.last = self.column = None

    def include(self, width, i, j, k, state):
        # Contract x,y once per z column of the current block.
        if self.last != (width, i, j):
            self.last = width, i, j
            weights = [x*y for x, y in product(rule(7, width, i), rule(7, width, j))]
            self.column = list(zip(*(contract(weights, self.data[z::7]) for z in range(7))))
        row = rule(7, width, k)
        for index, (f, col) in enumerate(zip(self.fields, self.column)):
            a = state[f]-self.shift[index]
            self.cross[index] += a*(a-2*dot(row, col))/width**3

    def finish(self):
        squares = [a+b for a, b in zip(self.variance, self.cross)]
        check(min(squares) > 0 and min(self.reference) > 0, (squares, self.reference))
        return (math.sqrt(sum(squares)/sum(self.reference)),
                {FIELDS[f]: math.sqrt(a/b) for f, a, b in zip(self.fields, squares, self.reference)})


def bounds(beta, axis):
    b2 = dot(beta, beta)
    v = beta[axis]
    delta = math.sqrt((1-b2)*(3-b2-2*v*v))
    return (2*v-delta)/(3-b2), (2*v+delta)/(3-b2)


def interface(left, right, d, ratio):
    # Roe-bounded HLLC and the optically thin HLL flux. The largest
    # optical depth here is 0.4/8, below the diffusion correction.
    v, p = gas(left)
    w, q = gas(right)
    r, s = left[3], right[3]
    a = math.sqrt(r)/(math.sqrt(r)+math.sqrt(s))
    vel = [a*x+(1-a)*y for x, y in zip(v, w)]
    h = a*(left[4]+p)/r+(1-a)*(right[4]+q)/s
    sound = math.sqrt((GAMMA-1)*(h-.5*dot(vel, vel)))
    low = min(v[d]-math.sqrt(GAMMA*p/r), vel[d]-sound)
    high = max(w[d]+math.sqrt(GAMMA*q/s), vel[d]+sound)
    l, u = r*(low-v[d]), s*(high-w[d])
    contact = (q-p+l*v[d]-u*w[d])/(l-u)
    pressure = p+l*(contact-v[d])
    check(low < contact < high and pressure > 0, "unexpected MMS shock")
    state, speed, vn, pr = ((left, low, v[d], p) if contact >= 0 else (right, high, w[d], q))
    factor = (speed-vn)/(speed-contact)
    star = [x*factor for x in state[:4]]
    star[d] = contact*star[3]
    star.append(((speed-vn)*state[4]-pr*vn+pressure*contact)/(speed-contact))
    fl, fr = physical(left, d), physical(right, d)
    f = [a+speed*(x-b) for a, x, b in zip(fl if contact >= 0 else fr, star, state)]
    speeds = [bounds(radiation(x)[0], d) for x in (left, right)]
    lo, hi = min(x for x, _ in speeds), max(y for _, y in speeds)
    check(lo < 0 < hi, "unexpected M1 fan")
    f.extend((hi*fl[j]-lo*fr[j]+hi*lo*(right[j]-left[j]))/((hi-lo)*ratio)
             for j in range(5, 9))
    return f


def neighbors(n, key, axis, sign):
    # Resolve a face by stepping into the next integer cell in a periodic
    # lattice. At a mixed face visit all four subfaces or the single parent.
    level, *q = key
    width = n << level
    q[axis] = (q[axis]+sign) % width
    if (max(q) < width//2) == bool(level):
        yield (level, *q), 1.
    elif level:
        yield (0, *(x//2 for x in q)), 1.
    else:
        for child in product(*(((int(sign < 0),) if d == axis else (0, 1)) for d in range(3))):
            yield (1, *(2*x+c for x, c in zip(q, child))), .25


@lru_cache(maxsize=2048)
def initial(n, key):
    level, *p = key
    return exact((0., *((x+.5)/(n << level) for x in p)))


def first_step(case, n, key, final, ratio):
    level, *p = key
    width = n << level
    state = initial(n, key)
    increment = [0.]*9
    for d, sign in product(range(3), (-1, 1)):
        for neighbor, weight in neighbors(n, key, d, sign):
            other = initial(n, neighbor)
            l, r = (state, other) if sign > 0 else (other, state)
            flux = interface(l, r, d, ratio)
            for f in CASES[case]:
                increment[f] -= sign*weight*width*flux[f]
    for c in product((0, 1), repeat=3):
        pos = tuple((x+b)/width for x, b in zip(p, c))
        source = forcing(pos, case, ratio)
        for f in CASES[case]:
            increment[f] += source[f]/8
    # A wrong equilibrium or a reversed four-force can conserve the
    # combined energy. Check the implicit equation separately in each field.
    rate = exchange(final, ratio) if case == COUPLED else [0.]*9
    error = max(abs(final[f]-state[f]-SHORT*(increment[f]+rate[f])) for f in CASES[case])
    check(error < (2.e-9 if case == COUPLED else 5.e-13), (case, key, error))
    if case == COUPLED:
        for g, r in zip((0, 1, 2, 4), range(5, 9)):
            delta = [final[j]-state[j]-SHORT*increment[j] for j in (g, r)]
            check(abs(delta[0]+ratio*delta[1]) < 5.e-13, (case, key, g, delta))
    return error


def mesh(n, layout, mixed):
    b = 2 if layout == "octree" else 4
    for z, y in product(range(0, n, b), repeat=2):
        x = 0
        while x < n:
            split = mixed and y < n//2 and z < n//2
            if layout == "octree":
                end = x+b
            else:
                end = n//2 if split and x < n//2 else n
            if split and x < n//2:
                length = b if layout == "octree" else 2*(end-x)
                for dz, dy, i in product((0, b), (0, b), range(2*x, 2*end, length)):
                    yield 1, (i, 2*y+dy, 2*z+dz), (length, b, b)
            else:
                yield 0, (x, y, z), (end-x, b, b)
            x = end


def leaves(box):
    level, start, shape = box
    for p in product(*(range(i, i+k) for i, k in zip(start, shape))):
        yield (level, *p)


def morton(box):
    level, start, shape = box
    center = [(2*x+k) << (1-level) for x, k in zip(start, shape)]
    return sum(((x >> b) & 1) << (3*b+d) for d, x in enumerate(center) for b in range(8))


def partition(boxes, sites):
    # Single space-filling curve for a synchronous advance. Split on
    # the nearest patch boundary by cumulative leaf count.
    ordered = sorted(boxes, key=morton, reverse=True)
    remaining = sum(math.prod(shape) for _, _, shape in boxes)
    owner = {}
    for rank in range(sites):
        load = 0
        quota = remaining/(sites-rank)
        while len(ordered) > sites-rank-1:
            weight = math.prod(ordered[-1][2])
            if load and load+.5*weight > quota:
                break
            load += weight
            for key in leaves(ordered.pop()):
                owner[key] = rank
        remaining -= load
    check(not ordered and remaining == 0 and set(owner.values()) == set(range(sites)), "ownership")
    return owner


def traffic(n, boxes, sites):
    owner = partition(boxes, sites)
    donors, peers = set(), set()
    faces = periodic = mixed = 0
    for key, local in owner.items():
        for d in range(3):
            for neighbor, _ in neighbors(n, key, d, 1):
                peer = owner[neighbor]
                if local != peer:
                    faces += 1
                    periodic += neighbor[d+1] == 0
                    mixed += neighbor[0] != key[0]
                    donors.update(((local, neighbor), (peer, key)))
                    peers.update(((local, peer), (peer, local)))
    check(periodic > 0 and mixed > 0, (sites, boxes, periodic, mixed))
    return sum(r != 0 for r in owner.values()), len(donors), len(peers), faces, periodic, mixed


def check_work(report, case, n, layout, mixed, boxes, sites, steps, silent):
    cells = n**3*(15 if mixed else 8)//8
    fine = n**3 if mixed else 0
    check(report["layout"] == layout and report["stepping"] == "synchronized", report)
    expected = dict(dimensions=3, patches=len(boxes), cells=cells, fine_cells=fine,
                    finest_level=int(mixed), layout_changes=0,
                    cell_updates=steps*cells, localities=sites, resident_cells=cells)
    counts = traffic(n, boxes, sites) if sites > 1 else (0,)*6
    remote, ghosts, peers, faces, periodic, cuts = counts
    fields = len(CASES[case])
    sent = fields+int(case != RADIATION)
    dest = sites-1
    reply = (60+8*(7+2*fields))*dest + (0 if silent else 8*sent*remote)
    expected.update(ghost_cells=ghosts, remote_cells=remote, remote_updates=steps*remote,
                    remote_faces=faces, remote_periodic=periodic, remote_mixed=cuts,
                    halo_bytes=steps*8*sent*ghosts, halo_buffers=steps*peers,
                    report_bytes=reply, report_buffers=dest,
                    transfer_bytes=reply+14*dest, transfer_buffers=2*dest)
    for key, value in expected.items():
        check(int(report[key]) == value, (key, value, report))
    active = int(report["active_mixed"])
    check(0 < active <= cuts*steps if sites > 1 else active == 0, (active, cuts, steps))


def first_dt(case, n, mixed, boxes):
    # Global maximum in each direction, taken separately for each system.
    gas_max = [0.]*3
    rad_max = [0.]*3
    for box in boxes:
        for key in leaves(box):
            u = initial(n, key)
            if case != RADIATION:
                v, p = gas(u)
                c = math.sqrt(GAMMA*p/u[3])
                for d in range(3):
                    gas_max[d] = max(gas_max[d], abs(v[d])+c)
            if case != HYDRO:
                beta, _ = radiation(u)
                for d in range(3):
                    lo, hi = bounds(beta, d)
                    rad_max[d] = max(rad_max[d], -lo, hi)
    return .8/((n << mixed)*max(sum(gas_max), sum(rad_max)))


def profile(path, case, boxes, n, mixed, end, ratio, reported):
    measure = Measure(case, end, n, mixed)
    header = ["level", "i", "j", "k"]
    if case != RADIATION:
        header += FIELDS[:5]+["tau"]
    if case != HYDRO:
        header += FIELDS[5:]
    worst = 0.
    with path.open(newline="") as stream:
        rows = csv.reader(stream)
        check(next(rows) == header, header)
        for box in boxes:
            for key in leaves(box):
                row = next(rows)
                check(len(row) == len(header) and tuple(map(int, row[:4])) == key, (key, row))
                values = list(map(float, row[4:]))
                check(all(map(math.isfinite, values)), row)
                u = [0.]*9
                if case != RADIATION:
                    u[:5] = values[:5]
                    check(u[3] > 0, row)
                    _, p = gas(u)
                    check(p > 0 and u[4] <= 2, row)
                    close(values[5], (p/(GAMMA-1))**(1/GAMMA), ("tau", key))
                if case != HYDRO:
                    u[5:] = values[-4:]
                    check(math.sqrt(dot(u[5:8], u[5:8])) < u[8], row)
                if end == SHORT:
                    worst = max(worst, first_step(case, n, key, u, ratio))
                measure.include(n << key[0], *key[1:], u)
        check(next(rows, None) is None, "extra CSV row")
    error, fields = measure.finish()
    close(reported, error, (path, "quadrature"), 2.e-10)
    print("NORMS", path.parent.name, error, fields, flush=True)
    if end == SHORT:
        print("FIRST_STEP", path.parent.name, "R", ratio, "max_residual", worst, flush=True)
    return fields


def read_report(stdout, prefix):
    rows = [line for line in stdout.splitlines() if line.startswith(prefix)]
    check(len(rows) == 1, (prefix, stdout))
    return dict(token.split("=", 1) for token in rows[0].split() if "=" in token)


def run(args, root, case, layout=None, n=8, sites=1, mixed=True, short=False,
        silent=False, baseline=None, apex=False):
    end = SHORT if short else END
    ratio = 2 if short and case != HYDRO else 1
    label = "step" if short else "mixed" if mixed else "uniform"
    if apex:
        label += "_apex"
    folder = root / f"{layout or 'native'}_{n}_{label}_{sites}{'_silent' if silent else ''}"
    folder.mkdir(parents=True)
    name = (case, case.replace("_", "-"), "mms")[sites-1]
    command = shlex.split((args.one, args.launcher, args.three)[sites-1])
    command += [str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
                f"--run.problem={name}", f"--run.finalTime={end}", f"--grid.cellsPerAxis={n}",
                "--grid.order=1", f"--radiation.clightRsla={ratio}",
                f"--output.enabled={str(not silent).lower()}"]
    if layout:
        command += [f"--amr.layout={layout}", "--amr.levels=1", "--amr.ratio=2",
                    "--amr.subcycle=false", "--amr.regridInterval=0", "--amr.partition=level",
                    f"--amr.threshold={.5 if mixed else 2}"]
        if layout == "octree":
            command.append("--amr.blockSize=2")
    if sites == 3:
        command.append(f"--run.mode={case[4:]}")
    if sites > 1:
        command += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1",
                    "--amr.distributed=true"]
    print("RUN", folder, shlex.join(command), flush=True)
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")
    if apex:
        env.update(APEX_DISABLE="0", APEX_SCREEN_OUTPUT="1", APEX_SUSPEND="0",
                   APEX_TRACK_CPU_MEMORY="0", APEX_CSV_OUTPUT="0", APEX_ENABLE_CUDA="0")
    proc = subprocess.run(command, cwd=folder, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=180,
                          env=env)
    folder.with_suffix(".log").write_text(proc.stdout)
    check(proc.returncode == 0, (folder, proc.returncode, proc.stdout))
    check(("octoII.action.amrMmsWorker_action.us" in proc.stdout) == apex, (folder, "APEX"))
    report = read_report(proc.stdout, "steps=")
    steps, error = int(report["steps"]), float(report["relative_l2"])
    check(steps > 0 and 0 < error < 1, report)
    if baseline:
        check(steps == baseline[0], (folder, steps, baseline[0]))
        close(error, baseline[1], (folder, "relative_l2"), 5.e-12)
    output = folder/(case+".csv")
    check(set(folder.iterdir()) == ({output} if layout and not silent else set()), folder)
    if not layout:
        check("dt_first" not in report and "amr dimensions=" not in proc.stdout, proc.stdout)
        print("NATIVE", case, steps, error, flush=True)
        return steps, error, None, None
    report.update(read_report(proc.stdout, "amr dimensions="))
    report.update(read_report(proc.stdout, "localities="))
    check(float(report["time"]) == end and int(report["retries"]) == 0, report)
    check(int(report["fine_steps"]) == (steps if mixed else 0), report)
    if mixed:
        check(steps == 1 if short else steps > 1, report)
    boxes = list(mesh(n, layout, mixed))
    if n == 8:
        close(float(report["dt_first"]), min(end, first_dt(case, n, mixed, boxes)), "CFL")
    check_work(report, case, n, layout, mixed, boxes, sites, steps, silent)
    fields = None
    if not silent:
        if baseline and baseline[2]:
            check(filecmp.cmp(output, baseline[2], shallow=False), (output, "differing fields"))
        else:
            fields = profile(output, case, boxes, n, mixed, end, ratio, error)
    print("PASS", folder.name, report, flush=True)
    return steps, error, output, fields


def exercise(args, root, case):
    root = root/case
    if args.apex_only:
        ref = run(args, root, case, "octree", sites=2)
        run(args, root, case, "octree", sites=2, baseline=ref, apex=True)
        print("APEX_VERIFIED", case, flush=True)
        return
    native = run(args, root, case, mixed=False)
    run(args, root, case, "octree", mixed=False, baseline=native)
    serial = {}
    for layout in ("octree", "patch"):
        run(args, root, case, layout, short=True)
        ref = run(args, root, case, layout)
        serial[layout] = ref
        for sites in (2, 3):
            run(args, root, case, layout, sites=sites, baseline=ref)
        run(args, root, case, layout, sites=3, silent=True, baseline=ref)
    check(serial["octree"][0] == serial["patch"][0], "layout-dependent steps")
    for field, err in serial["octree"][3].items():
        close(err, serial["patch"][3][field], ("layout", field), 2.e-10)
    previous = serial["octree"][3]
    for n in (16, 32):
        fields = run(args, root, case, "octree", n=n)[3]
        orders = {f: math.log2(previous[f]/e) for f, e in fields.items()}
        print("ORDER", case, n//2, n, orders, flush=True)
        check(min(orders.values()) > (.65 if n == 16 else .75), (case, n, orders))
        previous = fields
    print("VERIFIED", case, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--three", required=True, help="three-locality HPX launcher")
    parser.add_argument("--apex-only", action="store_true", help="compare APEX off/on at two sites")
    parser.add_argument("--case", action="append", choices=CASES)
    parser.add_argument("--artifacts", type=Path)
    args = parser.parse_args()
    for case in args.case or CASES:
        if args.artifacts:
            exercise(args, args.artifacts, case)
        else:
            with tempfile.TemporaryDirectory() as temp:
                exercise(args, Path(temp), case)


if __name__ == "__main__":
    main()
