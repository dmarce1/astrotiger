"""Independent CGS checks of Cartesian FV dusty shells and radiating blasts.

Compare native and unrefined fields, then exercise real mixed interfaces.
The one-step test uses the invariants of matter/radiation exchange. It does
not share the nonlinear solve or fit initial conditions to the output.
"""

import sys
import argparse
from functools import lru_cache
from itertools import product
import filecmp
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_advected_pulse import AR, C, GAMMA, GAS
from check_amr_radiating_blast import CORE, CV, RADIUS, SHOCK_OPACITY, gas_flux
from check_amr_volume_optics import LABELS, check, m1_flux, read_fields, table

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


CASES = [f"{case}_3d_m{m}" for case in ("dusty_shell", "radiating_blast") for m in (1, 2, 3)]
FACES = [d+s for d in "xyz" for s in ("lo", "hi")]
R0 = 5*pc.PARSEC
POWER = 2.e42
MASS = 5.e5*pc.SOLAR_MASS
RHO_MIN = 1.e-8*3*MASS/(4*math.pi*R0**3)
HEAT_MIN = GAMMA*RHO_MIN*(2.e5)**2/(GAMMA-1)
WIDTH = math.sqrt(2)*.3*R0
SIGMA = .3*R0/math.sqrt(8*math.log(2))


def close(a, b, label, scale=0., tol=3.e-12):
    check(math.isfinite(a) and math.isfinite(b) and abs(a-b) <= tol*max(abs(b), scale),
          (label, a, b, scale))


def dust(r):
    # Skinner & Ostriker (2013), section 4.3.6, smoothed luminosity and
    # Gaussian shell. H is F/c. All samples here are away from the origin.
    s = r/WIDTH
    fraction = math.erf(s) - 2*s*math.exp(-s*s)/math.sqrt(math.pi)
    area = 4*math.pi*r*r
    rho = MASS*math.exp(-.5*((r-R0)/SIGMA)**2)/(area*SIGMA*math.sqrt(2*math.pi))
    return max(RHO_MIN, rho), POWER*fraction/(C*area)


def column():
    # Native midpoint optical column through 4 r0, held at zero outside.
    dr = 4*R0/128
    values = [0.]
    for i in reversed(range(128)):
        rho, h = dust((i+.5)*dr)
        values.append(values[-1]+60*rho*h*dr)
    return values[::-1]


COLUMN = column()


def point(shell, r):
    if shell:
        rho, h = dust(r)
        x = min(128., 32*r/R0)
        i = min(127, int(x))
        e = h/.95 + COLUMN[i] + (x-i)*(COLUMN[i+1]-COLUMN[i])
        return rho, 0., e, h
    # Octo-Tiger hydro_benchmarks.hpp, LTE background before the impulse.
    power = 1.e34/(4*math.pi*C)
    a = max(r, CORE)
    rho = 1.e-6*(CORE/a)**7
    h = power*r/a**3
    k = 3*SHOCK_OPACITY*1.e-6*power/(8*CORE)
    e = max((1+1.e-12)*h, power/RADIUS**2 + k*((CORE/a)**8 - (CORE/RADIUS)**8
                                              + 4*max(0., 1-(r/CORE)**2)))
    return rho, rho*CV*(e/AR)**.25, e, h


@lru_cache(maxsize=512)
def average(shell, n, offsets):
    # A cell's scalar averages depend only on the sorted absolute offsets
    # from the origin. Express the diameter in integer sampling intervals.
    length = 8*R0 if shell else 2*RADIUS
    dx = length/n
    count = math.ceil((64 if shell else 80)/n)
    center = [x*dx/2 for x in offsets]
    distance = math.hypot(*center)
    width = WIDTH if shell else CORE
    power = 1.
    nodes = []
    for x in center:
        power *= ((math.erfc((x-dx/2)/width)-math.erfc((x+dx/2)/width))
                  / (2*dx*math.erf(length/(2*width))))
        nodes.append([x + ((i+.5)/count-.5)*dx for i in range(count)])
    rho = heat = energy = flux = 0.
    for xyz in product(*nodes):
        r = math.hypot(*xyz)
        d, g, e, h = point(shell, r)
        rho += d
        heat += g
        energy += e
        flux += h*sum(x*y for x, y in zip(center, xyz))/(r*distance)
    v = count**3
    rho, energy, flux = rho/v, energy/v, flux/v
    if shell:
        rho = max(RHO_MIN, rho)
        heat = max(HEAT_MIN, rho*GAS/(GAMMA-1)*(energy/AR)**.25)
    else:
        heat = heat/v + 1.e47*power
    return rho, heat, energy, flux, power


class Mesh:
    """Locate neighbours on the half-cell lattice, independently of patches."""

    def __init__(self, name, layout, mixed, first):
        self.name = name
        self.shell = name.startswith("dusty")
        self.rank = int(name[-1])
        self.nmom = (self.rank+1)**2
        self.layout = layout
        self.mixed = mixed
        self.first = first
        self.ratio = 2 if first else 1
        self.end = ((1.e-7 if first else 4.e-6) if self.shell else (1. if first else 100.))
        self.seconds = R0/2.e5 if self.shell else 1.
        self.n, self.b = (12, 4) if layout == "patch" else (10, 2)
        self.dx = (8*R0 if self.shell else 2*RADIUS)/self.n
        self.dt = .8*self.dx*self.ratio/(3*C*self.seconds*(2 if mixed else 1))
        self.steps = math.ceil(self.end/self.dt)
        check((self.steps == 1) == first, (self.end, self.dt))

    def positions(self):
        for k, j, i in product(range(self.n), repeat=3):
            yield i, j, k

    def fine(self, p):
        return self.mixed and all(i//self.b == self.n//(2*self.b) for i in p)

    def size(self, a):
        return 1 if self.fine(tuple(i//2 for i in a)) else 2

    def children(self, p):
        return product(*(range(2*i, 2*i+1+self.fine(p)) for i in p))

    def neighbors(self, a, d, sign):
        s = self.size(a)
        q = list(a)
        q[d] += s if sign > 0 else -1
        if not 0 <= q[d] < 2*self.n:
            yield None, 1.
        elif self.size(q) == 2:
            yield tuple(2*(i//2) for i in q), 1.
        else:
            for b in product(*(range(x, x+(1 if j == d else s)) for j, x in enumerate(q))):
                yield b, 1/(s*s)

    def partition(self, sites):
        # The synchronized partition uses one Morton curve in finest half
        # cells across both levels. Patch runs span x at fixed y,z.
        def morton(center):
            return sum(((x >> i) & 1) << (3*i+d)
                       for d, x in enumerate(center) for i in range(8))

        boxes = []
        b = self.b
        for z, y, x in product(range(0, self.n, b), repeat=3):
            p = x, y, z
            fine = self.fine(p)
            length = b
            if self.layout == "patch":
                if x and self.fine((x-b, y, z)) == fine:
                    continue
                while x+length < self.n and self.fine((x+length, y, z)) == fine:
                    length += b
            sub = (length if self.layout == "patch" else b >> fine, b >> fine, b >> fine)
            origins = [range(a, a+w, k) for a, w, k in zip(p, (length, b, b), sub)]
            for z0, y0, x0 in product(*reversed(origins)):
                corner = x0, y0, z0
                key = morton([4*a+2*k for a, k in zip(corner, sub)])
                boxes.append((key, math.prod(sub)*(8 if fine else 1), corner, sub))
        layout = [(corner, sub) for _, _, corner, sub in boxes]
        boxes.sort(reverse=True)
        owner = {}
        remaining = sum(item[1] for item in boxes)
        check(remaining == self.n**3+7*self.b**3*self.mixed, "leaf count")
        for rank in range(sites):
            target = 2*remaining//(sites-rank)
            weight = 0
            while len(boxes) > sites-rank-1 and (not weight or 2*weight+boxes[-1][1] <= target):
                _, count, corner, sub = boxes.pop()
                weight += count
                for p in product(*(range(a, a+k) for a, k in zip(corner, sub))):
                    owner[p] = rank
            remaining -= weight
        check(not boxes and remaining == 0 and len(owner) == self.n**3, "partition coverage")
        return layout, owner

    def ownership(self, sites):
        _, owner = self.partition(sites)
        rows = plane = faces = mixed = 0
        senders, halos, peers = set(), set(), set()
        for p, rank in owner.items():
            if rank:
                rows += 1
                if self.n//2 in p:
                    plane += 1
                    senders.add(rank)
            for a in self.children(p):
                for d in range(3):
                    for b, _ in self.neighbors(a, d, 1):
                        if b is None:
                            continue
                        peer = owner[tuple(i//2 for i in b)]
                        if rank != peer:
                            faces += 1
                            mixed += self.size(a) != self.size(b)
                            halos.update(((a, peer), (b, rank)))
                            peers.update(((rank, peer), (peer, rank)))
        return faces, mixed, len(halos), len(peers), rows, plane, len(senders)


class Grid(Mesh):
    def __init__(self, name, layout, mixed, first):
        super().__init__(name, layout, mixed, first)
        self.initial = {}
        self.states = {}
        self.face_energy = [0.]*6
        self.mass = self.total = luminosity = 0.
        for p in self.positions():
            energy = 0.
            for a in self.children(p):
                s = self.size(a)
                n = 2*self.n//s
                q = tuple(2*(v//s)+1-n for v in a)
                rho, g, e, h, f = average(self.shell, n, tuple(sorted(map(abs, q))))
                if self.rank > 1:
                    e = max(e, abs(h)/.95)
                u = [e] + [h*v/math.hypot(*q) for v in q]
                self.states[a] = rho, g, u, m1_flux(u), f
                area = (self.dx*s/2)**2
                vol = (self.dx*s/2)**3
                self.mass += rho*vol
                self.total += (g+self.ratio*e)*vol
                luminosity += f*vol
                energy += e*vol
                for d in range(3):
                    if a[d] == 0 or a[d]+s == 2*self.n:
                        sign = 1 if a[d] else -1
                        outward = sign*u[d+1]
                        if self.shell:
                            outward = (e+outward)/2
                        self.face_energy[2*d+(sign > 0)] -= area*C*self.seconds*self.end*outward
            self.initial[p] = energy/self.dx**3
        close(luminosity, 1., "normalized Cartesian Gaussian")
        self.source = POWER*self.seconds*self.end if self.shell else 0.
        if first:
            self.predict()

    def predict(self):
        # At t=0 all gas velocities vanish. Normal HLLC is then sufficient
        # on every axis. The isotropic optical-depth fix changes only the
        # radiation energy among the four transported low moments.
        dt = self.seconds*self.end
        self.expected = {}
        self.floor_mass = self.floor_energy = 0.
        opacity = 20 if self.shell else SHOCK_OPACITY
        for p in self.positions():
            total = [0.]*6
            for a in self.children(p):
                rho, g, u, f, power = self.states[a]
                s = self.size(a)
                h = s*self.dx/2
                left = rho, 0., (GAMMA-1)*g
                density, heat = rho, g
                momentum = [0.]*3
                rad = [self.ratio*x for x in u]
                rad[0] += self.source*power
                lo = hi = 0.
                for d, sign in product(range(3), (-1, 1)):
                    for b, weight in self.neighbors(a, d, sign):
                        lam = weight*dt/h
                        if b is None:
                            gas = 0., left[2], 0.
                            flux = [sign*x for x in f[d]]
                            if self.shell:
                                flux = [(x+y)/2 for x, y in zip(flux, u)]
                        else:
                            other, eg, v, fv, _ = self.states[b]
                            gas = gas_flux(left, (other, 0., (GAMMA-1)*eg))
                            flux = [(x-y+sign*(l+r))/2 for x, y, l, r in zip(u, v, f[d], fv[d])]
                            tau = opacity*min(rho, other)*self.dx*(s+self.size(b))/4
                            if tau > 1 and u[0] != v[0]:
                                diff = .5*(u[0]-v[0])*(1-1/tau**2)
                                if self.rank == 1:
                                    packet = ([x+sign*y for x, y in zip(u, f[d])] if diff > 0
                                              else [x-sign*y for x, y in zip(v, fv[d])])
                                    if packet[0]-2*abs(diff) >= math.hypot(*packet[1:]):
                                        flux[0] -= diff
                                else:
                                    # Bound both outcomes of the higher-rank donor
                                    # test without calling its angular inversion.
                                    lo += min(0., lam*C*diff)
                                    hi += max(0., lam*C*diff)
                        density -= lam*gas[0]
                        momentum[d] -= sign*lam*gas[1]
                        heat -= lam*gas[2]
                        for j in range(4):
                            rad[j] -= lam*C*flux[j]
                if self.shell:
                    added = max(0., RHO_MIN-density)
                    density += added
                    heating = max(0., HEAT_MIN + .5*sum(m*m for m in momentum)/density - heat)
                    heat += heating
                    self.floor_mass += added*h**3
                    self.floor_energy += heating*h**3
                # Energy and each component of momentum are conserved by
                # local exchange. Compare after volume restriction, in CGS.
                values = [density, heat+rad[0]+lo, heat+rad[0]+hi] + [
                    momentum[d]*C + rad[d+1] for d in range(3)]
                for j, x in enumerate(values):
                    total[j] += x*(s/2)**3
            self.expected[p] = total

# Regression fixtures for the two fixed mixed grids at c/chat=1. Reconstruct
# from single-locality gas means *before* each step, without any traffic data.
# For each positive-axis leaf pair (including all four fine subfaces) mark
# that axis on both cells if max(p)/min(p) > sqrt(2) and vL-vR exceeds
# float32(.06)*max(sqrt(gamma*p/rho)). See transverse_shocks.hpp. The
# multidimensional pressure sensor idea is discussed by Simon & Mandal
# (2018), https://arxiv.org/abs/1803.04954. The thresholds here are OctoII's.
#
# Baseline 97e8200b, Grid::sample(p,x).gas before each step. Octree W10
# B2 and patch W12 B4 use the stop times in Mesh. All 12 serial profiles
# agree under axis permutations and reflections, including every subface.
# Each bit t denotes a mark at step t (initial step 0). C/F is the level.
# The three digits are distances from the central pair of cells in units
# of that level: normal first, then the sorted transverse distances. Check
# all reflections/permutations before sharing a class across cells or moment orders.
# Each row gives the active stage bits for M1, M2, M3 respectively.
_SHOCKS = {
    ("dusty_shell_3d", "octree"): (
        ((0x3e, 0x3e, 0x3e), "C200 C300"),
    ),
    ("dusty_shell_3d", "patch"): (),
    ("radiating_blast_3d", "octree"): (
        ((0xe, 0xe, 0xe), "C100"),
        ((0x78, 0xf8, 0xf8), "C101"),
        ((0xfe0, 0xfe0, 0xfe0), "C102 C111 C202 C211"),
        ((0xf00, 0xf00, 0xf00), "C103 C203 C312 C402 C411"),
        ((0x800, 0x800, 0x800), "C104 C204 C313 C403"),
        ((0xf80, 0xf80, 0xf80), "C112 C212"),
        ((0xc00, 0xc00, 0xc00), "C113 C213 C412"),
        ((0xe00, 0xe00, 0xe00), "C122 C222 C303"),
        ((0xffe, 0xffe, 0xffe), "C200 C300"),
        ((0xff8, 0xff8, 0xff8), "C201"),
        ((0xff0, 0xff0, 0xff0), "C301 C400"),
        ((0xfc0, 0xfc0, 0xfc0), "C302 C311 C401"),
        ((0x800, 0xc00, 0xc00), "C322"),
    ),
    ("radiating_blast_3d", "patch"): (
        ((0x3f80, 0x3f80, 0x3f80), "C102 C202"),
        ((0x3e00, 0x3e00, 0x3e00), "C103 C112 C203 C212"),
        ((0x2000, 0x2000, 0x2000), "C104 C204 C502"),
        ((0, 0x3000, 0x3000), "C113 C213"),
        ((0x3800, 0x3000, 0x3000), "C122 C222"),
        ((0x3ffe, 0x3ffe, 0x3ffe), "C200"),
        ((0x3ff0, 0x3ff0, 0x3ff0), "C201 C300 F312"),
        ((0x3fc0, 0x3fc0, 0x3fc0), "C211 C301 F322"),
        ((0x3f00, 0x3f00, 0x3f00), "C302 C401 C500"),
        ((0x3000, 0x3800, 0x3800), "C303"),
        ((0x3e00, 0x3f00, 0x3f00), "C311 F233 F333"),
        ((0x3c00, 0x3c00, 0x3c00), "C312 C402 C411"),
        ((0, 0x2000, 0x2000), "C313 C322 C403"),
        ((0x3fe0, 0x3fe0, 0x3fe0), "C400 F303"),
        ((0x2000, 0x3000, 0x3000), "C412 C511"),
        ((0x3800, 0x3c00, 0x3c00), "C501"),
        ((0x100, 0, 0), "F103"),
        ((0x400, 0, 0), "F123"),
        ((0x800, 0, 0), "F133"),
        ((0x4, 0x4, 0x4), "F201"),
        ((0x18, 0x38, 0x38), "F202"),
        ((0x3e0, 0x1e0, 0x1e0), "F203"),
        ((0x8, 0x18, 0x18), "F211"),
        ((0x50, 0x70, 0x70), "F212"),
        ((0x3f80, 0x3c0, 0x7c0), "F213 F313"),
        ((0x80, 0x1c0, 0x1c0), "F222"),
        ((0x3d00, 0x780, 0xf80), "F223"),
        ((0x3ffe, 0x1ffe, 0xffe), "F300"),
        ((0x1fe, 0x7fe, 0x7fe), "F301"),
        ((0x3ff8, 0x3ff8, 0x3ff8), "F302"),
        ((0x18, 0xf8, 0xf8), "F311"),
        ((0x3f00, 0x3f80, 0x3f80), "F323"),
    ),
}


def normal_key(mesh, a, axis):
    s = mesh.size(a)
    offsets = [abs(2*(i//s)+1-2*mesh.n//s)//2 for i in a]
    normal = offsets.pop(axis)
    return ("C" if s == 2 else "F")+str(normal)+"".join(map(str, sorted(offsets)))


def mask_stages(mesh):
    groups = _SHOCKS[mesh.name.rsplit("_m", 1)[0], mesh.layout]
    flags = {}
    for stages, cells in groups:
        mask = stages[mesh.rank-1]
        check(0 <= mask < (1 << mesh.steps) and not (mask & 1), (mesh.name, mask))
        for cell in cells.split():
            check(cell not in flags, ("duplicate shock class", cell))
            flags[cell] = mask
    return flags


@lru_cache(maxsize=24)
def shock_traffic(name, layout, sites):
    """Logical bytes and nonempty directed packets for transverse flags."""
    check(name in CASES and layout in ("patch", "octree") and sites in (1, 2, 3),
          (name, layout, sites))
    if sites == 1:
        return 0, 0
    mesh = Mesh(name, layout, True, False)
    flags = mask_stages(mesh)
    boxes, owner = mesh.partition(sites)
    cursor, lengths = {}, {}

    def visit(src, dst, a, axis):
        pair = src, dst
        slot = cursor.get(pair, 0)
        cursor[pair] = slot+1
        # Three bits per face, ten faces per uint32. Every encounter takes
        # a slot, even if the same donor was already sent. Only trailing
        # empty words are removed. The two directions can differ in length.
        stages = 0
        for normal in range(3):
            if normal != axis:
                stages |= flags.get(normal_key(mesh, a, normal), 0)
        while stages:
            step = stages.bit_length()-1
            lengths[src, dst, step] = 1+slot//10
            stages ^= 1 << step

    # ExchangePlan traverses boxes in construction order, positive faces
    # x,y,z, then z-fast leaf indices. Child digits use x as the low bit.
    for corner, sub in boxes:
        rank = owner[corner]
        s = 1 if mesh.fine(corner) else 2
        spans = [range(2*i, 2*(i+k), s) for i, k in zip(corner, sub)]
        for d in range(3):
            face = spans.copy()
            face[d] = (face[d][-1],)
            for a in product(*face):
                if a[d]+s == 2*mesh.n:
                    continue
                for b, _ in sorted(mesh.neighbors(a, d, 1), key=lambda pair: pair[0][::-1]):
                    peer = owner[tuple(i//2 for i in b)]
                    if rank != peer:
                        visit(rank, peer, a, d)
                        visit(peer, rank, b, d)
    return 4*sum(lengths.values()), len(lengths)


def traffic(ref, work, sites, silent):
    check(work["backend"] == "cpu", work)
    t = {k: int(v) for k, v in work.items() if k != "backend"}
    steps, fields = ref.steps, ref.nmom
    cells = len(ref.states)
    expected = dict(sites=sites, steps=steps, cells=cells, fine_cells=8*(cells-ref.n**3)//7,
                    resident_cells=cells)
    faces, mixed, ghosts, peers, rows, plane, senders = ref.ownership(sites)
    extra = packets = 0
    if sites > 1:
        check(ref.mixed and not ref.first and ref.ratio == 1, "missing shock reference")
        extra, packets = shock_traffic(ref.name, ref.layout, sites)
    frames = 0 if silent else steps
    expected.update(remote_faces=faces, remote_mixed=mixed, ghost_cells=ghosts,
                    halo_bytes=8*(fields+6)*steps*ghosts+extra, halo_packets=peers*steps+packets,
                    report_bytes=8*(31*(sites-1)+(4 if silent else fields+5)*rows+frames*plane),
                    report_packets=sites-1+frames*senders)
    check(all(t[k] == v for k, v in expected.items()), (work, expected))
    if sites > 1:
        check(0 < t["active_mixed"] <= steps*mixed and 0 < mixed <= faces, work)
        check(t["reductions"] == 1+steps+frames+1, work)
    else:
        check(t["active_mixed"] == 0, work)
    return t


def budget(ref, ledger):
    x = {k: float(v) for k, v in ledger.items()}
    check(all(map(math.isfinite, x.values())), x)
    close(x["initial_integral"], ref.total, "initial gas + R E")
    close(x["initial_mass"], ref.mass, "initial mass")
    close(x["source_integral"], ref.source, "continuing luminosity")
    check(x["floor_energy"] >= 0 and x["floor_mass"] >= 0, x)
    if not ref.shell:
        check(x["floor_mass"] == x["floor_energy"] == 0., x)
    if ref.first:
        close(x["floor_mass"], ref.floor_mass, "floor mass", RHO_MIN*(ref.dx*ref.n)**3)
        close(x["floor_energy"], ref.floor_energy, "floor heat", HEAT_MIN*(ref.dx*ref.n)**3)
    sides = {}
    for kind in ("radiation", "mass", "gas"):
        values = [x[kind+"_"+side] for side in FACES]
        for d, value in enumerate(values):
            if kind == "radiation":
                check(value < 0., (kind, FACES[d], value))
            if ref.first:
                close(value, ref.face_energy[d] if kind == "radiation" else 0., (kind, FACES[d]))
        sides[kind] = math.fsum(values)
    close(x["mass_integral"], ref.mass + x["floor_mass"] + sides["mass"], "boundary mass")
    return x, ref.total + ref.source + x["floor_energy"] + sides["gas"] + sides["radiation"]

def profile(folder, ref, report, ledger, native=None):
    # All columns are physical, not normalized code values. Validate the
    # files in native x-fast order, including the three intersecting planes.
    name = ref.name
    path = folder/(name+".csv")
    columns = ["x", "y", "z"] + LABELS[:ref.nmom] + ["rho", "vx", "vy", "vz", "gas_energy"]
    reference = table(native/path.name, columns, ref.positions()) if native else None
    plane = {}
    previous = [0.]*(ref.n**2)
    mass = gas = radiation = jump = peak = 0.
    for p, row in table(path, columns, ref.positions()):
        data = list(map(float, row))
        check(all(map(math.isfinite, data)), (path, p))
        for i, v in zip(p, data):
            close(v, ref.dx*(i+.5-ref.n/2), (path, p, "position"))
        e, hx, hy, hz = data[3:7]
        rho, vx, vy, vz, g = data[-5:]
        check(e > 0 and math.hypot(hx, hy, hz) <= (1+1.e-10)*e, (path, p, "radiation cone"))
        check(all(abs(x) <= (1+1.e-10)*e for x in data[7:-5]), (path, p, "higher moment"))
        check(rho > 0 and g > .5*rho*(vx*vx+vy*vy+vz*vz), (path, p, "material"))
        if ref.shell:
            check(rho >= (1-1.e-14)*RHO_MIN, (path, p, rho))
        if reference:
            pos, other = next(reference)
            check(pos == p, pos)
            for k, (a, b) in enumerate(zip(data, map(float, other))):
                scale = e if 3 <= k < 3+ref.nmom else 0.
                if columns[k] in ("vx", "vy", "vz"):
                    scale = math.sqrt(g/rho)
                close(a, b, (path, p, columns[k], "native"), scale, 2.e-10)
        if ref.first:
            density, lo, hi, *momentum = ref.expected[p]
            close(rho, density, (path, p, "HLLC"))
            energy = g+ref.ratio*e
            close(energy, min(max(energy, lo), hi), (path, p, "total energy"))
            for d, (v, h, expected) in enumerate(zip((vx, vy, vz), (hx, hy, hz), momentum)):
                close(C*rho*v+ref.ratio*h, expected, (path, p, "momentum", d),
                      max(energy, abs(C*rho*v), abs(ref.ratio*h)))
        mass += rho
        gas += g
        radiation += e
        peak = max(peak, abs(hz))
        slot = p[0]+ref.n*p[1]
        if p[2]:
            jump = max(jump, abs(e-previous[slot]))
        previous[slot] = e
        if ref.n//2 in p:
            plane[p] = e
    check(jump > 0 and peak > 0, "missing transverse variation")
    dv = ref.dx**3
    for key, value in (("radiation_integral", radiation*dv), ("max_z_energy_jump", jump),
                       ("max_abs_Hz", peak)):
        close(float(report[key]), value, key, tol=6.e-9)
    if ledger:
        x, total = budget(ref, ledger)
        close(mass*dv, x["mass_integral"], "mass CSV")
        close(gas*dv, x["material_integral"], "gas CSV")
        close((gas+ref.ratio*radiation)*dv, total, "energy CSV")
    for s in range(ref.steps+1):
        path = folder/f"{name}.{s}.slices.csv"
        labels = ["time", "i", "j", "k", "E"]
        other = table(native/path.name, labels, plane) if native else None
        for p, row in table(path, labels, plane):
            close(float(row[0]), min(s*ref.dt, ref.end), (path, "time"))
            check(tuple(map(int, row[1:4])) == p, (path, p))
            e = float(row[4])
            check(math.isfinite(e) and e > 0., (path, p))
            if s == 0:
                close(e, ref.initial[p], (path, p, "initial E"))
            if s == ref.steps:
                close(e, plane[p], (path, p, "final E"))
            if other:
                close(e, float(next(other)[1][4]), (path, p, "native E"), tol=2.e-10)
    print("PROFILE", folder.name, "mass", mass*dv, "gas", gas*dv, "radiation", radiation*dv,
          "peak_Hz", peak, "z_jump", jump, flush=True)


def run(args, root, ref, sites, native=None, baseline=None, silent=False):
    layout = ref.layout
    mode = "first" if ref.first else "mixed" if ref.mixed else "uniform"
    folder = root/f"{layout or 'base'}_{mode}_{sites}{'_silent' if silent else ''}"
    folder.mkdir(parents=True)
    launch = {1: args.one, 2: args.launcher, 3: args.three}[sites]
    name = ref.name
    problem = name
    if sites == 2:
        problem = name.replace("_", "-")
    if sites == 3:
        problem = name[:-6] + ("_3d" if ref.rank == 1 else f"_m{ref.rank}_3d")
        if silent:
            problem = problem.replace("_", "-")
    command = shlex.split(launch) + [
        str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
        f"--run.problem={problem}", f"--run.finalTime={ref.end}",
        f"--grid.cellsPerAxis={ref.n}", "--grid.order=1",
        f"--radiation.clightRsla={ref.ratio}", "--output.interval=1",
        f"--output.enabled={str(not silent).lower()}"]
    if layout:
        command += [f"--amr.layout={layout}", "--amr.levels=1", "--amr.ratio=2",
                    "--amr.partition=level", "--amr.regridInterval=0", "--amr.subcycle=false",
                    f"--amr.threshold={.5 if ref.mixed else 2}"]
        if layout == "octree":
            command.append(f"--amr.blockSize={ref.b}")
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
    check(all(int(report[k]) == ref.n for k in ("nx", "ny", "nz")) and
          int(report["steps"]) == ref.steps and float(report["c_over_chat"]) == ref.ratio,
          (report, ref.n, ref.steps))
    check(0 <= float(report["energy_residual"]) < 1.e-12, report)
    work = {}
    ledger = None
    if layout:
        work = traffic(ref, read_fields(proc.stdout, f"volume_m{ref.rank} "), sites, silent)
        ledger = read_fields(proc.stdout, "initial_integral=")
        print("LEDGER", folder.name, ledger, work, flush=True)
    if baseline:
        directory, info, expected, _ = baseline
        for key in ("radiation_integral", "max_abs_Hz", "max_z_energy_jump"):
            check(report[key] == info[key], (folder, key, report, info))
        check(ledger.keys() == expected.keys(), ledger)
        for key in expected:
            close(float(ledger[key]), float(expected[key]), (folder, key))
    if silent:
        check(not any(folder.iterdir()), f"unexpected files in {folder}")
    else:
        files = {name + ".csv"} | {f"{name}.{s}.slices.csv" for s in range(ref.steps+1)}
        check({p.name for p in folder.iterdir()} == files, (folder, files))
        if baseline:
            for filename in files:
                check(filecmp.cmp(folder/filename, directory/filename, shallow=False),
                      (folder, filename, "differing bytes"))
        else:
            profile(folder, ref, report, ledger, native)
    return folder, report, ledger, work


def exercise(args, root, name):
    root = root/name
    native = run(args, root, Grid(name, None, False, False), 1)
    run(args, root, Grid(name, "octree", False, False), 1, native=native[0])
    for layout in ([args.layout] if args.layout else ["octree", "patch"]):
        run(args, root, Grid(name, layout, True, True), 1)
        ref = Grid(name, layout, True, False)
        baseline = run(args, root, ref, 1)
        run(args, root, ref, 2, baseline=baseline)
        full = run(args, root, ref, 3, baseline=baseline)[3]
        quiet = run(args, root, ref, 3, baseline=baseline, silent=True)[3]
        for key in ("remote_faces", "remote_mixed", "active_mixed", "halo_bytes", "halo_packets"):
            check(full[key] == quiet[key], (name, key, full, quiet))
        check(quiet["report_bytes"] < full["report_bytes"], (full, quiet))
        print("PASS", name, layout, ref.n, "HPX 1/2/3 exact fields and slices, silent",
              ref.steps, "steps", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--three", required=True, help="three-locality HPX launcher")
    parser.add_argument("--case", action="append", choices=CASES)
    parser.add_argument("--layout", choices=("octree", "patch"))
    parser.add_argument("--artifacts", type=Path, default=os.getenv("OCTOII_VOLUME_SHELL_ARTIFACTS") or None,
                        help="retain logs and profiles in this directory")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="volume_shell_") as tmp:
        root = args.artifacts.resolve() if args.artifacts else Path(tmp)
        for name in args.case or CASES:
            exercise(args, root, name)


if __name__ == "__main__":
    main()
