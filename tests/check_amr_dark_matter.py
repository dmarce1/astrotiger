"""Independent periodic particle, cloud and gravity checks for AMR dark_matter."""

import argparse
from collections import Counter
import cmath
import csv
from itertools import product
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

from check_amr_gaussian_fv import check


BASE, BLOCK, SIDE = 8, 4, 6
MASS = .01
AXES = range(3)
CORNERS = tuple(product(range(2), repeat=3))
HEADER = "id,time,a,mass,x,y,z,px,py,pz".split(",")


def near(actual, expected, label, absolute=2.e-12, relative=2.e-11):
    check(math.isclose(actual, expected, abs_tol=absolute, rel_tol=relative),
          (label, actual, expected))


def host(position, n, base=BASE):
    width = n if max(position) < .5 else base
    return width, tuple(int(x*width) for x in position)


def children(index):
    for bits in CORNERS:
        yield tuple(2*i+b for i, b in zip(index, bits))


def cloud(position, n, base=BASE):
    # Cell-centered CIC (Teyssier 2002, Sect. 2.2, astro-ph/0111367).
    # At a level boundary integrate each donor box over the actual
    # leaves. Several fine corners can contribute to one coarse leaf.
    width, _ = host(position, n, base)
    center = [x*width-.5 for x in position]
    lo = [math.floor(x) for x in center]
    frac = [x-i for x, i in zip(center, lo)]
    for bits in CORNERS:
        weight = math.prod(f if b else 1-f for b, f in zip(bits, frac))
        if weight == 0:
            continue
        index = tuple((i+b) % width for i, b in zip(lo, bits))
        target = n if max(index) < width//2 else base
        if width == target:
            yield (width, index), weight
        elif target == base:
            yield (base, tuple(i//2 for i in index)), weight
        else:
            for child in children(index):
                yield (n, child), weight/8


def poisson(rho, n):
    # PHoToNs (https://doi.org/10.1088/1674-4527/18/6/62), Eq. 5.
    # Solve the periodic seven-point equation directly in Fourier space.
    # G=1, h=1/n. Null the constant mode to remove the mean density and
    # choose the zero-mean potential. These tests need no FFT library.
    roots = [cmath.exp(-2j*math.pi*j/n) for j in range(n)]
    kernel = [[roots[j*k % n] for j in range(n)] for k in range(n)]

    def transform(data):
        # Transform the last axis, moving it to the front every pass.
        for _ in range(3):
            data = [sum(w*x for w, x in zip(row, data[i:i+n]))
                    for row in kernel for i in range(0, len(data), n)]
        return data

    phi = transform(rho)
    sine2 = [math.sin(math.pi*i/n)**2 for i in range(n)]
    phi[0] = 0.
    for q in range(1, len(phi)):
        value = sine2[q//(n*n)] + sine2[q//n % n] + sine2[q % n]
        phi[q] *= -math.pi/(n*n*value)
    # A forward transform of conjugated coefficients gives the conjugate
    # inverse times n^3. Only its real part is needed.
    return [x.real/n**3 for x in transform([x.conjugate() for x in phi])]


def cross(a, b):
    x, y, z = a
    i, j, k = b
    return y*k-z*j, z*i-x*k, x*j-y*i


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def balanced(positions, forces):
    # Equal particle masses. Project out the mean acceleration and the
    # rigid angular acceleration about the centroid. Unlike the driver,
    # form the inertia tensor directly from centered positions.
    def mean(vectors):
        return [math.fsum(col)/len(vectors) for col in zip(*vectors)]

    center, drift = mean(positions), mean(forces)
    dx = [tuple(x-c for x, c in zip(pos, center)) for pos in positions]
    torque = [math.fsum(col) for col in zip(*(cross(r, g) for r, g in zip(dx, forces)))]
    trace = math.fsum(dot(r, r) for r in dx)
    inertia = [[(trace if i == j else 0.) - math.fsum(r[i]*r[j] for r in dx)
                for j in range(3)] for i in range(3)]
    a, b, c = inertia
    det = dot(a, cross(b, c))
    check(det > 0, "Degenerate test lattice")
    spin = [dot(row, torque)/det for row in (cross(b, c), cross(c, a), cross(a, b))]
    return [tuple(g-u-w for g, u, w in zip(raw, drift, cross(spin, r)))
            for raw, r in zip(forces, dx)]


def field(positions, n, base=BASE):
    # The Poisson mesh is auxiliary. Constant prolongation and its
    # volume-weighted adjoint are both needed on coarse leaves.
    particle_mass = MASS/len(positions)
    weights = [list(cloud(x, n, base)) for x in positions]
    density = {}
    for stencil in weights:
        near(math.fsum(w for _, w in stencil), 1., "CIC partition", 2.e-15, 0.)
        for cell, w in stencil:
            density[cell] = density.get(cell, 0.) + particle_mass*w*cell[0]**3
    rho = [0.] * n**3

    def index(i, j, k):
        return ((i % n)*n+j % n)*n+k % n

    def samples(cell):
        width, ijk = cell
        return (ijk,) if width == n else children(ijk)

    for cell, value in density.items():
        for ijk in samples(cell):
            rho[index(*ijk)] = value
    near(math.fsum(rho)/n**3, MASS, "deposited mass", 1.e-16, 0.)
    phi = poisson(rho, n)
    averages = {}
    for cell in density:
        values = [0.]*3
        for i, j, k in samples(cell):
            values[0] += (phi[index(i-1, j, k)]-phi[index(i+1, j, k)])*n/2
            values[1] += (phi[index(i, j-1, k)]-phi[index(i, j+1, k)])*n/2
            values[2] += (phi[index(i, j, k-1)]-phi[index(i, j, k+1)])*n/2
        averages[cell] = [x*(cell[0]/n)**3 for x in values]
    raw = [tuple(math.fsum(w*averages[cell][d] for cell, w in stencil) for d in AXES)
           for stencil in weights]
    maximum = max(abs(x) for vector in raw for x in vector)
    # Binding energy by a grid sum, independent of particle interpolation.
    binding = .5*math.fsum(d*p for d, p in zip(rho, phi))/n**3
    if len(positions) == 1:
        check(maximum < 1.e-13, ("self force", maximum))
        forces = [(0., 0., 0.)]
    else:
        check(maximum > 1.e-6, ("vanishing gravity", maximum))
        forces = balanced(positions, raw)
    return forces, max(rho), maximum, binding


def owners(n, layout, sites):
    # The low octant is refined. Patch pairs fine blocks in z. Order
    # by the Morton key of the doubled center on the finest lattice.
    blocks = []
    for base in CORNERS:
        refined = n != BASE and not any(base)
        width = n if refined else BASE
        extent = (BLOCK, BLOCK, BLOCK*(2 if refined and layout == "patch" else 1))
        lo = [i*BLOCK for i in base]
        ranges = [range(i, i+(n if refined else BASE)//2, size) for i, size in zip(lo, extent)]
        for start in product(*ranges):
            xyz = [(2*i+s)*(n//width) for i, s in zip(start, extent)]
            key = sum(((x >> b) & 1) << (3*b+d) for d, x in enumerate(xyz)
                      for b in range(n.bit_length()+1))
            blocks.append((key, math.prod(extent), width, start, extent))
    blocks.sort()
    owner = {}
    for rank in range(sites):
        # Pick the nearest admissible prefix to the remaining mean,
        # including the next block on an exact tie.
        left = sites-rank
        total = sum(b[1] for b in blocks)
        cut = min(range(1, len(blocks)-left+2),
                  key=lambda k: (abs(left*sum(b[1] for b in blocks[:k])-total), -k))
        for _, _, width, start, extent in blocks[:cut]:
            for ijk in product(*(range(i, i+s) for i, s in zip(start, extent))):
                owner[width, ijk] = rank
        blocks = blocks[cut:]
    return owner


def crossings(counts, owner, n, positions, previous):
    # A cloud is sent once per destination, even if several corners
    # contribute there. Count all nonzero cross-level contributions.
    counts["remote_particles"] = 0
    migrations, clouds = set(), set()
    for i, x in enumerate(positions):
        cell = host(x, n)
        rank = owner[cell]
        counts["remote_particles"] += rank != 0
        peers = set()
        for target, _ in cloud(x, n):
            dest = owner[target]
            if rank != dest:
                peers.add(dest)
                clouds.add((rank, dest))
                # One remote sample per original corner. A coarse
                # corner fans out to eight fine leaves on the same peer.
                counts["cloud_bytes"] += 4 if cell[0] < target[0] else 32
                counts["remote_mixed"] += cell[0] != target[0]
        counts["remote_clouds"] += len(peers)
        counts["cloud_bytes"] += 32*len(peers)
        if previous is not None:
            old = host(previous[i], n)
            counts["level_crossings"] += old[0] != cell[0]
            counts["periodic_crossings"] += sum(abs(a-b) > .5 for a, b in zip(x, previous[i]))
            if owner[old] != rank:
                counts["migrations"] += 1
                migrations.add((owner[old], rank))
    counts["cloud_packets"] += 2*len(clouds)
    if previous is not None:
        counts["remote_particle_steps"] += counts["remote_particles"]
        counts["migration_packets"] += len(migrations)


def check_traffic(folder, traffic, counts, owner, mode, steps):
    sites, n = counts["sites"], counts["aux_width"]
    # The slab solver never splits a pair of planes. Each remote leaf
    # supplies one density and receives potential and three accelerations.
    pairs, extra = divmod(n//2, sites)
    slab = [rank for rank in range(sites) for _ in range(2*(pairs+(rank < extra)))]
    peers = set()
    for (width, (i, _, _)), rank in owner.items():
        dest = slab[i*(n//width)]
        if dest != rank:
            counts["mesh_bytes"] += 40*(steps+1)
            peers.add((rank, dest))
    counts["mesh_packets"] = 2*len(peers)*(steps+1)
    counts["migration_bytes"] = 56*counts["migrations"]
    # Check absent work too, in particular single-site and uniform runs.
    for key in ("migrations", "remote_mixed", "mesh_bytes", "periodic_crossings",
                "level_crossings", "migration_packets"):
        counts.setdefault(key, 0)
    for key, expected in counts.items():
        check(int(traffic[key]) == expected, (folder, key, traffic[key], expected, traffic))
    for key in ("gravity_bytes", "gravity_buffers"):
        amount = int(traffic[key])
        check(amount > 0 if sites > 1 else amount == 0, (folder, key, traffic))
    if mode == "boosted_wave":
        # The outer lattice plane wraps around. In the lower y-z
        # quadrant one plane enters refinement while another leaves.
        check(steps > 1 and counts["periodic_crossings"] == SIDE**2 and
              counts["level_crossings"] == 2*(SIDE//2)**2, (folder, counts))
        if sites > 1:
            check(all(counts[k] > 0 for k in ("remote_particles", "remote_particle_steps",
                      "remote_mixed", "migrations", "mesh_packets")), (folder, counts))


def read(folder, cycle, count):
    path = folder/f"dark_matter.{cycle}.csv"
    positions, momenta = [], []
    with path.open() as stream:
        data = csv.reader(stream)
        check(next(data) == HEADER, path)
        time = None
        for i, row in enumerate(data):
            check(len(row) == len(HEADER) and int(row[0]) == i, (path, i, row))
            t, a, m, *state = map(float, row[1:])
            if time is None:
                time = t
            check(t == time and a == 1. and m == MASS/count and all(map(math.isfinite, state))
                  and all(0 <= x < 1 for x in state[:3]), (path, i, row))
            positions.append(state[:3])
            momenta.append(state[3:])
    check(len(positions) == count, (path, len(positions), count))
    return time, positions, momenta


def check_start(mode, positions, momenta):
    for i, (x, p) in enumerate(zip(positions, momenta)):
        check(p == [float(mode == "boosted_wave")/2, 0., 0.], (mode, i, p))
        if mode == "sphere":
            check(math.dist(x, (.5, .5, .5)) <= .25, x)
        else:
            q = [(j+.5)/SIDE for j in (i//SIDE**2, i//SIDE % SIDE, i % SIDE)]
            q[0] -= .05*math.sin(math.tau*q[0])/math.tau
            check(math.dist(x, q) < 1.e-15, (i, x, q))


def maximum(vectors):
    return max(abs(x) for v in vectors for x in v)


def step_error(n, end, before, after, old_field, new_field):
    t, positions, momenta = before
    final, updated, kicked = after
    forces, peak, _, _ = old_field
    # Static scale factor. The CFL includes a peak-density clock even
    # on cold starts, plus per-component speed and acceleration caps.
    frequency = max(2.5*n*maximum(momenta), math.sqrt(4*n*maximum(forces)),
                    5*math.sqrt(4*math.pi*peak))
    dt = final-t
    check(dt > 0, (t, final))
    near(dt, min(end-t, 1/frequency), "KDK timestep")
    first = second = 0.
    for x, p, g, y, q, h in zip(positions, momenta, forces, updated, kicked, new_field[0]):
        for d in AXES:
            # At most .4 cell of drift plus the acceleration allowance.
            # Recover the actual half-step velocity from the periodic
            # displacement, so equal and opposite kick errors cannot hide.
            half = math.remainder(y[d]-x[d], 1.)/dt
            first = max(first, abs(half-p[d]-.5*dt*g[d]))
            second = max(second, abs(q[d]-half-.5*dt*h[d]))
    return max(first, second)


def compare_state(actual, expected):
    near(actual[0], expected[0], "snapshot time")
    for label, arrays, refs in zip(("x", "p"), actual[1:], expected[1:]):
        for i, (v, ref) in enumerate(zip(arrays, refs)):
            check(math.dist(v, ref) < 2.e-12, (label, i, v, ref))


def inspect(folder, report, traffic, layout, sites, mode, n, end, reference):
    count = 1 if mode == "sphere" else SIDE**3
    steps = int(report["steps"])
    check(steps >= 1 and int(report["particles"]) == count and
          float(report["scale_factor"]) == 1. and float(report["time"]) == end and
          0 <= float(report["residual"]) <= 1.01e-11, report)
    near(float(report["mass"]), MASS, "mass", 1.e-16, 0.)
    check(len(list(folder.glob("dark_matter.*.csv"))) == steps+1, folder)
    if reference:
        check(reference[1] == steps, (folder, steps, reference))
    owner = owners(n, layout, sites)
    fine = 512 if n > BASE else 0
    coarse = 448 if fine else 512
    check(len(owner) == fine+coarse, (layout, n, len(owner)))
    # Periodic MG owns consecutive pairs of x planes. This count must
    # remain distinct from work on mixed, Morton-ordered physical leaves.
    first_planes = 2*math.ceil(n/(2*sites))
    counts = Counter(sites=sites, cells=len(owner), coarse_cells=coarse, fine_cells=fine,
                     remote_cells=sum(x != 0 for x in owner.values()), aux_width=n,
                     remote_poisson_cells=(n-first_planes)*n*n)
    previous = old_field = None
    raw_max = error = 0.
    for cycle in range(steps+1):
        state = read(folder, cycle, count)
        t, positions, momenta = state
        if not cycle:
            check(t == 0, state[0])
            check_start(mode, positions, momenta)
        else:
            check(previous[0] < t <= end, (folder, cycle, t))
        crossings(counts, owner, n, positions, previous[1] if cycle else None)
        if reference:
            compare_state(state, read(reference[0], cycle, count))
        else:
            current = field(positions, n)
            if not cycle and mode == "boosted_wave":
                # Prove that this fixture distinguishes the mixed operator
                # from both a coarse solve and a uniformly fine solve.
                for width in (BASE, n):
                    uniform = field(positions, width, width)[0]
                    gap = max(math.dist(a, b) for a, b in zip(current[0], uniform))
                    print("initial force difference from uniform", width, gap, flush=True)
                    check(gap > 1.e-6, (folder, width, gap))
            raw_max = max(raw_max, current[2])
            if cycle:
                error = max(error, step_error(n, end, previous, state, old_field, current))
            old_field = current
        for d in AXES:
            expected = .5 if mode == "boosted_wave" and d == 0 else 0.
            near(math.fsum(p[d] for p in momenta)/count, expected, (cycle, "total momentum", d))
        previous = state
    if reference:
        raw_max, binding = reference[2:]
    else:
        binding = old_field[3]
        check(error < 2.e-11, (folder, "KDK error", error))
    check(t == end, (folder, t, end))
    for key, column in zip(("px", "py", "pz"), zip(*momenta)):
        near(float(report[key]), MASS*math.fsum(column)/count, key, 1.e-15, 1.e-8)
    kinetic = .5*MASS*math.fsum(dot(p, p) for p in momenta)/count
    near(float(report["kinetic_energy"]), kinetic, "kinetic energy", 2.e-16)
    near(float(report["potential_energy"]), binding, "binding energy", 2.e-15, 1.e-9)
    if traffic is not None:
        near(float(traffic["max_raw_force"]), raw_max, "raw force",
             1.e-11*MASS*n*n if count == 1 else 2.e-12, 1.e-9)
        near(float(traffic["deposited_mass"]), MASS, "reported deposit", 1.e-15, 0.)
        check_traffic(folder, traffic, counts, owner, mode, steps)
    print(folder.name, "steps", steps, "raw", raw_max, "binding", binding,
          "trajectory parity" if reference else f"max half-kick error {error}", traffic, flush=True)
    return folder, steps, raw_max, binding


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True, help="two-locality HPX launcher")
    parser.add_argument("--three", required=True, help="three-locality HPX launcher")
    parser.add_argument("--artifacts", type=Path, help="new directory for profiles and logs")
    parser.add_argument("--layout", choices=["patch", "octree"])
    args = parser.parse_args()
    launches = {1: args.one, 2: args.launcher, 3: args.three}
    env = dict(os.environ, APEX_DISABLE="1", OCTOII_CUDA="0", OMP_NUM_THREADS="1")

    def run(layout, sites, mode, mixed, end, reference=None, silent=False):
        native = layout == "native"
        count = 1 if mode == "sphere" else SIDE**3
        label = "mixed" if mixed else "uniform"
        folder = root/f"{layout}_{label}_{mode}_{sites}{'_silent' if silent else ''}"
        folder.mkdir()
        cmd = shlex.split(launches[sites]) + [
            str(args.driver.resolve()), "--hpx:threads=1", "--hpx:use-process-mask",
            "--run.problem=dark_matter", f"--run.mode={mode}", f"--run.finalTime={end}",
            f"--grid.cellsPerAxis={BASE}", "--grid.boxLength=1", "--grid.order=2",
            "--gravity.solver=multigrid", f"--initial.particleCount={count}", f"--initial.totalMass={MASS}",
            "--output.interval=1", "--checkpoint.interval=0", f"--output.enabled={str(not silent).lower()}"]
        if not native:
            cmd += [f"--amr.layout={layout}", "--amr.levels=1", "--amr.ratio=2", "--amr.partition=level",
                    "--amr.subcycle=false", "--amr.regridInterval=0", f"--amr.threshold={.5 if mixed else 2.}"]
            if layout == "octree":
                cmd.append(f"--amr.blockSize={BLOCK}")
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1", "--amr.distributed=true"]
        result = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=120)
        (folder/"driver.log").write_text(result.stdout)
        check(result.returncode == 0 and not list(folder.glob("*.chk.h5")), (folder, result.stdout))

        def fields(prefix):
            lines = [s for s in result.stdout.splitlines() if s.startswith(prefix)]
            check(len(lines) == 1, (folder, result.stdout))
            return dict(x.split("=", 1) for x in lines[0].split() if "=" in x)

        report = fields("steps=")
        if native:
            check("amr_dark_matter " not in result.stdout, ("adaptive native control", result.stdout))
        traffic = None if native else fields("amr_dark_matter ")
        if silent:
            check(not list(folder.glob("dark_matter.*")), folder)
            return report, traffic
        state = inspect(folder, report, traffic, layout, sites, mode, BASE*(1+mixed), end, reference)
        return state, (report, traffic)

    with tempfile.TemporaryDirectory() as tmp:
        root = args.artifacts or Path(tmp)
        if args.artifacts:
            root.mkdir()
        native, _ = run("native", 1, "wave", False, .6)
        mixed_wave = boosted = None
        for layout in ([args.layout] if args.layout else ["octree", "patch"]):
            run(layout, 1, "wave", False, .6, native)
            run(layout, 2, "wave", False, .6, native)
            result, _ = run(layout, 2, "wave", True, .24, mixed_wave)
            mixed_wave = mixed_wave or result
            run(layout, 2, "sphere", True, .01)
            for sites in (1, 2, 3):
                result, diagnostics = run(layout, sites, "boosted_wave", True, .24, boosted)
                boosted = boosted or result
                if sites == 2:
                    quiet = run(layout, sites, "boosted_wave", True, .24, silent=True)
                    check(quiet == diagnostics, (layout, "silent diagnostics", diagnostics, quiet))
            print("PASS dark_matter", layout, "native, mixed CIC, Fourier gravity, KDK, migration and HPX parity",
                  flush=True)


if __name__ == "__main__":
    main()
