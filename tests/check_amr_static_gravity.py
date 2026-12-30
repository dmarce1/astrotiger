#!/usr/bin/env python3
"""Independent mixed-leaf checks for the four static isolated gravity drivers.

Check analytic fields, source, traffic and integrals on the whole tiling.
The auxiliary solver exposes the 2W stencil in the fine interior only.
With --composite recover the full W plus refined block operator from leaf
values and forces, including flux conservation at every interface.
"""

import argparse
from array import array
import csv
from itertools import product
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


CASES = {"gravity": ("",), "binary_potential": ("_single", "_oblique", ""),
         "gravity_prism": ("_cube", "_translated", ""), "maclaurin_spheroid": ("",)}
DEGREE = 8
MASS = 1.25
R = 1 / 8
A = 3 / 8
C = A * math.sqrt(1 - 0.9**2)
PAIR_FORCE = 2 / (3 * R)**2
FIELDS = "rho,phi,gx,gy,gz"
EXACT = "phi_exact,gx_exact,gy_exact,gz_exact"
STRIDE = 9


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(actual, expected, key, rel=2.e-7, floor=2.e-11):
    if not math.isclose(float(actual), expected, rel_tol=rel, abs_tol=floor):
        raise ValueError(f"{key} got {actual}, expected {expected}")


def gauss(n):
    # Nodes on [0,1], generated independently of the DG tables.
    for k in range(1, n + 1):
        x = math.cos(math.pi * (k - .25) / (n + .5))
        for _ in range(12):
            q, p = 0., 1.
            for j in range(1, n + 1):
                q, p = p, ((2*j-1)*x*p - (j-1)*q) / j
            slope = n * (q - x*p) / (1 - x*x)
            if abs(p / slope) < 2.e-16:
                break
            x -= p / slope
        yield (x + 1) / 2, 1 / ((1 - x*x) * slope*slope)


CUT = tuple(gauss(10))
FIELD = tuple(gauss(24))


def radial(t):
    # Shell integral for (1-r^2)^6. Polynomial of degree 14.
    return math.fsum(w * u*u * (1 - t*u*u)**6 for u, w in CUT)


CENTRAL = MASS / (4 * math.pi * A**3 * radial(1))


def sampled_mass(n, refined):
    # A point sample differs from a volume average (LeVeque, Finite Volume
    # Methods for Hyperbolic Problems, Ch. 4). Integrate the discrete source
    # independently on the positive octant in integer half-cell units.
    # Start with the W lattice, remove the covered cube and add its children.
    def cube(side, extent):
        radius2 = (3*side//4)**2
        odd = range(1, extent, 2)
        numerator = sum(max(0, radius2 - i*i - j*j - k*k)**6
                        for i, j, k in product(odd, repeat=3))
        return 8*numerator / (side**3 * radius2**6)

    integral = cube(n, n)
    if refined:
        integral += cube(2*n, n) - cube(n, n//2)
    # Integration by parts for integral_0^1 u^2 (1-u^2)^m du.
    beta = 1/3
    for m in range(1, 7):
        beta *= 2*m / (2*m + 3)
    return MASS * integral / (4 * math.pi * (3/8)**3 * beta)


def smooth(x, y, z):
    r = math.hypot(x, y, z)
    if r >= A:
        scale = -MASS / r**3
        return 0., (-MASS / r, scale*x, scale*y, scale*z)
    t = (r / A)**2
    rho = CENTRAL * (1 - t)**6
    scale = -4 * math.pi * CENTRAL * radial(t)
    phi = scale*r*r - 4 * math.pi * rho * (A*A - r*r) / 14
    return rho, (phi, scale*x, scale*y, scale*z)


def fraction(x, y, z, h, a, c):
    # Intersect the two endpoints of each vertical chord with the cell.
    # Match the specified 10 by 10 sampling only on cut cells.
    d = h / 2
    if (max(abs(x)-d, 0)**2 + max(abs(y)-d, 0)**2) / a**2 + (max(abs(z)-d, 0)/c)**2 >= 1:
        return 0.
    if ((abs(x)+d)**2 + (abs(y)+d)**2) / a**2 + ((abs(z)+d)/c)**2 <= 1:
        return 1.
    terms = []
    for u, wu in CUT:
        s = 1 - ((x + h*(u-.5)) / a)**2
        for v, wv in CUT:
            span = c * math.sqrt(max(0., s - ((y + h*(v-.5)) / a)**2))
            height = min(span, z+d) - max(-span, z-d)
            if height > 0:
                terms.append(height * wu * wv)
    return min(1., math.fsum(terms) / h)


def spheroid(x, y, z):
    # Di Fratta, Theorem 2.1, https://arxiv.org/abs/1505.04970 .
    # Integrate the Newton potential and its derivative after substituting
    # s=1/sqrt(c^2+t). The exterior endpoint contributes zero to the derivative.
    r2 = x*x + y*y
    d = A*A - C*C
    b = r2 + z*z - d
    disc = math.hypot(b, 2*math.sqrt(d)*z)
    u = (disc + b)/2 if b >= 0 else 2*d*z*z / (disc - b)
    upper = 1 / math.sqrt(max(C*C, u))
    phi = radial_part = vertical = 0.
    for v, w in FIELD:
        t = (upper * v)**2
        q = 1 / (1 + d*t)
        phi += w*q * (1 - t*(r2*q + z*z))
        radial_part += w*t*q*q
        vertical += w*t*q
    k = -2 * math.pi * A*A*C * upper
    return k*phi, 2*k*radial_part*x, 2*k*radial_part*y, 2*k*vertical*z


def prism(x, y, z, half):
    # Nagy et al., doi:10.1007/s001900000116, vertex kernels as in
    # https://www.fatiando.org/choclo/v0.5.0/api/generated/choclo.prism.kernel_pot.html
    # Integrate opposing faces with asinh. The log constants cancel in pairs.
    phi = gx = gy = gz = 0.
    for i, j, k in product((-1, 1), repeat=3):
        a, b, c = i*R - x, j*half - y, k*R - z
        s = i*j*k
        r = math.hypot(a, b, c)
        u = math.asinh(a / math.hypot(b, c))
        v = math.asinh(b / math.hypot(c, a))
        w = math.asinh(c / math.hypot(a, b))
        p = math.atan(b*c / (a*r))
        q = math.atan(a*c / (b*r))
        t = math.atan(a*b / (c*r))
        phi += s * ((a*a*p + b*b*q + c*c*t)/2 - b*c*u - a*c*v - a*b*w)
        gx += s * (a*p - c*v - b*w)
        gy += s * (b*q - a*w - c*u)
        gz += s * (c*t - a*v - b*u)
    return phi, gx, gy, gz


def binary(label):
    axis = (1/3, 2/3, 2/3) if label.endswith("_oblique") else (1., 0., 0.)
    masses = (2., 0. if label.endswith("_single") else 1.)
    return axis, masses


def reference(label, pos, h):
    x, y, z = pos
    if label == "gravity":
        rho, field = smooth(x, y, z)
        return (rho, 0.), field
    if label.startswith("gravity_prism"):
        x -= 2*R if label.endswith("_translated") else 0
        half = R if label.endswith("_cube") else 2*R
        inside = abs(x) < R and abs(y) < half and abs(z) < R
        return (float(inside), 0.), prism(x, y, z, half)
    if label == "maclaurin_spheroid":
        return (fraction(x, y, z, h, A, C), 0.), spheroid(x, y, z)
    # Tomida & Stone section 4.2, https://arxiv.org/abs/2302.13903 .
    axis, masses = binary(label)
    field = [0.] * 4
    for s, mass in enumerate(masses):
        if mass:
            delta = tuple(v - a * (R if s == 0 else -2*R) for v, a in zip(pos, axis))
            r = math.hypot(*delta)
            field[0] -= mass / r if r > R else mass * (3 - (r/R)**2) / (2*R)
            factor = mass / max(R, r)**3
            for j in range(3):
                field[j+1] -= factor * delta[j]
    return None, field


def read_fields(paths, label, n, layout, refined, summary, composite):
    native = layout is None
    sites = len(paths)
    expected = FIELDS + ("" if native and label == "gravity" else "," + EXACT)
    header = ("x,y,z," if native else "level,i,j,k,x,y,z,h,") + expected
    # One dense W^3 index space per level. The fine cube starts at W/2.
    count = n**3 * (1 + refined)
    fields = array("d", [0.]) * (count * STRIDE)
    seen = bytearray(count)
    owners = {}
    routes = set()
    remote = [0, 0]
    counts = [0, 0]
    unit = 2 if composite else 1
    groups = n//unit
    slabs = [owner for owner in range(sites)
             for _ in range(unit*(groups//sites + (owner < groups % sites)))]
    for rank, path in enumerate(paths):
        with path.open(newline="") as stream:
            data = csv.reader(stream)
            require(next(data) == header.split(","), f"{path} schema")
            local = 0
            for row in data:
                if native:
                    level = 0
                    shift = 0. if label == "gravity" else .5
                    ijk = tuple(int((float(x)+shift)*n) for x in row[:3])
                    xyzh = tuple(float(x)+shift-.5 for x in row[:3]) + (1/n,)
                else:
                    level, *ijk = map(int, row[:4])
                    xyzh = tuple(map(float, row[4:8]))
                require(level in (0, 1) and len(row) == header.count(",")+1, path)
                side = n << level
                require(all(0 <= i < side for i in ijk), f"{path} outside domain")
                central = all(side//4 <= i < 3*side//4 for i in ijk)
                require(level == (central and refined), f"{path} incorrect refinement at {ijk}")
                require(xyzh == tuple((i+.5)/side-.5 for i in ijk) + (1/side,), f"{path} center")
                i, j, k = ijk
                offset = level * (n//2)
                slot = level*n**3 + ((i-offset)*n + j-offset)*n + k-offset
                require(not seen[slot], f"{path} duplicate {ijk}")
                seen[slot] = 1
                values = array("d", map(float, row[3 if native else 8:]))
                require(all(map(math.isfinite, values)) and values[0] >= 0 and values[1] < 0,
                        f"{path} invalid field at {ijk}")
                p = slot * STRIDE
                fields[p:p+len(values)] = values
                local += 1
                counts[level] += 1
                if not native:
                    block = 4 if layout == "octree" else side//4
                    key = (level, i//block, j//block, k//block)
                    require(owners.setdefault(key, rank) == rank, "split leaf patch")
                    slab = slabs[i >> level]
                    if slab != rank:
                        remote[level] += 1
                        routes.add((rank, slab))
            require(local, f"empty owner {path}")
    require(counts == [n**3 - refined*n**3//8, refined*n**3], f"missing leaves {counts}")
    if not native:
        checks = dict(width=n, localities=sites, dimensions=3, order=2, degree=DEGREE,
                      auxiliary_width=0 if composite else 2*n, finest_level=int(refined), patches=len(owners),
                      cells=sum(counts), coarse_cells=counts[0], fine_cells=counts[1],
                      remote_coarse=remote[0], remote_source=sum(remote), remote_field=sum(remote),
                      transfer_bytes=40*sum(remote), transfer_packets=2*len(routes))
        for key, value in checks.items():
            require(int(summary[key]) == value, f"{label} {key} got {summary[key]}, expected {value}")
        require(len(owners) == (sum(counts)//64 if layout == "octree" else 64), "layout")
        require((summary["layout"], summary["mode"], summary["solver"], summary["field"]) ==
                (layout, "multipole", "multigrid", "composite" if composite else "auxiliary"), "wrong solve path")
        close(summary["G"], 1., "G")
        if label == "gravity":
            close(summary["target_mass"], MASS, "target_mass")
        if sites > 1:
            require(remote[0] and (remote[1] or not refined), f"missing remote work {remote}")
        for name in ("poisson_packets", "poisson_bytes"):
            require(int(summary[name]) > 0 if sites > 1 else int(summary[name]) == 0, name)
    return fields


def leaves(n, refined):
    for level in range(1 + refined):
        side = n << level
        h = 1 / side
        axis = [(i+.5)*h - (.25 if level else .5) for i in range(n)]
        p = level * n**3 * STRIDE
        for x, y, z in product(axis, repeat=3):
            if level or not refined or max(abs(x), abs(y), abs(z)) > .25:
                yield p, (x, y, z), h, level
            p += STRIDE


def check_stencil(data, n):
    # The 7-point operator and centered forces are directly observable here,
    # including cross-rank neighbors. Exclude all coarse/fine interfaces.
    h = .5/n
    offsets = (STRIDE*n*n, STRIDE*n, STRIDE)
    defect = source = grad = norm = 0.
    for i, j, k in product(range(1, n-1), repeat=3):
        p = (n**3 + (i*n + j)*n + k) * STRIDE
        rhs = 4*math.pi*h*h*data[p]
        lap = -6*data[p+1]
        for d, delta in enumerate(offsets):
            lo, hi = data[p+1-delta], data[p+1+delta]
            lap += lo + hi
            grad += ((lo - hi)/(2*h) - data[p+2+d])**2
            norm += data[p+2+d]**2
        defect += (lap - rhs)**2
        source += rhs*rhs
    require(source > 0 and norm > 0, "empty fine interior")
    residual = math.sqrt(defect/source)
    require(residual < 1.e-8 and math.sqrt(grad/norm) < 2.e-11,
            f"fine operator mismatch {residual} {math.sqrt(grad/norm)}")
    return residual


def check_composite(data, n):
    """Recover missing normal samples from forces, independently of the
    solver's interpolation. Use these to test the *unrestricted* equations
    and balance the four measured subface fluxes against each coarse face.
    Include all exterior faces and edges and both signs of every axis.
    """
    jumps = {}
    residual = rhs = dg = g2 = 0.
    cut = n//4
    steps = (STRIDE*n*n, STRIDE*n, STRIDE)
    for level in (0, 1):
        h = 1./(n << level)
        for x in product(range(n), repeat=3):
            def covered(y):
                return not level and all(cut <= a < 3*cut for a in y)
            if covered(x):
                continue
            p = level*n**3*STRIDE + sum(a*b for a, b in zip(x, steps))
            center = data[p+1]
            lap = 0.
            for d, step in enumerate(steps):
                g = data[p+2+d]
                values = []
                for sign in (-1, 1):
                    y = list(x)
                    y[d] += sign
                    outside = not 0 <= y[d] < n
                    if outside or covered(y):
                        # g = -(phi_plus-phi_minus)/(2h).
                        neighbor = data[p+1-sign*step] - sign*2*h*g
                        if level or not outside:
                            parent = [cut+a//2 for a in x] if level else y
                            key = (d, sign if level else -sign, *parent)
                            jumps.setdefault(key, []).append((level, (neighbor-center)*h))
                    else:
                        neighbor = data[p+1+sign*step]
                    values.append(neighbor)
                    lap += neighbor - center
                dg += ((values[0]-values[1])/(2*h)-g)**2
                g2 += g*g
            f = 4*math.pi*data[p]
            residual += (lap/h**2-f)**2*h**3
            rhs += f*f*h**3
    require(len(jumps) == 6*(n//2)**2, "missing composite interface")
    for key, faces in jumps.items():
        require(len(faces) == 5 and sum(l for l, _ in faces) == 4, f"bad face {key}")
        require(abs(math.fsum(v for _, v in faces)) < 2.e-12/n, f"flux mismatch {key}")
    require(rhs > 0 and g2 > 0, "vanishing source or force")
    error = math.sqrt(residual/rhs)
    require(error < 4.e-11 and math.sqrt(dg/g2) < 1.e-12, f"composite defect {error}")
    return error


def check_restriction(uniform, mixed, n):
    # The three prism sources are aligned on both meshes. The auxiliary
    # solve sees the same density, so restricting all finer leaves must
    # recover the uniform control, including its three force components.
    children = tuple(STRIDE*((a*n+b)*n+c) for a,b,c in product(range(2), repeat=3))
    for i, j, k in product(range(n), repeat=3):
        parent = STRIDE * ((i*n+j)*n+k)
        if all(n//4 <= t < 3*n//4 for t in (i, j, k)):
            a, b, c = (2*t - n//2 for t in (i, j, k))
            first = STRIDE * (n**3 + (a*n+b)*n+c)
            for d in range(5):
                mean = math.fsum(mixed[first+q+d] for q in children) / 8
                close(mean, uniform[parent+d], "restricted prism", 2.e-11, 2.e-13)
        else:
            for d in range(5):
                close(mixed[parent+d], uniform[parent+d], "coarse prism", 2.e-11, 2.e-13)


def length(v):
    return math.sqrt(sum(x*x for x in v))


def physics(label, data, n, refined, native, summary):
    norms = {"": [0.]*4, "coarse_": [0.]*4, "fine_": [0.]*4}
    paired = label.startswith("binary")
    force = [[0.]*3 for _ in range(2)]
    torque = [0.]*3
    mass = 0.
    if paired:
        axis, targets = binary(label)
        raw_mass = [0., 0.]
        raw_cells = {}
        for p, pos, h, _ in leaves(n, refined):
            raw = [0., 0.]
            for s, target in enumerate(targets):
                if target:
                    delta = tuple(v - a * (R if s == 0 else -2*R) for v, a in zip(pos, axis))
                    raw[s] = fraction(*delta, h, R, R)
            if any(raw):
                raw_cells[p] = raw
                for s in range(2):
                    raw_mass[s] += raw[s]*h**3
        scales = [m/v if m else 0. for m, v in zip(targets, raw_mass)]
    for p, pos, h, level in leaves(n, refined):
        dv = h**3
        raw, exact = reference(label, pos, h)
        rho, phi, gx, gy, gz = data[p:p+5]
        if paired:
            expected = 0.
            if p in raw_cells:
                for s in range(2):
                    density = raw_cells[p][s]*scales[s]
                    expected += density
                    for d, g in enumerate((gx, gy, gz)):
                        force[s][d] += dv*density*g
                for d in range(3):
                    j, k = (d+1)%3, (d+2)%3
                    torque[d] += dv*rho*(pos[j]*data[p+2+k] - pos[k]*data[p+2+j])
        else:
            expected = raw[0]
        close(rho, expected, "density", 5.e-10, 1.e-9)
        mass += dv*rho
        if not native or label != "gravity":
            for d in range(4):
                close(data[p+5+d], exact[d], "analytic field", 2.e-10, 2.e-11)
        regions = ["", "fine_" if level else "coarse_"]
        if label == "maclaurin_spheroid":
            regions.append("exterior_" if rho == 0 else "interior_" if rho == 1 else "surface_")
            if abs(pos[1]) < h:
                if abs(pos[0]) < h:
                    regions.append("polar_")
                if abs(pos[2]) < h:
                    regions.append("equatorial_")
        ep = dv*(phi-exact[0])**2
        eg = dv*((gx-exact[1])**2 + (gy-exact[2])**2 + (gz-exact[3])**2)
        np = dv*exact[0]**2
        ng = dv*sum(a*a for a in exact[1:])
        for key in regions:
            sums = norms.setdefault(key, [0.]*4)
            sums[0] += ep
            sums[1] += np
            sums[2] += eg
            sums[3] += ng
    if paired:
        target_mass = sum(targets)
        close(summary["net_force"], length([a+b for a,b in zip(*force)]), "net force", floor=5.e-10)
        close(summary["net_torque"], length(torque), "net torque", floor=5.e-10)
        if targets[1]:
            close(summary["force_exact"], PAIR_FORCE, "interaction")
            for s in range(2):
                err = length([f + (1-2*s)*PAIR_FORCE*x for f,x in zip(force[s],axis)]) / PAIR_FORCE
                close(summary[f"force{s+1}_relative_error"], err, "binary force")
                require(err < .16, f"binary force error {err}")
    elif label == "gravity":
        target_mass = sampled_mass(n, refined)
    elif label == "maclaurin_spheroid":
        target_mass = 4*math.pi*A*A*C/3
    else:
        target_mass = (8 if label.endswith("_cube") else 16) * R**3
    close(mass, target_mass, "integrated mass", 5.e-4 if label == "maclaurin_spheroid" else 2.e-11)
    if not native:
        close(summary["mass"], mass, "mass", 2.e-11)
        close(summary["grid_mass"], mass, "deposited mass", 2.e-11)
    for key, (ep, np, eg, ng) in norms.items():
        if native and key in ("coarse_", "fine_"):
            continue
        close(summary[key+"phi_relative_l2"], math.sqrt(ep/np) if np else 0., key+"phi")
        close(summary[key+"g_relative_l2"], math.sqrt(eg/ng) if ng else 0., key+"g")
    ep, np, eg, ng = norms[""]
    errors = math.sqrt(ep/np), math.sqrt(eg/ng)
    require(0 < errors[0] < .08 and 0 < errors[1] < .25, f"{label} field errors {errors}")
    return errors


def reports(output, labels, native):
    result = {}
    for line in output.splitlines():
        if not re.match(r"^(case=|problem=gravity mode=)", line):
            continue
        row = dict(token.split("=", 1) for token in line.split() if "=" in token)
        label = row.get("case", row.get("problem"))
        require(label in labels and label not in result, line)
        require(0 < int(row["cycles"]) <= 50, line)
        residual = float(row["residual"])
        require(0 < residual <= (1.01e-10 if native else 1.01e-11), line)
        result[label] = row
    require(set(result) == set(labels), f"missing reports {labels}\n{output}")
    return result


def check_case(args, root, case):
    launch = {1: args.one, 2: args.launcher, 3: args.three}
    labels = [case + suffix for suffix in CASES[case]]
    env = dict(os.environ, OCTOII_CUDA="0", OMP_NUM_THREADS="1", APEX_DISABLE="1")

    def run(name, sites, layout="patch", n=16, refined=True, silent=False, reject=None):
        native = layout is None
        folder = root / case / name
        folder.mkdir(parents=True)
        options = {"run.problem": case, "grid.cellsPerAxis": n, "grid.order": 2,
                   "run.mode": "multipole", "gravity.multipoleDegree": DEGREE,
                   "grid.boxLength": 1, "output.enabled": "false" if silent else "true"}
        if case == "gravity":
            options["initial.totalMass"] = MASS
        if not native:
            if args.composite:
                options["run.mode"] = "composite"
            options.update({"amr.levels": 1, "amr.ratio": 2, "amr.layout": layout,
                            "amr.threshold": .5 if refined else 2, "amr.partition": "level",
                            "amr.subcycle": "false", "amr.regridInterval": 0})
            if layout == "octree":
                options["amr.blockSize"] = 4
        cmd = shlex.split(launch[sites]) + [str(args.driver.resolve()), "--hpx:threads=1",
                                            "--hpx:use-process-mask"]
        if sites > 1:
            cmd += [f"--hpx:localities={sites}", "--hpx:ini=hpx.parcel.mpi.enable=1"]
            options["amr.distributed"] = "true"
        if reject:
            key, value, pattern = reject
            options[key] = value
        cmd += [f"--{key}={value}" for key, value in options.items()]
        proc = subprocess.run(cmd, cwd=folder, env=env, text=True, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, timeout=120)
        (folder / "run.log").write_text(" ".join(cmd) + "\n" + proc.stdout)
        files = set(folder.glob("*.csv"))
        if reject:
            require(proc.returncode > 0 and not files and re.search(pattern, proc.stdout, re.I)
                    and "phi_relative_l2=" not in proc.stdout, f"bad rejection {name}\n{proc.stdout}")
            print(case, name, "rejected", flush=True)
            return
        require(proc.returncode == 0, f"{name}\n{proc.stdout}")
        rows = reports(proc.stdout, labels, native)
        if silent:
            require(not files, f"unexpected output {files}")
            return rows
        result = {}
        for label in labels:
            if native:
                stem = "gravity_multipole" if case == "gravity" else label
                paths = ([folder / f"{stem}.csv"] if sites == 1 else
                         [folder / f"{stem}_rank{i}.csv" for i in range(sites)])
            else:
                paths = [folder / f"{label}_amr_rank{i}.csv" for i in range(sites)]
            require(files.issuperset(paths), f"{name} missing {set(paths)-files}")
            files.difference_update(paths)
            summary = rows[label]
            data = read_fields(paths, label, n, layout, refined, summary, args.composite)
            if name in ("native", "native2", "uniform", "patch1", "refine"):
                errors = physics(label, data, n, refined, native, summary)
                if not args.composite and name == "uniform" and case == "gravity_prism":
                    uniform[label] = data
                if name == "patch1":
                    if not args.composite and case == "gravity_prism":
                        check_restriction(uniform.pop(label), data, n)
                    baseline[label] = data
            else:
                # A canonical dense slot corresponds to one physical leaf.
                expected = baseline[label]
                require(len(data) == len(expected), name)
                for index, (a, b) in enumerate(zip(data, expected)):
                    if not math.isclose(a, b, rel_tol=2.e-9, abs_tol=2.e-10):
                        raise ValueError(f"{name} {label} field slot {index} got {a}, expected {b}")
                for key, value in patch[label].items():
                    if key.endswith("_relative_l2") or key.startswith(("net_", "force")) or \
                            key in ("mass", "grid_mass"):
                        close(summary[key], float(value), key, floor=5.e-10)
                errors = tuple(float(summary[k+"_relative_l2"]) for k in ("phi", "g"))
            defect = check_stencil(data, n) if refined else None
            if args.composite and refined:
                print(label, name, "composite_defect", check_composite(data, n), flush=True)
            print(label, name, "L2", *errors, "fine_defect", defect, "residual", summary["residual"],
                  "mass", summary.get("mass"), "remote", summary.get("remote_source"),
                  "bytes", summary.get("transfer_bytes"), "packets", summary.get("transfer_packets"),
                  flush=True)
            result[label] = summary
        require(not files, f"extra or replicated files {files}")
        return result

    uniform = {}
    baseline = {}
    run("native", 1, layout=None, refined=False)
    if case == "gravity":
        run("native2", 2, layout=None, refined=False)
    run("uniform", 1, refined=False)
    patch = run("patch1", 1)
    control = run("patch2", 2)
    run("patch3", 3)
    for sites in (1, 2, 3):
        run(f"octree{sites}", sites, "octree")
    require(run("silent", 2, silent=True) == control, "output mode changed summary")
    refined = run("refine", 3, "octree", n=32)
    if case == "gravity":
        bias = [abs(float(row[case]["mass"]) - MASS) for row in (patch, refined)]
        require(bias[1] < .35*bias[0], f"mixed midpoint mass failed refinement {bias}")
        print(case, "midpoint mass error", *bias, flush=True)
    for label in labels:
        for key in ("phi_relative_l2", "g_relative_l2"):
            before = float(patch[label][key])
            after = float(refined[label][key])
            require(0 < after < before, f"{label} {key} failed refinement {before} -> {after}")
            print(label, key, "ratio", before/after, flush=True)
    run("order", 2, reject=("grid.order", 4, r"order|AMR requires"))
    run("replica", 2, reject=("amr.distributed", "false", r"amr.distributed|localities"))
    run("interval", 1, reject=("output.interval", 1, r"output.interval|time stepping"))
    if case == "gravity":
        for key, value, pattern in (("grid.cellsPerAxis", 8, "width"),
                                    ("amr.levels", 2, "levels"),
                                    ("run.mode", "periodic", "multipole|mode"),
                                    ("gravity.solver", "fft", "multigrid"),
                                    ("amr.threshold", 0, "threshold"),
                                    ("amr.distributed", "true", "localities")):
            run(key, 1, reject=(key, value, pattern))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--one", default="")
    parser.add_argument("--launcher", required=True)
    parser.add_argument("--three", required=True)
    parser.add_argument("--case", choices=CASES)
    parser.add_argument("--composite", action="store_true")
    parser.add_argument("--artifacts", type=Path)
    args = parser.parse_args()

    def check(root):
        for case in ([args.case] if args.case else CASES):
            check_case(args, root, case)

    if args.artifacts:
        args.artifacts.mkdir(parents=True)
        check(args.artifacts)
    else:
        with tempfile.TemporaryDirectory(prefix="static_gravity_") as work:
            check(Path(work))


if __name__ == "__main__":
    main()
