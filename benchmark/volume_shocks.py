"""Cell-average density references for OctoII's stationary Euler cube.

Run sod_3d at t=0.06 and sedov_3d at t=0.01 with --amr.levels=0,
--output.enabled=true and --checkpoint.interval=100000 in clean run
directories. Both Newtonian problems use gamma = 5/3 on the unit cube.

The periodic Sod solution consists of two reflected Riemann problems until
the fronts interact. We match the left expansion and right shock at a common
pressure following Ketcheson, LeVeque & del Razo, "Euler equations of gas
dynamics", https://faculty.washington.edu/rjl/riemann_book/Euler_equations.html

For Sedov we evaluate the spherical, uniform-density solution in Kamm (2000),
sections 2 and 3, https://cococubed.com/papers/kamm_2000.pdf . This is a
strong-shock comparison. The reference assumes a point explosion of unit
energy into cold gas of unit density. OctoII heats the eight central
cells and starts at pressure 1e-4 (include/hydro_problems.hpp). Thus both
finite source size and ambient pressure contribute to the reported error.

For radial cell averages we follow the divergence theorem approach of
Petkova, Laibe & Bonnell (2018), https://arxiv.org/abs/1710.07108 . Here
the enclosed mass comes from Sedov similarity and the face integrals use
Gauss quadrature on the portion of each face inside the shock.
"""

import math
from pathlib import Path

import h5py
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq


_GAMMA = 5 / 3


def _density(name, width, time, directory):
    # checkpointTransfer in include/amr_io.hpp writes consecutive patches,
    # one row per DG mode. Box::flatten varies z fastest inside each patch.
    paths = list(directory.glob(f"{name}.*.chk.h5"))
    if not paths:
        raise FileNotFoundError(f"No {name} checkpoint in {directory}")
    path = max(paths, key=lambda p: int(p.name.split(".")[1]))
    with h5py.File(path, "r") as file:
        a = file.attrs
        # Archived runs predate the OctoII checkpoint name.
        version_key = "octoII_amr_version"
        if version_key not in a:
            version_key = "astro" "tiger_amr_version"
        if (a[version_key] != 2 or "srhd" in a or a["dimensions"] != 3
                or a["base_width"] != width or a["max_level"] != 0
                or not math.isclose(a["gamma"], _GAMMA, rel_tol=1e-14)
                or not math.isclose(a["time"], time, rel_tol=1e-12)):
            raise ValueError(f"{path} does not match the requested fixed Euler mesh and time")
        data = file["rho"]
        patches = file["patches"][:]
        if (data.ndim != 2 or data.shape[1] != width**3
                or patches.shape != (a["patch_count"], 7)):
            raise ValueError(f"Unexpected density or patch shape in {path}")
        cube = np.full((width,) * 3, np.nan)
        start = 0
        for level, x, y, z, X, Y, Z in patches:
            if level or not (0 <= x < X <= width and 0 <= y < Y <= width and 0 <= z < Z <= width):
                raise ValueError(f"Invalid level-zero patch in {path}")
            patch = cube[x:X, y:Y, z:Z]
            stop = start + patch.size
            patch[:] = data[0, start:stop].reshape(patch.shape)
            start = stop
        # A finite full cube with exactly width**3 samples also rules out overlap.
        if start != width**3 or not np.isfinite(cube).all() or cube.min() <= 0:
            raise ValueError(f"Incomplete mesh or invalid density in {path}")
    return cube


def _sod(width, time):
    """Integrate the x=1/4 Riemann problem, then reflect about x=1/2."""
    g = _GAMMA
    a = math.sqrt(g)  # rho_L = p_L = 1, both velocities zero
    rho_r, p_r = .125, .1
    b = (g - 1) / (g + 1)

    def expansion(p):
        return 2 * a / (g - 1) * (1 - p**((g - 1) / (2 * g)))

    def shock(p):
        return (p - p_r) * math.sqrt(2 / ((g + 1) * rho_r * (p + b * p_r)))

    p = brentq(lambda p: expansion(p) - shock(p), p_r, 1., xtol=1e-14)
    u = expansion(p)
    head = .25 - a * time
    tail = .25 + (u - a * p**((g - 1) / (2 * g))) * time
    contact = .25 + u * time
    front = .25 + time * math.sqrt((g + 1) * (p + b * p_r) / (2 * rho_r))
    if head < 0 or front > .5:
        raise ValueError("Periodic Sod fronts have interacted")

    # Cumulative mass at each edge. Inside the fan the sound speed ratio
    # is affine in x and the density is its 2/(gamma-1) power.
    x = np.arange(width // 2 + 1) / width
    ratio = 1 - b * np.clip(x - head, 0, tail - head) / (a * time)
    mass = np.minimum(x, head) + a * time * (1 - ratio**(1 / b))
    mass += p**(1 / g) * np.clip(x - tail, 0, contact - tail)
    mass += rho_r * (p + b * p_r) / (b * p + p_r) * np.clip(x - contact, 0, front - contact)
    mass += rho_r * np.maximum(x - front, 0)
    left = width * np.diff(mass)
    return np.concatenate((left, left[::-1]))[:, None, None]


def _similarity():
    """Return the shock coefficient and the radial primitive of rho - 1."""
    # Kamm (29)-(47) with j=3, omega=0, gamma=5/3. Tabulate in
    # s = x2**(1/13), which removes the fractional powers at the origin.
    s = np.linspace(0, 1, 4097)
    x2 = s**13
    x1, x3, x4 = (4 + x2) / 5, (13 - 3 * x2) / 10, (8 - 3 * x2) / 5
    r = s**2 * x1**(-2 / 5) * x3**(-82 / 195)  # r/R
    rho = 4 * s**9 * x3**(82 / 13) * x4**-6
    # Velocity in R/t and pressure in rho_ambient*(R/t)^2, Kamm (13)-(16).
    v = .3 * x1 * r
    p = .12 * x1**(6 / 5) * x3**(82 / 15) * x4**-5
    energy = 4 * np.pi * r**2 * (.5 * rho * v**2 + p / (_GAMMA - 1))
    alpha = CubicSpline(r, energy).integrate(0, 1)  # E = alpha * R^5/t^2
    # Continuity gives mean density inside r as rho * (1 - v/(0.4*r)).
    # Thus div[x q(|x|/R)] = rho - 1. The primitive q vanishes at the
    # shock and outside it, so the face integral has no discontinuity.
    q = (rho * (1 - .75 * x1) - 1) / 3
    return alpha**(-1 / 5), CubicSpline(r, q)


def _sedov(width, time):
    """Integrate in the positive octant, in grid-cell units."""
    beta, primitive = _similarity()
    radius = width * beta * time**.4
    if radius > width / 2:
        raise ValueError("Sedov shock has reached the periodic boundary")
    n = math.ceil(radius)
    faces = np.zeros((n + 1, n, n))
    nodes, weights = np.polynomial.legendre.leggauss(16)
    nodes, weights = (nodes + 1) / 2, weights / 2
    # Reuse x faces for all three directions by symmetry. Split the y
    # interval where the sphere starts and stops clipping the z interval.
    for i in range(1, n):
        disk = radius**2 - i**2
        for j in range(math.ceil(math.sqrt(disk))):
            k = np.arange(math.ceil(math.sqrt(disk - j*j)))[:, None]
            split = np.clip(np.sqrt(np.maximum(0, disk - (k + 1)**2)), j, j + 1)
            end = np.minimum(j + 1, np.sqrt(disk - k**2))
            for lo, hi in ((j, split), (split, end)):
                dy = hi - lo
                y = lo + dy * nodes
                dz = np.clip(np.sqrt(np.maximum(0, disk - y**2)) - k, 0, 1)
                z = k[..., None] + dz[..., None] * nodes
                r = np.sqrt((i**2 + y**2)[..., None] + z**2)
                integral = np.sum(primitive(r / radius) * weights, axis=2)
                faces[i, j, :len(k)] += i * np.sum(integral * dz * dy * weights, axis=1)
    d = np.diff(faces, axis=0)
    return d + d.transpose(1, 2, 0) + d.transpose(2, 0, 1)


def reference(name: str, width: int, time: float, directory: Path) -> float:
    """Return the unit-volume L1 difference of density means over every cell."""
    if name not in ("sod_3d", "sedov_3d") or width < 4 or width % (4 if name == "sod_3d" else 2):
        raise ValueError(f"Unsupported shock or mesh: {name} N={width}")
    if not (time > 0 and math.isfinite(time)):
        raise ValueError("A finite positive time is required")
    rho = _density(name, width, time, directory)
    if name == "sod_3d":
        rho -= _sod(width, time)
    else:
        excess = _sedov(width, time)
        rho -= 1
        # Reflect only the reference. Retain all numerical asymmetries.
        mid, n = width // 2, len(excess)
        sides = ((slice(mid - n, mid), slice(None, None, -1)),
                 (slice(mid, mid + n), slice(None)))
        for x, i in sides:
            for y, j in sides:
                for z, k in sides:
                    rho[x, y, z] -= excess[i, j, k]
    np.abs(rho, out=rho)
    return float(rho.mean())
