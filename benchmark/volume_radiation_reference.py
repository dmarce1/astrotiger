"""Uniform Cartesian L1 comparisons for gray radiation benchmarks.

reference() receives the solver's physical output columns, with H = F/c.
The line and point pulses compare enclosed energy integrated in radius.
Other metrics average over active cells. The sphere and bulb use point
samples at the cell centers. The slab references integrate over the x cells,
except the linearized mode, which uses the same center phase as the driver.
The transport solutions include closure error. The P1, diffusion and linear
predictions hold under the approximations indicated by their metric names.
"""

from pathlib import Path
import sys
from functools import lru_cache
from math import comb, erf

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


_C = pc.SPEED_OF_LIGHT
_KB = pc.BOLTZMANN
_AR = pc.RADIATION_CONSTANT


def _sphere(r, opacity):
    """Steady isotropic emitter, Murchikova et al. (2017), eqs. 29–30.

    https://arxiv.org/pdf/1701.07027#page=7
    Integrate intensity in angle, splitting at the limb. Repeated radii
    share the quadrature. The reference uses the physical intensity with
    no numerical flux-factor cap.
    """
    radius, index = np.unique(r, return_inverse=True)
    outside = radius >= 1
    rr = radius**2
    limb = np.sqrt(1 - 1 / np.maximum(1., rr))
    e = np.zeros_like(radius)
    h = np.zeros_like(radius)
    nodes, weights = np.polynomial.legendre.leggauss(64)
    for a, weight in zip(nodes, weights):
        t = (a + 1) * 0.5
        mu = limb + (1 - limb) * t**2
        z = radius * mu
        chord = np.sqrt(np.maximum(0., 1 - rr + z**2))
        over = -np.expm1(-opacity * np.where(outside, 2 * chord, chord + z))
        back = -np.expm1(-opacity * np.maximum(0., chord - z))
        scale = 0.5 * weight * (1 - limb) * t
        e += scale * (over + back)
        h += scale * mu * (over - back)
    return e[index], h[index]


def _radial(table, base, mode):
    x, y, z = (table[k] for k in ("x", "y", "z"))
    r = np.sqrt(x*x + y*y + z*z)
    if base == "emitting_sphere":
        e, h = _sphere(r, 7500. if mode == "opaque" else 8.)
        label = "transport_sphere"
    else:
        # Equilibrium sphere with a Gaussian isotropic luminosity of 0.01.
        s, idx = np.unique(r / 0.2, return_inverse=True)
        error = np.fromiter(map(erf, s), dtype=float, count=s.size)
        kernel = np.divide(error, s, out=np.full_like(s, 2 / np.sqrt(np.pi)), where=s > 0)
        e = 1 + 15 * 0.01 * kernel[idx] / (4 * np.pi * 0.2)
        enclosed = error - 2 / np.sqrt(np.pi) * s * np.exp(-s*s)
        h = np.divide(0.01 * enclosed[idx], 4 * np.pi * r*r,
                      out=np.zeros_like(r), where=r > 0)
        label = "diffusion_bulb"
    factor = np.divide(h, r, out=np.zeros_like(r), where=r > 0)
    error = np.sqrt(sum((table["H" + key] - factor * table[key])**2 for key in "xyz"))
    return {label + "_E_l1": float(np.mean(np.abs(table["E"] - e))),
            label + "_H_l1": float(np.mean(error))}


def _front(x, dx, elapsed):
    """Free-stream the initial boosted-isotropic M1 intensity exactly in x.

    The incident radiation is not a single beam. E and H come from the
    normalized (1 - beta*mu)^-4 law used for the initial angular closure.
    Integrate the shifted square's overlap with each cell over direction,
    splitting where an edge passes a cell face.
    """
    beta = 3 * 0.9 / (2 + np.sqrt(4 - 3 * 0.9**2))
    norm = (1 - beta**2)**3 / (1 + beta**2 / 3)
    nodes, weights = np.polynomial.legendre.leggauss(24)
    e, h = np.zeros_like(x), np.zeros_like(x)
    for i, center in enumerate(x):
        bounds = [center - dx/2, center + dx/2]
        cuts = [-1., 1.]
        if elapsed > 0:
            for edge in bounds:
                for jump in (0.25, 0.75):
                    a, b = edge - jump - elapsed, edge - jump + elapsed
                    cuts.extend((edge - jump - j) / elapsed
                                for j in range(int(np.floor(a)) + 1, int(np.ceil(b))))
        cuts.sort()
        for left, right in zip(cuts, cuts[1:]):
            mu = (left + right + nodes * (right - left)) / 2
            # A periodic primitive of the unit-height top-hat.
            def area(edge):
                u = edge - elapsed * mu - 0.25
                return 0.5 * np.floor(u) + np.minimum(u % 1, 0.5)

            fraction = (area(bounds[1]) - area(bounds[0])) / dx
            intensity = (1 - fraction) * 1.e-3 + fraction * norm / (1 - beta * mu)**4
            mass = weights * ((right - left) / 4) * intensity
            e[i] += np.sum(mass)
            h[i] += mu @ mass
    return e, h


def _su_olson(x, dx, time, ratio):
    """Linear transport in the reflecting half-slab.

    Su & Olson (1997), doi:10.1016/S0306-4549(96)00100-4, use spatial
    Fourier and temporal Laplace transforms. Mirror both walls here, giving
    the discrete cosine wavenumbers n*pi/L. With unit absorption and a
    material energy B, (s+1) B = E and E = K(B+S/s) for a step source S.
    K = <1/(1+R*s+i*k*mu)> = atan(k/(1+R*s))/k, with R = c/c_hat.
    The numerical inverse is the Euler-accelerated Fourier series from
    https://www.columbia.edu/~ww2040/FourierSeries1992.pdf#page=44 .
    """
    length = 30.
    modes = max(2048, 16 * x.size)
    k = np.arange(1, modes + 1) * (np.pi / length)
    source = (2 / length) * np.sin(0.5*k) / k * np.sinc(0.5 * dx * k / np.pi)

    def step(t):
        if t <= 0:
            return np.zeros((2, x.size))
        # Handle the constant mode analytically, including the initial
        # response of the initially unheated material.
        lag = -np.expm1(-(1 + ratio) * t / ratio)
        mean = np.array([t + lag / (1 + ratio), t - ratio * lag / (1 + ratio)])
        mean *= 0.5 / (length * (1 + ratio))
        # Euler weighted mean of partial sums n through n+m.
        a, n, m = 22., 48, 32
        tail = np.array([comb(m, j) / 2**m for j in range(m + 1)])
        weights = np.r_[0.5, np.ones(n - 1), np.cumsum(tail[::-1])[::-1]]
        coeff = np.zeros((2, modes))
        for j, w in enumerate(weights):
            s = (a/2 + 1j * np.pi * j) / t
            kernel = np.arctan(k / (1 + ratio*s)) / k
            material = kernel / (s * (1 + s - kernel))
            factor = (-1)**j * w
            coeff[0] += factor * ((1 + s) * material).real
            coeff[1] += factor * material.real
        coeff *= source * np.exp(a / 2) / t
        profile = np.empty((2, x.size))
        for start in range(0, x.size, 64):
            sel = slice(start, start + 64)
            profile[:, sel] = mean[:, None] + coeff @ np.cos(k[:, None] * x[sel])
        return profile

    return 1e-10 + step(time) - step(time - 10)


def _wave_speed(rank, ratio, thick):
    """Continue the right-going eigenvalue of radtest::Wave from zero radiation."""
    k = 2 * np.pi
    pressure, gamma = .01, 5/3
    chi = 10. if thick else .01
    background = pressure * (10 if thick else 1)
    z = np.sqrt(gamma * pressure)
    # State order is fractional density, beta, gas pressure, E, H, P, Q.
    for e in np.linspace(0., background, 33)[1:]:
        a = np.zeros((4 + rank, 4 + rank), complex)
        a[0, 1] = -1j * k
        a[1, 1:3] = -4 * e * chi / 3, -1j * k
        a[1, 4] = chi
        a[2, :4] = (gamma - 1) * chi * np.array([4*e, 0., -4*e/pressure, 1.])
        a[2, 1] = -1j * k * gamma * pressure
        for j in range(rank + 1):
            row = a[3 + j]
            row[3 + j] = -chi
            if j % 2:
                row[1] = 4 * e * chi / (j + 2)
            else:
                row[0] = -4 * e * chi / (j + 1)
                row[2] = -row[0] / pressure
            if j < rank:
                row[4 + j] = -1j * k
            elif rank == 1:
                row[3] = -1j * k / 3
            elif rank == 2:
                row[4] = -1j * k * 0.6
            else:
                row[5], row[3] = -1j * k * 6/7, 1j * k * 3/35
            row /= ratio
        roots = np.linalg.eigvals(a) / (-1j * k)
        z = roots[np.argmin(np.abs(roots - z))]
    if not (z.real > 0 and z.imag < 1.e-12):
        raise ValueError("Could not follow the right-going acoustic branch")
    return z


def _crossing(x, y, z, h, time, one_beam):
    """Exact cell averages for the finite square apertures in the 3D strip.

    Jiang, Stone & Davis (2014), §5.4, https://arxiv.org/pdf/1403.6126#page=10 .
    At 45 degrees, x minus/plus y is constant modulo the unit period.
    Clip each y interval at the advancing front before integrating the
    diagonal strip's overlap. The z window factors out of that area.
    """
    speed = np.sqrt(.5)
    extent = np.clip(speed * time - (y - h/2), 0, h)
    mid = y + (extent - h) / 2
    window = np.clip((.05 + h/2 - np.abs(z - .5)) / h, 0, min(1., .1/h))

    def area(t):
        # Area x'+y' <= t in the rectangle [0,h] x [0,extent].
        t = np.clip(t, 0, h + extent)
        return .5 * (t*t - np.maximum(0, t-h)**2 - np.maximum(0, t-extent)**2)

    def beam(center, sign):
        d = (x - center - sign*mid + .5) % 1 - .5
        edge = .5 * (h + extent) - np.abs(d)
        return window * (area(edge + .05) - area(edge - .05)) / (h*h)

    up = beam(.25, 1)
    down = 0 if one_beam else beam(.75, -1)
    return up + down, speed * (up - down), speed * (up + down)


def _transmission(x, y, z, c, s, time, quadrature):
    """Unit incident ray in the passive cloud of radiation_plane.hpp.

    Trace to the first illuminated wall. Integrate the background opacity
    1 over the whole path and the excess along the same characteristic.
    Completing the square in the ellipsoidal coordinate confines the
    quadrature to where the excess exceeds double precision roundoff.
    """
    distance = (x + .5) / c
    if s:
        distance = np.minimum(distance, (.3 + np.sign(s)*y) / abs(s))
    curvature = c*c / .01 + s*s / .0036
    closest = (c*x / .01 + s*y / .0036) / curvature
    radius2 = (x - c*closest)**2 / .01 + ((y - s*closest)**2 + z*z) / .0036
    span = np.sqrt(np.maximum(0., 5 - radius2) / curvature)
    left = np.maximum(0., closest - span)
    right = np.minimum(distance, closest + span)
    active = (left < right) & (distance <= time)
    depth = distance.copy()
    nodes, weights = quadrature
    half = .5 * (right[active] - left[active])
    middle = left[active] - closest[active] + half
    q = radius2[active, None] + curvature * (middle[:, None] + half[:, None] * nodes)**2
    rho = 1 + 9 / (1 + np.exp(10 * (q - 1)))
    depth[active] += half * np.sum(weights * (rho**5.5 - 1), axis=1)
    return np.where(distance <= time, np.exp(-depth), 0.)


def _rays(base, width, time, table, mode):
    """Domain means of absolute energy error and Euclidean H error.

    The passive 3D shadow is the absorbing-only variant of Jiang, Stone &
    Davis (2014), §5.8, https://arxiv.org/pdf/1403.6126#page=14 .
    It is sampled at cell centers. Each incoming direction contributes
    exp(-optical depth) after its light front reaches the sample.
    """
    crossing = base == "crossing_beams"
    single = base == "single_shadow"
    angle = np.deg2rad(0 if single else 14)
    c, s = np.cos(angle), np.sin(angle)
    rule = None if crossing else np.polynomial.legendre.leggauss(128)
    e_error = h_error = 0.
    for start in range(0, len(table), 8192):
        cells = table[start:start+8192]
        x, y, z = (cells[key] for key in "xyz")
        if crossing:
            e, hx, hy = _crossing(x, y, z, 1 / width, time, mode == "one_beam")
        else:
            up = _transmission(x, y, z, c, s, time, rule)
            down = 0 if single else _transmission(x, y, z, c, -s, time, rule)
            e, hx, hy = up + down, c * (up + down), s * (up - down)
        e_error += np.sum(np.abs(cells["E"] - e))
        h_error += np.sum(np.sqrt((cells["Hx"] - hx)**2 + (cells["Hy"] - hy)**2
                                  + cells["Hz"]**2))
    return {"ray_E_l1": float(e_error / len(table)), "ray_H_l1": float(h_error / len(table))}


def _point_enclosed(radii):
    """Unit-time point-source CDF up to the *left* limit at radius one.

    Bennett & McClarren, Eqs. 8 and 41, https://arxiv.org/pdf/2205.15783#page=10 .
    Use the unprojected counterpart of literature_suite/line_reference.py.
    For a sphere the tail contains each whole layer s > r, so the measure
    is s ds with no cylindrical projection factor. The ballistic fraction
    exp(-1) is an atom at r = 1 and is added separately in _pulse_error.
    """
    x, w = np.polynomial.legendre.leggauss(96)
    u, wu = (x + 1) * np.pi / 2, w * np.pi / 2
    sn, cs = np.sin(u / 2), np.cos(u / 2)
    tan = np.tan(u / 2)
    weight = wu * (1 + tan*tan) / (8 * np.pi)
    layer = .5 * wu * sn * cs
    result = np.empty_like(radii)
    for i, r in enumerate(radii):
        a = (1 - r) * (1 + r)
        if a == 0:
            result[i] = 1 - np.exp(-1.)
            continue
        # s² = r² + (1-r²) sin²(u/2), b = 1-s². Avoid cancellation at s=1.
        s = np.sqrt(r*r + a * sn**2)
        b = a * cs**2
        z = s[:, None] + 1j * tan
        log = 2 * np.log1p(s) - np.log(b)
        xi = (log[:, None] + 1j * u) / z
        integrand = z * xi**3 * np.exp(.5 * b[:, None] * xi)
        kernel = log + b * np.sum(integrand.real * weight, axis=1)
        result[i] = 1 - np.exp(-1.) * (1 + a * (layer @ kernel))
        if r == 0:
            second = np.exp(-1.) * (1 + layer @ (kernel * s*s))
            if max(abs(result[i]), abs(second - 2 / np.e)) > 2.e-7:
                raise ValueError("Point quadrature failed mass or second-moment check")
    return result


@lru_cache(maxsize=2)
def _pulse_profile(point):
    # Concentrate samples at the singular light front. Store only the two
    # unit-time transport profiles and reuse them across grids and closures.
    radii = np.sin(np.linspace(0., np.pi / 2, 513))
    radii[-1] = 1.
    if point:
        enclosed = _point_enclosed(radii)
    else:
        if __package__:
            from .literature_suite.line_reference import reference as line_enclosed
        else:
            from literature_suite.line_reference import reference as line_enclosed
        enclosed = line_enclosed(radii)
    enclosed[0] = 0.
    return radii, enclosed


def _pulse_error(point, width, table):
    """Integrate |numerical - transport enclosed energy| out to the box corner.

    Assign cell energy to its center radius, cylindrical for the line and
    spherical for the point. This is the one-dimensional W1 formula for
    equal mass (https://doi.org/10.1137/1118101). Keep any boundary leakage
    in the discrepancy, so in general this is a finite-interval CDF error.
    """
    h = 4 / width
    dim = 3 if point else 2
    # Squared radii are integers in units of half a mesh spacing squared.
    energy = np.zeros(dim * (width - 1)**2 + 1)
    for start in range(0, len(table), 65536):
        cells = table[start:start+65536]
        r2 = sum(cells[key]**2 for key in "xyz"[:dim])
        shell = np.rint(r2 * (4 / (h*h))).astype(int)
        energy += np.bincount(shell, cells["E"], minlength=energy.size)
    index = np.flatnonzero(energy)
    radius = (.5 * h) * np.sqrt(index)
    measured = np.r_[0., np.cumsum(energy[index]) * h**3]
    knots, exact = _pulse_profile(point)
    # Integrate the piecewise-linear reference against the step CDF. Both
    # sets of breakpoints participate, including both sides of the front.
    grid = np.union1d(np.r_[radius, 2 * np.sqrt(dim)], knots)
    target = np.interp(grid, knots, exact)
    value = measured[np.searchsorted(radius, grid[:-1], side="right")]
    first = value - np.where(grid[:-1] >= 1, 1., target[:-1])
    last = value - np.where(grid[1:] > 1, 1., target[1:])
    area = .5 * (np.abs(first) + np.abs(last))
    cross = first * last < 0
    area[cross] = .25 * (first[cross]**2 + last[cross]**2) / area[cross]
    return {"transport_cdf_l1": float(np.diff(grid) @ area)}


def reference(base, rank, width, time, table, *, ratio=1.0, mode=""):
    """Return named scalar errors for one run, or {} without a reference.

    base excludes _3d and _mN. time is the run's physical end time, ratio is
    c/c_hat and table is a flat NumPy structured array with CSV column names.
    The front, acoustic and pressure errors are dimensionless, normalized
    respectively by the hot energy, input density amplitude and total pressure.
    Unit scattering pulse profiles apply only at time / ratio = 1.
    """
    elapsed = time / ratio
    if base in ("crossing_beams", "single_shadow", "double_shadow"):
        return _rays(base, width, elapsed, table, mode)
    if base in ("line_source", "point_source"):
        if abs(elapsed - 1) > 1.e-12:
            return {}
        return _pulse_error(base == "point_source", width, table)
    if base in ("emitting_sphere", "equilibrium_sphere"):
        return _radial(table, base, mode)
    if base not in ("gaussian_pulse", "radiation_front", "su_olson",
                    "pressure_tube", "radiative_acoustic"):
        return {}
    x, index = np.unique(table["x"], return_inverse=True)
    if x.size != width:
        raise ValueError("Expected one x coordinate per Cartesian plane")

    def l1(key, target):
        return float(np.mean(np.abs(table[key] - target[index])))

    if base == "su_olson":
        e, material = _su_olson(x, 30. / width, time, ratio)
        return {"transport_su_olson_E_l1": l1("E", e),
                "transport_su_olson_material_l1": l1("gas_energy", material)}
    if base == "pressure_tube":
        # Wibking & Krumholz (2022), eqs. 59–60. The steady diffusion
        # prediction is constant p + Pxx. Derive M1 Pxx only for M1.
        t0 = 2.75e7
        total = _KB / (2.33 * pc.HYDROGEN_MASS) * t0 + _AR * t0**4 / 3
        kinetic = .5 * table["rho"] * sum(table[v]**2 for v in ("vx", "vy", "vz"))
        pressure = (table["gas_energy"] - kinetic) * (2/3)
        if rank == 1:
            e = table["E"]
            f2 = sum((table[h] / e)**2 for h in ("Hx", "Hy", "Hz"))
            w = (2 + np.sqrt(4 - 3 * f2)) / 3
            pxx = e * (w - 1 + (table["Hx"] / e)**2 / w)
        else:
            pxx = table["Pxx"]
        return {"diffusion_tube_Ptot_rel_l1": float(np.mean(np.abs((pressure + pxx) / total - 1)))}
    if base == "radiative_acoustic":
        z = _wave_speed(rank, ratio, mode == "thick")
        prediction = np.exp(2j * np.pi * (x - z * time)).real
        background = _AR * 1e28 / ((_C**2) * (0.1 if mode == "thick" else 0.01))
        signal = (table["rho"] / background - 1) * 1e6
        return {"linear_wave_rho_scaled_l1": float(np.mean(np.abs(signal - prediction[index])))}

    if base == "radiation_front":
        e, h = _front(x, 1. / width, elapsed)
        # Default length unit 1 cm. The front's dimensionless energy scale
        # uses a_R in code units, as does the original 1D initial condition.
        hot = _AR * pc.GRAVITATIONAL_CONSTANT / _C**4 * 5000.**4
        return {"kinetic_front_E_scaled_l1": l1("E", hot*e) / hot,
                "kinetic_front_Hx_scaled_l1": l1("Hx", hot*h) / hot}

    # GaussianPulse, solving P1 with isotropic scattering chi=5. This is a
    # linear comparison for M1/M2/M3, not their exact time-dependent solution.
    sigma = 0.05
    j = np.arange(1, 29)
    k = j * 2 * np.pi
    omega = np.sqrt(k*k / 3 - 2.5**2)
    coeff = (2 * sigma * np.sqrt(2*np.pi) * np.exp(-0.5*(sigma*k)**2 - 2.5*elapsed)
             * np.sinc(j / width))
    phase = k[:, None] * (x - .5)
    sine = np.sin(omega * elapsed) / omega
    e = (1.e-4 + sigma * np.sqrt(2*np.pi)
         + (coeff * (np.cos(omega * elapsed) + 2.5*sine)) @ np.cos(phase))
    h = (coeff * k * sine / 3) @ np.sin(phase)
    return {"p1_pulse_E_l1": l1("E", e), "p1_pulse_Hx_l1": l1("Hx", h)}
