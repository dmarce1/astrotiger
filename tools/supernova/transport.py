"""Spherical homologous Ni/Co transport and Arnett light curves. See TRANSPORT.md."""

from bisect import bisect_right
from dataclasses import dataclass
from math import ceil, exp, expm1, fsum, isclose, isfinite, pi, sqrt
from typing import Optional

from .. import physical_constants as pc

DAY = pc.DAY
C = pc.SPEED_OF_LIGHT
TAU_NI = 8.76 * DAY
TAU_CO = 111.4 * DAY
NUCLEI_PER_GRAM = pc.AVOGADRO / 56
MEV = pc.MEGA_ELECTRON_VOLT  # erg
SIGMA = pc.STEFAN_BOLTZMANN  # Stefan-Boltzmann, cgs
HC_OVER_K_ANGSTROM = pc.WAVENUMBER_TO_KELVIN * 1e8  # cm K to Angstrom K
GAMMA_NI = 1.73 * MEV * NUCLEI_PER_GRAM / TAU_NI
GAMMA_CO = 3.57 * MEV * NUCLEI_PER_GRAM / TAU_CO
POSITRON_CO = 0.12 * MEV * NUCLEI_PER_GRAM / TAU_CO


@dataclass(frozen=True)
class Epoch:
    """Instantaneous powers (erg/s), cgs photosphere, isotope masses and energy ledger."""

    day: float
    gamma: float
    positrons: float
    deposited: float
    escaped: float
    luminosity: float
    radius: Optional[float]
    temperature: Optional[float]
    ni56: float
    co56: float
    fe56: float
    generated_erg: float
    escaped_erg: float
    stored_erg: float
    radiated_erg: float
    work_erg: float


def _chain(t):
    # Bateman factors from initial Ni and Co. Retain newly made Co for t << tau_Ni.
    co = exp(-t / TAU_CO)
    made = -co * expm1(-t * (1 / TAU_NI - 1 / TAU_CO)) * TAU_CO / (TAU_CO - TAU_NI)
    return exp(-t / TAU_NI), made, co


def _iron_from_nickel(nickel, t, made):
    x = t / TAU_NI
    if x > .01:
        return nickel * max(0., -expm1(-x) - made)
    # The two O(x) fractions cancel at early times. Expand the Bateman
    # daughter directly as xy times the series in x and y through degree 5.
    # Since y/x < .08, the omitted terms are below 6e-17 in relative size.
    y = t / TAU_CO
    power = symmetric = 1.
    coefficient = series = .5
    for n in range(3, 8):
        power *= x
        symmetric = power + y * symmetric
        coefficient /= -n
        series += coefficient * symmetric
    return nickel * x * y * series


def shell_densities(edges, masses, isotopes, order=1):
    """Validate the velocity grid and inventories and return t^3 rho in cgs."""
    return _shell_grid(edges, masses, isotopes, order)[1]


def _shell_grid(edges, masses, isotopes, order):
    n = len(masses)
    if not n or len(edges) != n + 1 or len(isotopes) != n:
        raise ValueError("need one mass and isotope map per shell")
    if not isinstance(order, int) or order < 1:
        raise ValueError("order must be a positive integer")
    # Widen fixed-width array scalars once, before any shell or ray products.
    edges = list(map(float, edges))
    if edges[0] != 0 or not all(0 <= a < b < C for a, b in zip(edges, edges[1:])):
        raise ValueError("velocity boundaries must increase from zero and lie below c")
    if not all(isfinite(m) and m >= 0 for m in masses) or fsum(masses) <= 0:
        raise ValueError("require finite nonnegative shell masses and positive ejecta mass")
    rho = []
    for i, (m, composition) in enumerate(zip(masses, isotopes)):
        if not all(k.islower() and isfinite(x) and x >= 0 for k, x in composition.items()):
            raise ValueError("use lower-case isotope keys and nonnegative finite masses")
        if not isclose(fsum(composition.values()), m, rel_tol=1e-9):
            raise ValueError("isotope masses must sum to shell mass")
        a, b = edges[i], edges[i+1]
        rho.append(float(m) / ((4*pi/3) * (b-a) * (a*a + a*b + b*b)))
    return edges, rho  # physical density multiplied by t^3


def shell_velocity_moment(edges, masses):
    """Return 5/3 times the integrated squared speed for uniform shells."""
    # Cancel b-a analytically in (b**5-a**5)/(b**3-a**3).
    return fsum(m * (b*b + a*a - (a*b)**2 / (b*b + a*b + a*a))
                for m, a, b in zip(map(float, masses), map(float, edges), map(float, edges[1:])))


def _segments(edges, rho, order):
    """Integrate over projected annuli, one ray at a time. Positive z faces observer."""
    # Composite 3-point Gauss in normalized half-chord u. Area element
    # 2*pi*b db = -2*pi*(v_outer^2-v_inner^2)*u du, regular at tangencies.
    x = sqrt(0.6) / 2
    nodes = ((0.5-x, 5/18), (0.5, 4/9), (0.5+x, 5/18))
    for i, (a, b) in enumerate(zip(edges, edges[1:])):
        delta = (b-a) * (b+a)
        for panel in range(order):
            for node, weight in nodes:
                u = (panel + node) / order
                area = 2 * pi * delta * u * weight / order
                inner = 0.0
                chord2 = delta*u*u
                path = []
                for j in range(i, len(rho)):
                    top = edges[j+1]
                    outer = sqrt((top-b)*(top+b) + chord2)
                    if rho[j]:
                        # Adjacent radii can project to coincident endpoints.
                        # Rationalize outer-inner and keep the length separately.
                        base = edges[j]
                        length = outer if j == i else (top-base)*(top+base)/(outer+inner)
                        path.append((j, inner, outer, length))
                    inner = outer
                column = 0.0
                for sign, half in ((1, reversed(path)), (-1, path)):
                    for j, low, high, length in half:
                        left = low if sign == 1 else -high
                        yield j, area, left, length, column
                        column += length * rho[j]


def _sources(edges, rho, isotopes, order):
    # Normalize the quadrature volume per shell, preserving even thin-shell
    # inventories. Replay rays instead of storing a quadratic table of chords.
    volumes = [0.0] * len(rho)
    for i, area, _, length, _ in _segments(edges, rho, order):
        volumes[i] += area * length
    for i, area, low, length, column in _segments(edges, rho, order):
        ni, co = isotopes[i].get("ni56", 0.0), isotopes[i].get("co56", 0.0)
        if ni or co:
            fraction = area * length / volumes[i]
            # A solar mass fits in float32 grams, but its decay power in erg/s does not.
            yield float(ni)*fraction, float(co)*fraction, low, length, column, rho[i]


def _transmission(depth):
    """Average over emitters uniformly distributed along the segment."""
    return -expm1(-depth) / depth if depth else 1.0


def _escape(edges, rho, isotopes, order, kappa, times):
    # The same mass columns carry both initial source populations at every
    # epoch. Storage scales as shells + epochs, independent of the ray count.
    scales = [kappa / (t*t) for t in times]
    ni, co = [0.0] * len(times), [0.0] * len(times)
    for n, c, _, length, column, density in _sources(edges, rho, isotopes, order):
        thickness = density * length
        for i, scale in enumerate(scales):
            f = exp(-scale * column) * _transmission(scale * thickness)
            ni[i] += n * f
            co[i] += c * f
    return ni, co


def _photosphere(t, edges, rho, opacity):
    remaining = (2/3) * t*t / opacity
    for i in reversed(range(len(rho))):
        column = rho[i] * (edges[i+1] - edges[i])
        if column > remaining:
            return (edges[i+1] - remaining / rho[i]) * t
        remaining -= column
    return None


def light_curve(edges, masses, isotopes, days, *, kappa_gamma=0.025,
                kappa_optical=0.1, order=6, step_days=0.25):
    """Epochs since explosion. Input cm/s edges, g masses, isotope g maps and days."""
    edges, rho = _shell_grid(edges, masses, isotopes, order)
    if not (isfinite(kappa_gamma) and kappa_gamma >= 0
            and isfinite(kappa_optical) and kappa_optical > 0):
        raise ValueError("gamma opacity must be nonnegative and optical opacity positive")
    if not (isfinite(step_days) and step_days > 0):
        raise ValueError("step_days must be finite and positive")
    kappa_gamma, kappa_optical = float(kappa_gamma), float(kappa_optical)
    step_days = float(step_days)
    # Match mass and kinetic energy of the binned profile to a uniform sphere.
    v2 = shell_velocity_moment(edges, masses) / fsum(masses)
    diffusion2 = 9 * kappa_optical * fsum(masses) / (4 * pi**3 * C * sqrt(v2))
    nickel, cobalt, iron = (fsum(row.get(k, 0.0) for row in isotopes)
                            for k in ("ni56", "co56", "fe56"))
    # Compute transfer both at heating quadrature points and requested outputs.
    times, widths, t = [], [], 0.0
    for day in days:
        end = float(day) * DAY
        if not isfinite(end) or end <= t:
            raise ValueError("days must be positive and strictly increasing")
        steps = ceil((end - t) / (step_days * DAY))
        h = (end - t) / steps
        times.extend(t + (i+0.5)*h for i in range(steps))
        widths.extend([h] * steps)
        times.append(end)
        widths.append(0.0)
        t = end
    if not times:
        raise ValueError("supply at least one epoch")
    if kappa_gamma and (nickel or cobalt):
        escaped_ni, escaped_co = _escape(edges, rho, isotopes, order, kappa_gamma, times)
    generated = escaped = stored = radiated = work = 0.0
    epochs = []
    for i, (t, h) in enumerate(zip(times, widths)):
        en, made, ec = _chain(t)
        ni = nickel * en
        co = nickel * made + cobalt * ec
        gamma = GAMMA_NI * ni + GAMMA_CO * co
        positrons = POSITRON_CO * co
        leakage = gamma
        if kappa_gamma and gamma:
            leakage = ((GAMMA_NI * en + GAMMA_CO * made) * escaped_ni[i]
                       + GAMMA_CO * ec * escaped_co[i])
            leakage = min(leakage, gamma)  # transparent-limit summation roundoff
        heating = gamma - leakage + positrons
        if h:
            # Centered first-law discretization. Switch to fully implicit
            # loss terms when the midpoint update would have a negative gain.
            loss = h * (1/t + t/diffusion2)
            theta = 1.0 if i and loss > 2 else 0.5
            average = (stored + theta*h*heating) / (1 + theta*loss)
            work += h * average / t
            radiated += h * average * t / diffusion2
            stored = ((1 - (1-theta)*loss)*stored + h*heating) / (1 + theta*loss)
            generated += h * (gamma + positrons)
            escaped += h * leakage
        else:
            luminosity = stored * t / diffusion2
            r = _photosphere(t, edges, rho, kappa_optical)
            temp = (luminosity/(4*pi*SIGMA*r*r))**0.25 if r else None
            fe = iron - cobalt*expm1(-t/TAU_CO) + _iron_from_nickel(nickel, t, made)
            epochs.append(Epoch(t/DAY, gamma, positrons, heating, leakage, luminosity,
                                r, temp, ni, co, fe, generated, escaped, stored, radiated, work))
    return epochs


def spectrum(epoch, angstroms):
    """Planck continuum L_lambda in erg/s/Angstrom when tau=2/3 exists."""
    if epoch.temperature is None:
        raise ValueError("optically thin ejecta have no continuum photosphere")
    result = []
    for wave in angstroms:
        if not isfinite(wave) or wave <= 0:
            raise ValueError("wavelengths must be finite and positive")
        if not epoch.temperature:
            result.append(0.0)
            continue
        wave = float(wave)
        x = HC_OVER_K_ANGSTROM / (wave * epoch.temperature)
        result.append(epoch.luminosity * (15/pi**4) * x**4 / expm1(x) / wave
                      if x < 700 else 0.0)
    return result


def line_847(edges, masses, isotopes, day, kev_edges, *, order=32, kappa_line=0.069):
    """Direct Co-56 line photon luminosity (photons/s in each energy bin)."""
    edges, rho = _shell_grid(edges, masses, isotopes, order)
    t = float(day) * DAY
    if not (isfinite(t) and t > 0 and isfinite(kappa_line) and kappa_line >= 0):
        raise ValueError("require positive epoch and nonnegative line opacity")
    if len(kev_edges) < 2 or not all(0 < a < b and isfinite(b)
                                     for a, b in zip(kev_edges, kev_edges[1:])):
        raise ValueError("line energy boundaries must be positive and increasing")
    # Leising (2022), Appendix A. Map each bin to a slab in projected velocity.
    # Divide the energy offset so adjacent bins at line center stay distinct.
    v = [C * ((float(energy) - 847.0) / 847.0) for energy in kev_edges]
    photons = [0.0] * (len(v)-1)
    _, made, ec = _chain(t)
    scale = float(kappa_line) / (t*t)
    for n, c, low, length, column, density in _sources(edges, rho, isotopes, order):
        rate = (n*made + c*ec) * NUCLEI_PER_GRAM / TAU_CO / length
        j = max(0, bisect_right(v, low)-1)
        # Keep thin segments in local coordinates. For a receding segment
        # ending at zero, shifting by its full length loses narrow central bins.
        if low == -length:
            start, end, origin = low, 0., 0.
        else:
            start, end, origin = 0., length, low
        left = max(start, v[j] - origin)
        while j < len(photons) and left < end:
            right = min(end, v[j+1] - origin)
            width = right - left
            depth = scale * (column + (end-right)*density)
            photons[j] += rate * width * exp(-depth) * _transmission(scale*density*width)
            left = right
            j += 1
    return photons
