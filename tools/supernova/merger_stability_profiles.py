"""Isolated Double_Det profiles and conservative radial resolution controls (cgs)."""

from dataclasses import dataclass
from math import fsum, isclose, isfinite, pi, sqrt
from numbers import Real

from .. import physical_constants as pc

SUN = pc.SOLAR_MASS
G = pc.GRAVITATIONAL_CONSTANT


@dataclass(frozen=True)
class Zone:
    outer: float
    rho: float
    temperature: float
    he: float


def volume(inner, outer):
    return 4 * pi / 3 * (outer - inner) * (outer**2 + outer * inner + inner**2)


def read_profile(path, mass_solar):
    """The driver writes outer face radii and enclosed mass, surface first."""
    with path.open() as stream:
        if next(stream, '').split() != 'zone radius_cm mass rho temperature he4 c12 o16'.split():
            raise ValueError(f'Unexpected DWD profile columns in {path}')
        rows = [tuple(map(float, line.split())) for line in stream]
    result = []
    radius = mass = helium = 0.
    for i, row in enumerate(reversed(rows)):
        zone, r, m, rho, temp, he, c, o = row
        if not (all(map(isfinite, row)) and zone == len(rows) - i and r > radius
                and m > mass and rho > 0 and temp > 0 and he in (0, 1)
                and c == o == .5 * (1 - he) and (not helium or he)
                and isclose(volume(radius, r) * rho / SUN, m - mass,
                            rel_tol=1.e-8, abs_tol=1.e-14)):
            raise ValueError(f'Invalid Double_Det zone {zone} in {path}')
        result.append(Zone(r, rho, temp, he))
        helium += he * (m - mass)
        radius, mass = r, m
    if abs(mass - mass_solar) > 1.e-10 or abs(helium - .01) > 1.e-10:
        raise ValueError(f'Wrong mass or helium inventory in {path}')
    return result


def shells(zones):
    inner = 0.
    for z in zones:
        yield inner, z, z.rho * volume(inner, z.outer)
        inner = z.outer


def _grid_scalar(value):
    if not isinstance(value, Real):
        raise ValueError('Expected a real scalar for the radial grid')
    # NumPy item() widens float32 to a Python float and preserves long double.
    return value.item() if hasattr(value, 'item') else value


def remap(zones, dx, phase=0.):
    """Integrate piecewise constant density, partial density and rho*T.

    The outermost cell includes vacuum up to its grid face. Subsequent
    subdivision sees the diluted parent state, not the discarded gradient.
    """
    dx, phase = _grid_scalar(dx), _grid_scalar(phase)
    if not (0 < dx < float('inf') and 0 <= phase < 1):
        raise ValueError('Invalid radial spacing or phase')
    result = []
    left = inner = 0.
    k = 0
    while k < len(zones):
        right = dx * (len(result) + (phase or 1.))
        mass = helium = thermal = 0.
        while k < len(zones) and inner < right:
            z = zones[k]
            edge = min(right, z.outer)
            dm = volume(inner, edge) * z.rho
            mass += dm
            helium += dm * z.he
            thermal += dm * z.temperature
            inner = edge
            k += edge == z.outer
        result.append(Zone(right, mass / volume(left, right), thermal / mass, helium / mass))
        left = right
    return result


def inventory(zones):
    rich = [(inner, z) for inner, z, _ in shells(zones) if z.he > .5 and z.rho >= 1]
    return dict(mass_g=fsum(dm for _, _, dm in shells(zones)),
                helium_g=fsum(dm * z.he for _, z, dm in shells(zones)),
                rich_helium_g=fsum(dm * z.he for _, z, dm in shells(zones)
                                   if z.he > .5 and z.rho >= 1),
                rich_depth_cm=fsum(z.outer - inner for inner, z in rich),
                base_cm=rich[0][0] if rich else None,
                base_rho=rich[0][1].rho if rich else None,
                base_K=rich[0][1].temperature if rich else None,
                peak_K=max(z.temperature for z in zones))


def shell_gravity_error(source, gravity):
    """Relative monopole force error at the original helium zone faces."""
    g = iter(shells(gravity))
    lo, cell, dm = next(g)
    enclosed = approx = worst = 0.
    for inner, z, mass in shells(source):
        if z.he:
            while cell.outer < inner:
                approx += dm
                lo, cell, dm = next(g)
            estimate = approx + volume(lo, inner) * cell.rho
            # At a common radius the G/r^2 factors cancel.
            worst = max(worst, abs(estimate / enclosed - 1))
        enclosed += mass
    return worst


def resolution_study(zones, length=8.e9, widths=(64, 128, 256, 512, 1024)):
    """Hold the input star fixed. Vary radial hydro and gravity sampling separately."""
    length = _grid_scalar(length)
    if not (2 * zones[-1].outer < length < float('inf')):
        raise ValueError('The radial control requires a box containing the star')
    original = inventory(zones)
    original['radius_cm'] = zones[-1].outer
    original['dynamical_s'] = sqrt(zones[-1].outer**3 / (G * original['mass_g']))
    hydro, gravity = [], []
    for n in widths:
        dx = length / n
        direct = remap(zones, dx)
        gravity.append(dict(dx_cm=dx, max_shell_dg_over_g=shell_gravity_error(zones, direct)))
        for method, mapped in [('direct', direct), ('half_cell_shift', remap(zones, dx, .5)),
                               ('prolonged', remap(remap(zones, 2 * dx), dx))]:
            data = inventory(mapped)
            for key in ('mass_g', 'helium_g'):
                if not isclose(data[key], original[key], rel_tol=1.e-12):
                    raise ValueError(f'Radial projection changed {key}')
            hydro.append(dict(dx_cm=dx, method=method, **data))
    return dict(isolated=original, radial_length_cm=length, radial_hydro=hydro, radial_gravity=gravity)
