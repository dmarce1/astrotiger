"""Transport references for the planar radiation cases at their default times."""
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from literature_suite.line_reference import reference as line_enclosed
from volume_radiation_reference import _crossing, _transmission


def rays(base, n, table, order):
    """Cell averages of E, Fx and Fy in the solver's row order at full light speed."""
    dx = 1 / n
    if base == "crossing_beams":
        # At t=6 both rays fill the strip in y. Remove the separable z
        # aperture factor from the exact 3D cell average at its midplane.
        fields = _crossing(table["x"], table["y"], .5, dx, 6., False)
        return np.column_stack(fields) / min(1., .1 / dx)

    if base not in ("single_shadow", "double_shadow"):
        raise ValueError(f"Unknown planar beam problem {base}")
    single = base == "single_shadow"
    angle = np.deg2rad(0 if single else 14)
    c, s = np.cos(angle), np.sin(angle)
    dy = .6 / ((3 * n + 2) // 5)
    nodes, weights = leggauss(order)
    path = leggauss(128)
    result = np.empty((len(table), 3))
    # The z=0 section has exactly the planar cloud opacity. Bound the
    # number of simultaneous 128-point optical depth integrals.
    for start in range(0, len(table), 4096):
        cells = table[start:start + 4096]
        up = np.zeros(len(cells))
        down = np.zeros(len(cells))
        for xi, wx in zip(nodes, weights):
            x = cells["x"] + .5 * dx * xi
            for eta, wy in zip(nodes, weights):
                y = cells["y"] + .5 * dy * eta
                weight = .25 * wx * wy
                up += weight * _transmission(x, y, 0., c, s, 1.2, path)
                if not single:
                    down += weight * _transmission(x, y, 0., c, -s, 1.2, path)
        out = result[start:start + len(cells)]
        out[:, 0] = up + down
        out[:, 1] = c * out[:, 0]
        out[:, 2] = s * (up - down)
    return result


def line(n, table, order):
    """Return outer ring radii and numerical and transport enclosed energies at t=1."""
    # Follow literature_suite/measure_refinement.py. Assign a cell's
    # full energy by center radius, retaining any loss through the walls.
    h = 4 / n
    radii = np.arange(1, n + 1) * h
    ring = np.floor(table["r"] / h).astype(int)
    energy = np.bincount(ring, weights=table["E"], minlength=n) * h**2
    return radii, energy.cumsum(), line_enclosed(radii, order)
