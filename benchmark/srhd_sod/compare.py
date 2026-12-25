"""Compare the planar DG polynomials with the exact periodic relativistic Sod solution."""
import argparse
import csv
from pathlib import Path

import numpy as np

GAMMA = 5 / 3
K = GAMMA / (GAMMA - 1)
TIME = 0.125
WIDTHS = (64, 128, 256)
SOLVERS = ("hll", "hllc")
RHO_R, P_R = 0.125, 0.1


def bisect(residual, low, high):
    """Increasing residual with scalar or array bounds."""
    for _ in range(55):
        mid = (low + high) / 2
        negative = residual(mid) < 0
        low, high = np.where(negative, mid, low), np.where(negative, high, mid)
    return (low + high) / 2


def fan(p):
    # Left isentrope from unit density and pressure. Rezzolla & Zanotti
    # (2001), Eqs. 3.2-3.4, written in terms of rapidity.
    rho = p ** (1 / GAMMA)
    a = np.sqrt(GAMMA - 1)
    sound = np.sqrt(GAMMA * p / (rho + K * p))
    initial = np.sqrt(GAMMA / (1 + K))
    v = np.tanh(2 / a * (np.arctanh(initial / a) - np.arctanh(sound / a)))
    return rho, v, (v - sound) / (1 - v * sound)


def shocked(p):
    # Taub adiabat for specific enthalpy h, then the relative velocity
    # across the right shock into gas at rest (Eqs. 3.1 and 4.5).
    h0 = 1 + K * P_R / RHO_R
    dp = p - P_R
    b = dp / (K * p)
    h = (np.sqrt(b**2 + 4 * (1 - b) * h0 * (h0 + dp / RHO_R)) - b) / (2 * (1 - b))
    rho = K * p / (h - 1)
    e0 = RHO_R + P_R / (GAMMA - 1)
    e1 = rho + p / (GAMMA - 1)
    v = np.sqrt(dp * (e1 - e0) / ((e0 + p) * (e1 + P_R)))
    return rho, v


P_STAR = bisect(lambda p: shocked(p)[1] - fan(p)[1], P_R, 1.0)
LEFT, V_STAR, TAIL = fan(P_STAR)
RIGHT, V_SHOCKED = shocked(P_STAR)
D_STAR = RIGHT / np.sqrt(1 - V_STAR**2)
SHOCK = D_STAR * V_STAR / (D_STAR - RHO_R)
FRONTS = 0.25 + TIME * np.array([fan(1.0)[2], TAIL, V_STAR, SHOCK])
HEAD_X, TAIL_X, CONTACT_X, SHOCK_X = FRONTS
RADIUS = 0.5 * (SHOCK_X - CONTACT_X)


def exact(x):
    # The second diaphragm is the reflection of the first. They have not interacted.
    z = np.minimum(x, 1 - x)
    rho = np.select([z <= HEAD_X, z < CONTACT_X, z < SHOCK_X], [1, LEFT, RIGHT], RHO_R)
    p = np.where(z <= HEAD_X, 1, np.where(z < SHOCK_X, P_STAR, P_R))
    v = np.where((z >= TAIL_X) & (z < SHOCK_X), V_STAR, 0)
    inside = (z > HEAD_X) & (z < TAIL_X)
    xi = (z[inside] - 0.25) / TIME
    p[inside] = bisect(lambda q: xi - fan(q)[2], P_STAR, 1.0)
    rho[inside], v[inside], _ = fan(p[inside])
    v[x > 0.5] *= -1
    return np.array([rho, v, p])


def conserved(rho, v, p):
    w = 1 / np.sqrt(1 - v**2)
    d = rho * w
    q = (rho + K * p) * w**2
    return np.array([q * v, d, q - p - d])


def read_profile(path, width):
    """Read leaf cells on a lattice of width finest cells per axis."""
    with path.open() as source:
        header = source.readline().strip().split(",")
        data = np.loadtxt(source, delimiter=",", ndmin=2)
    adaptive = header[:2] == ["i", "span"]
    if data.shape[1] != (11 if adaptive else 10) or not np.isfinite(data).all():
        raise ValueError(f"Invalid profile in {path}")
    if adaptive:
        data = data[np.argsort(data[:, 0])]
        span = data[:, 1].astype(int)
        if (np.any(span != data[:, 1]) or np.any(span < 1) or np.any(span > width)
                or np.any(span & (span - 1)) or np.any(data[:, 0] % span)):
            raise ValueError(f"Expected aligned dyadic cells in {path}")
        faces = np.r_[0, np.cumsum(span)]
    else:
        faces = np.arange(width + 1)
    if faces[-1] != width or not np.array_equal(data[:, 0], faces[:-1]):
        raise ValueError(f"Expected a complete, nonoverlapping partition in {path}")
    return faces / width, data[:, -9:].reshape(len(data), 3, 3)


def numerical(profile, x):
    # Evaluate the conserved polynomial first, then invert the ideal-gas EOS.
    faces, modes = profile
    cell = np.searchsorted(faces[1:-1], x, side="right")
    xi = 2 * (x - faces[cell]) / np.diff(faces)[cell] - 1
    basis = np.stack([np.ones_like(xi), xi, (3 * xi**2 - 1) / 2], axis=1)
    s, d, tau = np.einsum("ifk,ik->fi", modes[cell], basis)
    energy = d + tau

    def residual(p):
        v = s / (energy + p)
        return d * np.sqrt(1 - v**2) + p / (GAMMA - 1) + s * v - energy

    p = bisect(residual, np.zeros_like(tau), (GAMMA - 1) * tau)
    v = s / (energy + p)
    q = np.array([d * np.sqrt(1 - v**2), v, p])
    np.testing.assert_allclose(conserved(*q), [s, d, tau], atol=2e-14, rtol=0)
    return q


def measure(profile, points):
    # Split at cell faces, all exact wave boundaries and both contact windows.
    faces, _ = profile
    cuts = np.r_[FRONTS, CONTACT_X - RADIUS, CONTACT_X + RADIUS]
    edges = np.unique(np.r_[faces, 0.5, cuts, 1 - cuts])
    nodes, weights = np.polynomial.legendre.leggauss(points)
    dx = np.diff(edges)[:, None] * 0.5
    x = (edges[:-1, None] + (1 + nodes) * dx).ravel()
    weight = (weights * dx).ravel()
    ref = exact(x)
    # Check all three conserved integrals on the first half. The pressure
    # difference at x=0 and x=1/2 injects 0.9*t of positive x momentum.
    half = weight * (x < 0.5)
    np.testing.assert_allclose(conserved(*ref) @ half, [0.9 * TIME, 0.28125, 0.4125],
                               atol=1e-13, rtol=0)
    diff = np.abs(numerical(profile, x) - ref)
    band = np.abs(np.minimum(x, 1 - x) - CONTACT_X) < RADIUS
    return np.r_[diff @ weight, diff[0] @ (weight * band)]


def compare(directory):
    print(f"p*={P_STAR:.12f}  v*={V_STAR:.12f}  left={LEFT:.12f}  right={RIGHT:.12f}")
    print("head, tail, contact, shock:", FRONTS)
    np.testing.assert_allclose(V_STAR, V_SHOCKED, atol=1e-14, rtol=0)
    # The density and pressure are continuous at both edges of the fan.
    np.testing.assert_allclose(exact(FRONTS[:2]), [[1, LEFT], [0, V_STAR], [1, P_STAR]],
                               atol=1e-14, rtol=0)
    # Rankine-Hugoniot residuals at the contact and shock in S, D, E-D.
    q = np.array([[LEFT, RIGHT, RHO_R], [V_STAR, V_STAR, 0], [P_STAR, P_STAR, P_R]])
    u = conserved(*q)
    flux = u * q[1]
    flux[0] += q[2]
    flux[2] += q[1] * q[2]
    np.testing.assert_allclose(np.diff(flux), np.diff(u) * [V_STAR, SHOCK], atol=1e-14, rtol=0)
    profiles = {}
    with (directory / "errors.csv").open("w", newline="") as output:
        table = csv.writer(output, lineterminator="\n")
        table.writerow(["width", "solver", "rho_L1", "vx_L1", "p_L1", "contact_rho_L1"])
        for width in WIDTHS:
            for solver in SOLVERS:
                profile = read_profile(directory / f"{solver}_{width}.csv", width)
                profiles[width, solver] = profile
                coarse = measure(profile, 64)
                error = measure(profile, 128)
                change = np.max(np.abs(coarse / error - 1))
                print(width, solver, error, f"quadrature change {change:.3g}")
                table.writerow([width, solver, *error])
    return profiles


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory containing the solver CSV files")
    args = parser.parse_args()
    compare(args.directory)
