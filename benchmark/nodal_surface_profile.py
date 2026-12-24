"""Reference axisymmetric n = 3/2 equilibria with 4 pi G = 1 and h_c = 1."""

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.integrate import cumulative_trapezoid, simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq


def solve(n, k, lmax, omega, filename=None):
    """Expand -Phi and h in even Legendre polynomials on the northern hemisphere."""
    x, w = leggauss(k)
    mu, w = (1 + x) / 2, w / 2
    p = legvander(mu, lmax)[:, ::2].copy()
    degrees = np.arange(0, lmax + 1, 2)
    r = np.linspace(0, 5, n + 1)[:, None]
    dr = 5 / n
    a = r.copy()
    a[0] = 1  # The regular center is evaluated separately below.
    factors = a**degrees
    centrifugal = omega**2 * r**2 * (1 - mu**2) / 2
    wp = p * w[:, None]
    h = 1 - r * r / 14 + centrifugal
    for step in range(150):
        rho = np.maximum(h, 0)**1.5
        q = rho @ wp
        # Split at every radius. The leading trapezoid error is the
        # derivative jump (2l+1)q times dr^2/12, reversed at the center.
        inside = cumulative_trapezoid(q * r * r * factors, dx=dr, axis=0, initial=0) / (a * factors)
        outside = cumulative_trapezoid((q * r / factors)[::-1], dx=dr, axis=0, initial=0)[::-1] * factors
        u = inside + outside - dr**2 / 12 * (2 * degrees + 1) * q
        u[0] = 0
        u[0, 0] = outside[0, 0] + dr**2 / 12 * q[0, 0]
        potential = -(u @ p.T)
        nxt = 1 + potential[0, 0] - potential + centrifugal
        delta = np.max(np.abs(h - nxt))
        h = nxt
        if delta < 2.e-14:
            break
    else:
        raise ValueError(f"SCF did not converge (last change {delta})")
    assert np.all(np.diff(h, axis=0) < 0) and np.all(h[-1] < 0)

    def volume(f):
        return 4 * np.pi * simpson((r * r * f) @ w, dx=dr)

    mass = volume(rho)
    gravity = .5 * volume(potential * rho)
    kinetic = volume(centrifugal * rho)
    virial = abs((gravity + 2 * kinetic + 1.2 * volume(rho * h)) / gravity)

    # Convert -Phi to signed enthalpy in place, adding P0 and P2 terms.
    u[:, 0] += 1 - u[0, 0]
    u[:, 0] += omega**2 * r[:, 0]**2 / 3
    u[:, 1] -= omega**2 * r[:, 0]**2 / 3

    def radius(t):
        return brentq(CubicSpline(r[:, 0], u @ legvander([t], lmax)[0, ::2]), 3, 4.8)

    equator, pole = radius(0.), radius(1.)
    print(n, k, lmax, omega, step + 1, delta, mass, equator, pole, virial, flush=True)
    if omega == 0:
        assert abs(pole - 3.65375373622) < 2.e-7
    if filename:
        with open(filename, 'wb') as f:
            f.write(f'{n} {u.shape[1]} {mass:.17g} {omega:.17g}\n'.encode())
            u.astype('<f8').tofile(f)


if __name__ == '__main__':
    print('radial angles lmax omega steps delta mass equator pole virial')
    solve(1024, 48, 16, 0.)
    solve(1024, 64, 24, .09, 'coarse.bin')
    solve(2048, 128, 48, .09, 'fine.bin')
