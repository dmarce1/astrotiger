"""Enclosed energy of a unit impulsive line at t=1 with isotropic scattering."""
import numpy as np
from numpy.polynomial.legendre import leggauss


def reference(radii, order=96):
    """Integrate Bennett & McClarren (arXiv:2205.15783), Eqs. 8, 38–41.

    A point-source spherical layer at s projects outside a cylinder of
    radius r with probability sqrt(1-r²/s²). Use that factor to evaluate
    the line integral and cumulative radial integral together. The ballistic
    shell at s=1 is integrated analytically, including its singular edge.
    """
    x, w = leggauss(order)
    u, wu = (x + 1) * np.pi / 2, w * np.pi / 2
    tan = np.tan(u / 2)
    weight = wu * (1 + tan**2) / (8 * np.pi)
    sn, cs = np.sin(u / 2), np.cos(u / 2)

    def kernel(s, b):
        # 4 pi s exp(1) times collided point-source density. b = 1 - s².
        z = s[:, None] + 1j * tan
        log = 2 * np.log1p(s) - np.log(b)
        xi = (log[:, None] + 1j * u) / z
        integrand = z * xi**3 * np.exp(.5 * b[:, None] * xi)
        return log + b * (integrand.real @ weight)

    def enclosed(r):
        if r >= 1:
            return 1.
        a = (1 - r) * (1 + r)
        s = np.sqrt(r * r + a * sn**2)
        # s² = r² + (1-r²) sin²(u/2) regularizes both endpoints.
        tail = np.dot(wu * .5 * sn**2 * cs / s, kernel(s, a * cs**2))
        return 1 - np.exp(-1.) * np.sqrt(a) * (1 + a * tail)

    # Check normalization and second moment independently of the CDF bins.
    p = .5 * wu * sn * cs * kernel(sn, cs**2)
    second = (2 / 3) * np.exp(-1.) * (1 + p @ sn**2)
    check = max(abs(enclosed(0)), abs(second - 4 / (3 * np.e)))
    if check > 2e-7:
        raise ValueError(f"Line quadrature error {check}")
    return np.array([enclosed(r) for r in radii])
