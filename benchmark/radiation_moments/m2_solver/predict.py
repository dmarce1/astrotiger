"""Regenerate the M2 Newton predictor. No pulse data or other test data are used."""
import numpy as np


def multipliers(count):
    # Tensor product of Chebyshev points in f^2 and fractional variance.
    t = (1 + np.cos(np.pi * (np.arange(count) + .5) / count)) / 2
    s, r = np.meshgrid(.72 * t, .17 + .29 * t)
    s, r = s.ravel(), r.ravel()
    f = np.sqrt(s)
    p = s + (1 - s) * r
    target = np.column_stack((np.ones_like(f), f, p))
    mu, w = np.polynomial.legendre.leggauss(64)
    m = mu[:, None] ** np.arange(3)
    gram = (m[:, :, None] * m[:, None, :]).reshape(len(m), 9)
    alpha = np.zeros_like(target)
    alpha[:, 0] = 1.
    for _ in range(30):
        z = alpha @ m.T
        if z.min() <= 0:
            raise ValueError("Nonpositive trial")
        mass = .5 * w / z**4
        g = mass @ m - target
        if np.max(np.abs(g)) < 2.e-14:
            alpha[:, 1] /= f
            return s / .72, (r - 1/3) / .2, alpha
        h = (4 * mass / z) @ gram
        step = np.linalg.solve(h.reshape(-1, 3, 3), g[..., None])[..., 0]
        # Limit each decrease in the angular polynomial to 40 percent.
        decrease = (-(step @ m.T) / z).max(axis=1)
        alpha += step / np.maximum(1., decrease / .4)[:, None]
    raise RuntimeError("Unresolved training point")


def fit(x, y, target, degree=8):
    # Subtract the isotropic values. Fit three numerators over one common
    # denominator with constant term one, weighting by the previous estimate.
    basis = np.column_stack([x**i * y**j for i in range(degree + 1)
                             for j in range(degree + 1 - i) if i + j])
    values = (target - [1., -.75, 0.]).T.ravel()
    a = np.column_stack((np.kron(np.eye(3), basis), -np.tile(basis, (3, 1)) * values[:, None]))
    weights = np.ones(len(values))
    for _ in range(3):
        coefficients = np.linalg.lstsq(a * weights[:, None], values * weights, rcond=None)[0]
        columns = coefficients.reshape(4, -1).T
        denominator = 1 + basis @ columns[:, 3]
        weights = np.tile(1 / np.maximum(.001, np.abs(denominator)), 3)
    return columns


if __name__ == "__main__":
    for row in fit(*multipliers(24)):
        print("        {" + ", ".join(f"{v:.16g}" for v in row) + "},")
