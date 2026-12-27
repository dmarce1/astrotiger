"""Generate the axial M3/M4 dual-variable guesses from synthetic moments."""
import numpy as np


def grid(rank, count):
    # Canonical coordinates for measures on [-1, 1]. Center v and b on
    # isotropy. Under reflection only x and t change sign.
    c = np.cos(np.pi * (np.arange(count) + .5) / count)
    skew = .27 if rank == 3 else .08
    axes = [.84*c, .345 + .165*c, skew*c, .4 + .08*c][:rank]
    points = np.array(np.meshgrid(*axes, indexing="ij")).reshape(rank, -1)
    x, v, t = points[:3]
    p = x*x + (1 - x*x)*v
    q = x*p + (t + x)*v*(1 - p)
    target = [np.ones_like(x), x, p, q]
    if rank == 4:
        lo = p*p + (q - x*p)**2 / (p - x*x)
        hi = p - (x - q)**2 / (1 - p)
        target.append(lo + points[3]*(hi - lo))
        points[3] -= .4
    points[1] -= 1/3
    return points, np.column_stack(target)


def multipliers(target):
    n = target.shape[1]
    mu, w = np.polynomial.legendre.leggauss(64)
    m = mu[:, None] ** np.arange(n)
    gram = (m[:, :, None] * m[:, None, :]).reshape(len(m), n*n)
    alpha = np.zeros_like(target)
    alpha[:, 0] = 1.
    for _ in range(40):
        z = alpha @ m.T
        if z.min() <= 0:
            raise ValueError("Nonpositive trial")
        mass = .5 * w / z**4
        g = mass @ m - target
        if np.max(np.abs(g)) < 5.e-14:
            alpha[:, 0] -= 1.
            return alpha
        h = (4 * mass / z) @ gram
        step = np.linalg.solve(h.reshape(-1, n, n), g[..., None])[..., 0]
        decrease = (-(step @ m.T) / z).max(axis=1)
        alpha += step / np.maximum(1., decrease / .4)[:, None]
    raise RuntimeError("Unresolved training point")


def basis(rank, degree, parity):
    # x^(k-b) t^b z^j y^i, nested in the evaluation order of m34_predict.hpp.
    for k in range(parity, degree + 1, 2):
        for b in range(k + 1):
            for j in range(degree - k + 1 if rank == 4 else 1):
                for i in range(degree - k - j + 1):
                    yield (k - b, i, b, j)[:rank]


def linear(rank):
    # Linearization at isotropy in the Legendre basis, converted to powers
    # of mu. Rows are alpha_0-1 through alpha_rank, columns are x,y,t[,z].
    leg = np.zeros((rank + 1, rank))
    leg[1, 0] = 1
    leg[2, 1] = 1.5
    leg[3, [0, 2]] = [-1/9, 5/9]
    if rank == 4:
        leg[4, [1, 3]] = [-.25, 35/36]
    transform = np.column_stack([np.polynomial.Legendre.basis(i).convert(
        kind=np.polynomial.Polynomial).coef.tolist()
        + [0.]*(rank-i) for i in range(rank + 1)])
    return transform @ (-(2*np.arange(rank + 1)[:, None] + 1) * leg / 4)


def fit(rank, count, degree=4):
    points, target = grid(rank, count)
    delta = multipliers(target)
    slope = linear(rank)
    powers = [np.array(list(basis(rank, degree, p))) for p in (0, 1)]
    matrices = [np.column_stack([np.prod(points**e[:, None], axis=0) for e in group])
                for group in powers]
    fixed = [np.where(group.sum(axis=1)[:, None] == 1, group @ slope[p::2].T, 0.)
             for p, group in enumerate(powers)]
    unknown = [group.sum(axis=1) >= 2 for group in powers]
    # Eliminate the numerator coefficients by projecting out their columns.
    # Solve for one shared denominator, then recover the individual numerators.
    d = matrices[0][:, 1:]
    weights = np.ones((len(delta), 1))
    for _ in range(3):
        projected, solutions = [], []
        for p, m in enumerate(matrices):
            values = delta[:, p::2]
            rhs = np.dstack((values[:, :, None] * d[:, None, :], values - m @ fixed[p]))
            a = weights * m[:, unknown[p]]
            b = weights * rhs.reshape(len(delta), -1)
            sol = np.linalg.lstsq(a, b, rcond=None)[0]
            projected.append((b - a @ sol).reshape(-1, d.shape[1] + 1))
            solutions.append(sol.reshape(len(sol), values.shape[1], -1))
        residual = np.vstack(projected)
        coeff = np.linalg.lstsq(residual[:, :-1], -residual[:, -1], rcond=None)[0]
        weights = 1 / np.maximum(.001, np.abs(1 + d @ coeff))[:, None]
    for p in (0, 1):
        fixed[p][unknown[p]] = solutions[p] @ np.r_[coeff, 1.]
    return np.column_stack((fixed[0], np.r_[1., coeff])), fixed[1]


if __name__ == "__main__":
    for rank, count in [(3, 11), (4, 7)]:
        for label, coefficients in zip(("even", "odd"), fit(rank, count)):
            print(f"inline constexpr double {label}{rank}[][{coefficients.shape[1]}] = {{")
            for row in coefficients:
                print("    {" + ", ".join(f"{v:.14g}" for v in row) + "},")
            print("};")
