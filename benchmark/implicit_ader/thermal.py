"""Consume the native double stream from thermal.cpp. Single thread recommended."""

import csv
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

from thermal_reference import evaluate, initial, reference


def read(*shape):
    size = int(np.prod(shape))
    data = sys.stdin.buffer.read(size * 8)
    if len(data) != size * 8:
        raise EOFError("Short sample from thermal.cpp")
    return np.frombuffer(data, dtype=np.float64).reshape(shape)


def stability(width, stencil=13):
    # A tiny equilibrium perturbation can take a different number of
    # iterations. Check both perturbation sizes before classification.
    data = read(2, width, 2, stencil, width)
    wave = np.linspace(0, np.pi, 129)
    phase = np.exp(-1j * wave[:, None] * (np.arange(stencil) - stencil // 2))
    results = []
    for block, eps in zip(data, (2.e-6, 1.e-6)):
        jac = (block[:, 0] - block[:, 1]) / (2 * eps)
        symbols = (phase @ jac.transpose(1, 2, 0).reshape(stencil, -1)).reshape(-1, width, width)
        radii = np.max(np.abs(np.linalg.eigvals(symbols)), axis=1)
        results.append((radii.max(), wave[radii.argmax()] / np.pi))
    return results[1][0], results[1][1], abs(results[0][0] - results[1][0])


def weights(n):
    return np.r_[np.arange(1, 2*n+2, 2), 1., 3.]


def thermal(u):
    return u[..., -2] - .5 * u[..., -1]**2


def diagnostic(n, p, history):
    # Test each completed step on each mesh, independently of the small
    # amplitude Fourier test. Use the same nodal weights as the solver.
    _, count, _, _ = history.shape
    nodes, w = leggauss(p)
    x = (np.arange(count)[:, None] + .5 * (1 + nodes)) / count
    start = initial(n, x)
    def totals(u):
        return ((u[..., :2] + u[..., -2:]) * w[:, None]).sum(axis=(-3, -2)) / (2 * count)
    drift = np.max(np.abs(totals(history) - totals(start)), axis=0)
    equilibrium = np.r_[.01, np.zeros(n), .04, 0.]
    def norm(u):
        return np.sqrt((((u - equilibrium)**2 @ weights(n)) * w).sum(axis=(-2, -1)))
    gain = norm(history).max() / norm(start)
    return np.array([*drift, history[..., 0].min(), thermal(history).min(),
                     np.max(np.abs(history[..., -1])), gain])


def compare(n, p, u, ref):
    # Reconstruct the DG polynomial at independent quadrature points.
    nodes = leggauss(p)[0]
    q, w = leggauss(8)
    basis = legvander(q, p - 1) @ np.linalg.inv(legvander(nodes, p - 1))
    x = (np.arange(len(u))[:, None] + .5 * (1 + q)) / len(u)
    numerical = basis @ u
    truth = evaluate(ref, x)
    start = initial(n, x)
    eq = np.r_[.01, np.zeros(n), .04, 0.]
    def norm2(v):
        return (v**2 @ w).sum()
    def error(v, scale):
        return np.sqrt(norm2(v) / norm2(scale))
    def full(v):
        return np.sqrt((((v - truth)**2 @ weights(n)) @ w).sum() /
                       (((start - eq)**2 @ weights(n)) @ w).sum())
    return (full(numerical), error(numerical[..., 0] - truth[..., 0], start[..., 0] - .01),
            error(thermal(numerical) - thermal(truth), thermal(start) - .04),
            error(numerical[..., -1] - truth[..., -1], .003 * np.sin(2 * np.pi * x)))


def sample():
    n, p, method, z, courant, steps, cells = read(7)
    n, p, steps, cells = map(int, (n, p, steps, cells))
    dt = courant / cells
    chi = z / dt
    radius, angle, delta = stability((n + 3) * p)
    def history(count, length):
        if method:
            return read(length, count, p, n + 3), [0] * 6
        width = count * p * (n + 3)
        data = read(length, width + 3)
        split, extra, peak = data[:, width:].T.astype(int)
        if (np.any(split < 0) or np.any(split > count) or np.any(extra < split)
                or np.any(extra > split * (peak - 1)) or np.any(peak < 1)):
            raise ValueError("Invalid local work counters")
        stats = [split[0], split[1:].sum(), split[-1], extra.sum(), peak.max(),
                 np.count_nonzero((split > 0) & (split < count))]
        return data[:, :width].reshape(length, count, p, n + 3), stats
    base, counts = history(cells, steps)
    fine, refined = history(2 * cells, 2 * steps)
    def completed(history):
        return np.isfinite(history[:, 0, 0, 0]).sum()
    nb, nf = completed(base), completed(fine)
    a, b = (diagnostic(n, p, grid[:done]) if done else np.zeros(6)
            for grid, done in ((base, nb), (fine, nf)))
    if not nb:
        a = b.copy()
    if not nf:
        b = a.copy()
    if not (nb or nf):
        a[:] = b[:] = np.nan
    a[2:4] = np.minimum(a[2:4], b[2:4])
    a[[0, 1, 4, 5]] = np.maximum(a[[0, 1, 4, 5]], b[[0, 1, 4, 5]])
    if not (nb == steps and nf == 2 * steps):
        print(f"Incomplete {n=} {p=} {method=} {z=} {nb=} {nf=}", file=sys.stderr)
    estimates = reference(n, chi, dt, steps * dt, 1)
    startup, final = reference(n, chi, dt, steps * dt, 2)
    ex = np.arange(128) / 128
    eq = np.r_[.01, np.zeros(n), .04, 0.]
    scale = (((initial(n, ex) - eq)**2) @ weights(n)).sum()
    def agreement(x, y):
        return np.sqrt((((evaluate(x, ex) - evaluate(y, ex))**2) @ weights(n)).sum() / scale)
    return [n, p, z, "imex" if method else "ader", chi, dt,
            *compare(n, p, base[0], startup), *compare(n, p, base[-1], final),
            *compare(n, p, fine[-1], final), agreement(estimates[0], startup),
            agreement(estimates[1], final), radius, angle, delta, *a, np.sum(base[-1]**2), nb, nf,
            *counts, *refined]


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["degree", "order", "z", "method", "opacity", "dt",
                     *[f"{stage}_{quantity}" for stage in ("first", "end", "fine")
                       for quantity in ("all", "energy", "heat", "velocity")],
                     "ref_first", "ref_end", "radius", "angle_pi", "radius_delta",
                     "energy_drift", "momentum_drift", "min_energy", "min_heat", "max_speed",
                     "peak_gain", "norm_squared", "completed", "fine_completed",
                     *[prefix + name for prefix in ("", "fine_")
                       for name in ("split_first", "split_later", "split_last",
                                    "extra_predictors", "peak_pieces", "mixed_steps")]])
    for _ in range(4 * 4 * 9 * 2):
        writer.writerow(sample())
        sys.stdout.flush()
    if sys.stdin.buffer.read(1):
        raise ValueError("Unexpected data after final sample")


if __name__ == "__main__":
    main()
