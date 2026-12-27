#!/usr/bin/env python3
"""Compare P_N scattering using snapshots and full updates from compare.cpp."""
import csv
import math
import sys
from functools import lru_cache

import numpy as np


FACTORS = (.5, 1., 1.25, 1.5, 2., 3., 4.)
TOL = 1.e-10


def read(stream, *shape):
    count = math.prod(shape)
    data = stream.read(count * 8)
    if len(data) != 8 * count:
        raise ValueError("Truncated sample stream")
    result = np.frombuffer(data, dtype=np.float64).reshape(shape)
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite sample")
    return result


@lru_cache(maxsize=256)
def reference(n, t, depth, with_flux):
    """Continuum P_N solution for one e^(2 pi ix) mode, ignoring all DG data."""
    size = n + 1
    a = np.zeros((size, size), dtype=np.clongdouble)
    for l in range(size):
        if l:
            a[l, l] = -depth
            a[l, l-1] = -2j * np.pi * t * l / (2*l + 1)
        if l < n:
            a[l, l+1] = -2j * np.pi * t * (l+1) / (2*l + 1)
    # Scale the full generator (which is not diagonal in moments) before
    # exponentiation. Here the scaled infinity norm is at most 0.5.
    scale = max(0, int(np.ceil(np.log2(2 * (depth + 2*np.pi*t)))))
    a /= 2**scale
    term = np.eye(size, dtype=a.dtype)
    result = term.copy()
    for k in range(1, 24):
        term = term @ a / k
        result += term
    for _ in range(scale):
        result = result @ result

    initial = np.zeros(size, dtype=a.dtype)
    initial[0] = 1
    if with_flux:
        initial[1] = -1j / np.sqrt(3.)
    exact = result @ initial
    # Independent damped telegraph check. Avoid subtracting the two
    # nearly equal large terms in the slowly decaying exponent.
    if n == 1:
        half = depth / 2
        k = 2*np.pi*t
        root = np.sqrt(complex(half*half - k*k/3))
        slow = np.exp(-(k*k/3) / (half + root))
        fast = np.exp(-half - root)
        deriv = -1j*k * initial[1]
        expected = .5 * (slow + fast) + (deriv + half) * (slow - fast) / (2*root)
        np.testing.assert_allclose(exact[0], expected, atol=2.e-12, rtol=0)
    return np.asarray(exact, dtype=complex)


def phase(count, nodes):
    x = np.arange(count)[:, None] + .5*(1 + nodes)
    return np.exp((2j*np.pi/count)*x)


@lru_cache(maxsize=4)
def interpolation(nodes):
    q, w = np.polynomial.legendre.leggauss(8)
    basis = np.ones((len(q), len(nodes)))
    for i, x in enumerate(nodes):
        for j, y in enumerate(nodes):
            if j != i:
                basis[:, i] *= (q - y) / (x - y)
    return q, w, basis


def error(grid, nodes, exact):
    # Integrate the whole reconstructed DG polynomial, not just nodal
    # values or cell means. Normalize by the initial energy mode norm.
    count, p, fields = grid.shape
    q, w, basis = interpolation(tuple(nodes))
    wave = phase(count, q)
    approx = basis @ grid
    truth = (wave[:, :, None] * exact).real
    squared = ((approx - truth)**2 * w[None, :, None]).sum(axis=(0, 1)) / count
    norm = np.sqrt(squared @ (2*np.arange(fields)+1))
    # Relative bias in physical attenuation. Normalize away the initial
    # interpolation of the mode using the same projection at t=0.
    projected = basis @ phase(count, nodes).real[..., None]
    denominator = (projected[..., 0]*wave.real*w).sum()
    amplitude = (approx[..., 0]*wave.real*w).sum() / denominator
    return norm, np.sqrt(squared[0]), np.sqrt(squared[1]), amplitude


def check_impulses(kernel, nodes, after):
    count, p, fields = after.shape
    initial = np.zeros_like(after)
    wave = phase(count, nodes)
    initial[:, :, 0] = wave.real
    initial[:, :, 1] = wave.imag / np.sqrt(3.)
    flat = initial.reshape(count, -1)
    predicted = sum(np.roll(flat, offset-6, axis=0) @ block.T
                    for offset, block in enumerate(kernel))
    np.testing.assert_allclose(after, predicted.reshape(after.shape), atol=2.e-12, rtol=0)
    constant = np.zeros(p*fields)
    constant[::fields] = 1
    zero = kernel.sum(axis=0)
    np.testing.assert_allclose(zero @ constant, constant, atol=1.e-12, rtol=0)
    flux = np.roll(constant, 1)
    damped = zero @ flux
    np.testing.assert_allclose(damped, damped[1]*flux, atol=1.e-12, rtol=0)
    return damped[1]


def stability(kernel, n, p, detailed):
    # Include both 0 and pi. Compute the complete spectrum for each angle.
    size = 512 if detailed else 128
    blocks = np.zeros((size, p*(n+1), p*(n+1)))
    blocks[np.arange(-6, 7)] = kernel
    symbol = np.fft.fft(blocks, axis=0)[:size//2+1]
    rho = abs(np.linalg.eigvals(symbol)).max(axis=1)
    worst = int(np.argmax(rho))
    if not detailed:
        return rho[worst], 2*worst/size
    # Singular values see non-normal transient growth, including all subcell
    # modes. Change variables so that Euclidean norms are the angular DG L2.
    _, weights = np.polynomial.legendre.leggauss(p)
    scaling = np.sqrt(np.kron(weights, 2*np.arange(n+1)+1))
    symbol *= scaling[:, None] / scaling[None, :]
    def gain(k):
        a = np.linalg.matrix_power(symbol, k)
        return np.linalg.svd(a, compute_uv=False)[:, 0].max()
    return rho[worst], 2*worst/size, gain(1), gain(128)


def records(stream):
    while header := stream.read(7*8):
        n, p, method, z, courant, steps, count = np.frombuffer(header, dtype=np.float64)
        n, p, steps, count = map(int, (n, p, steps, count))
        fields = n + 1
        width = p * fields
        dt = courant / count
        nodes = read(stream, p)
        np.testing.assert_allclose(nodes, np.polynomial.legendre.leggauss(p)[0], atol=1.e-14)
        row = dict(degree=n, order=p, z=z, method=("ader", "imex")[int(method)],
                   chi=z/dt, dt=dt, steps=steps)
        for factor in FACTORS:
            kernel = read(stream, width, 13, width).transpose(1, 2, 0)
            if factor == 1:
                standard = kernel
                rho, theta, gain1, gain128 = stability(kernel, n, p, True)
                row.update(rho=rho, worst_theta_pi=theta, gain1=gain1, gain128=gain128)
            else:
                row[f"rho_x{factor:g}"] = stability(kernel, n, p, False)[0]
        start = read(stream, count, p, fields)
        base = read(stream, count, p, fields)
        fine = read(stream, count*2, p, fields)
        damping = check_impulses(standard, nodes, start)
        if method == 0 or p == 1:
            expected = 1 / sum(z**k / math.factorial(k) for k in range(p+1))
            np.testing.assert_allclose(damping, expected, atol=1.e-12, rtol=0)
        startup = error(start, nodes, reference(n, dt, z, True))
        exact = reference(n, dt*steps, z*steps, False)
        err, energy, flux, amplitude = error(base, nodes, exact)
        refined = error(fine, nodes, exact)[0]
        decay = 1 - exact[0].real
        row.update(flux_factor=damping, flux_factor_exact=math.exp(-z),
                   startup_l2=startup[0], l2=err, energy_l2=energy, flux_l2=flux,
                   fine_l2=refined, rate=np.log2(err/refined), decay_exact=decay,
                   decay_ratio=(1-amplitude)/decay, norm_squared=(base**2).sum())
        if not all(math.isfinite(v) for k, v in row.items() if k != "method"):
            raise ValueError(f"Nonfinite diagnostic {row}")
        yield row


def main():
    rows = list(records(sys.stdin.buffer))
    keys = {(r["degree"], r["order"], r["z"], r["method"]) for r in rows}
    if len(keys) != 4*4*9*2 or len(keys) != len(rows):
        raise ValueError("Missing or duplicate cases")
    writer = csv.DictWriter(sys.stdout, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    unstable = sum(r["rho"] > 1 + TOL for r in rows)
    print(f"{len(rows)} comparisons, {unstable} unstable at production CFL", file=sys.stderr)


if __name__ == "__main__":
    main()
