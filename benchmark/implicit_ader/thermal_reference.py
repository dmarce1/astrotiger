"""Independent Fourier in space and five-stage Radau IIA in time reference."""

from functools import lru_cache
import sys

import numpy as np
from numpy.polynomial import Legendre
from numpy.polynomial.legendre import leggauss, legvander


EQUILIBRIUM = sys.argv[1:] == ['equilibrium']
PULSE = sys.argv[1:] == ['pulse']


def initial(n, x):
    a, b = np.cos(2 * np.pi * x), np.sin(2 * np.pi * x)
    u = np.empty((*a.shape, n + 3))
    u[..., 0] = .01 * (1 - .24 * a)
    u[..., 1] = .001 * b
    for l in range(2, n + 1):
        u[..., l] = .0002 * (b if l % 2 else a)
    u[..., -2] = .04 * (1 + .06 * a + .03 * b) + .5 * (.003 * b)**2
    u[..., -1] = .003 * b
    if PULSE:
        u[..., 1:n + 1] = 0
        u[..., -2] = .04 + .0024 * a
        u[..., -1] = 0
    if EQUILIBRIUM:
        u[..., 0] = .01 * (1 + .06 * a + .03 * b)**4
        u[..., 1:n + 1] = 0
        u[..., -2] = .04 * (1 + .06 * a + .03 * b)
        u[..., -1] = 0
    return u


def radau(s):
    x = (Legendre.basis(s) - Legendre.basis(s - 1)).roots()
    basis = legvander(x, s - 1)
    anti = [Legendre.basis(i).integ() for i in range(s)]
    return .5 * np.array([f(x) - f(-1) for f in anti]).T @ np.linalg.inv(basis)


def project(n, points):
    mu, w = leggauss(points)
    v = legvander(mu, n)
    pressure = ((.5 * w * mu)[:, None] * v).T @ v
    return mu, (.5 * w[:, None]) * v, (2 * np.arange(n + 1)[:, None] + 1) * pressure


def spectrum(a):
    return np.fft.fft(a, axis=0) / len(a)


def evaluate(a, x):
    k = np.fft.fftfreq(len(a), 1 / len(a))
    return (np.exp(2j * np.pi * x[..., None] * k) @ a).real


@lru_cache(maxsize=4)
def reference(n, chi, dt, end, refine):
    # Odd Fourier grids avoid a Nyquist convention. Use direct angular
    # integration, independent of both C++ emission implementations.
    count, angles = (25, 10) if refine == 1 else (37, 14)
    u = initial(n, np.arange(count) / count)
    mu, projection, flux = project(n, angles)
    k = np.fft.fftfreq(count, 1 / count)
    dx = np.fft.ifft(2j * np.pi * k[:, None] * np.fft.fft(np.eye(count), axis=0), axis=0).real
    a = radau(5)
    stiff = np.ones(n + 1)
    stiff[:2] = 2., 1 + .04 / 3
    identity = np.eye(len(a))

    def integrate(v):
        return (a @ v.reshape(len(a), -1)).reshape(v.shape)

    def step(u, h):
        # Solve the coupled collocation equations to roundoff. Invariant
        # variables integrate just the first two transport components.
        start = u[:, :n + 1]
        totals = u[:, -2:] + u[:, :2]
        r = np.broadcast_to(start, (len(a), count, n + 1))
        z = h * chi
        inverses = np.linalg.inv(identity + (z * stiff)[:, None, None] * a)
        for _ in range(64):
            transport = -h * integrate(dx @ (r @ flux))
            combined = totals + transport[..., :2]
            g, b = np.moveaxis(combined - r[..., :2], -1, 0)
            q = 1 - b*b
            body = .01 * ((g - .5 * b*b) / .04)**4
            emission = ((q[..., None]**2 / (1 - b[..., None] * mu)**3) @ projection)
            loss = (r - b[..., None] * (r @ flux) - body[..., None] * emission) / np.sqrt(q[..., None])
            f = start + transport + z * integrate(stiff * r - loss)
            new = (inverses @ f.transpose(2, 0, 1)).transpose(1, 2, 0)
            if np.max(np.abs(r - new)) < 2.e-16:
                return np.hstack((new[-1], combined[-1] - new[-1, :, :2]))
            r = new
        raise ArithmeticError(f"Reference iteration failed for {n=}, {chi=}, {h=}")

    result = []
    t = 0.
    for target in (dt, end):
        while target - t > 1.e-16:
            # Resolve the initial relaxation layer, then grow the steps.
            h = min(target - t, .005 / refine, .35 * (t + 1 / max(chi, 1.)) / refine)
            u = step(u, h)
            t += h
        result.append(spectrum(u))
    return result
