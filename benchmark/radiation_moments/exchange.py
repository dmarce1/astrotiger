"""Independent discrete-ordinates reference for the gray radiation_m* slab.

Jiang (2021), equations 2–8, https://arxiv.org/pdf/2102.02212#page=3.
The periodic gas exchanges energy and momentum locally with the photons.
There are no gas fluxes. Density, light speed and reduced light speed are one.
"""

import numpy as np


def exchange(nmu, steps, nx_multiplier=1):
    """Return 64 cell averages of E, F, gas energy and gas momentum at t=0.05."""
    nx = 64 * nx_multiplier
    x = (np.arange(nx) + 0.5) / nx
    mu, weights = np.polynomial.legendre.leggauss(nmu)
    moments = np.stack((weights, weights * mu)) / 2
    mu = mu[:, None]
    k = np.fft.rfftfreq(nx, d=1 / nx)
    derivative = 2j * np.pi * k
    derivative[-1] = 0  # The Nyquist cosine has zero slope at the samples.

    state = np.empty((nmu + 2, nx))
    state[:-2] = 1e-4 * (1 + 0.25 * np.cos(2 * np.pi * x))
    state[-2] = 0.01 + 0.5 * 0.01**2
    state[-1] = 0.01

    def rhs(u):
        intensity = u[:-2]
        gas_energy, beta = u[-2:]
        thermal = gas_energy - 0.5 * beta**2
        blackbody = 1e-4 * (thermal / 0.01) ** 4
        doppler = (1 - mu * beta) / np.sqrt(1 - beta**2)
        # I_comoving = D^4 I, dOmega_comoving = dOmega / D^2.
        comoving = moments[0] @ (doppler**2 * intensity)
        collision = (10 * blackbody + 30 * comoving) / doppler**3 - 40 * doppler * intensity
        slope = np.fft.irfft(derivative * np.fft.rfft(intensity))
        rate = np.empty_like(u)
        rate[:-2] = collision - mu * slope
        rate[-2:] = -(moments @ collision)
        return rate

    dt = 0.05 / steps
    for _ in range(steps):
        k1 = rhs(state)
        k2 = rhs(state + (dt / 2) * k1)
        k3 = rhs(state + (dt / 2) * k2)
        k4 = rhs(state + dt * k3)
        state += (dt / 6) * (k1 + 2 * (k2 + k3) + k4)

    # Integrate the trigonometric interpolant over each fine cell, then
    # conservatively restrict those averages to the benchmark mesh.
    fields = np.vstack((moments @ state[:-2], state[-2:]))
    averages = np.fft.irfft(np.fft.rfft(fields) * np.sinc(k / nx))
    return averages.reshape(4, 64, nx_multiplier).mean(axis=2).T
