"""Independent Fourier/discrete-ordinates references for the two scattering pulses."""

import numpy as np


def _propagator(k, nmu, steps, time=.2):
    """Return E and i F_parallel for unit isotropic Fourier data."""
    if steps < 1 or nmu < 2:
        raise ValueError("Expected positive RK4 step count and at least two ordinates")
    # With exp(i k.x) the negative-mu intensities are complex conjugates.
    # The weights below integrate the even part with measure dmu/2 on [-1,1].
    mu, w = np.polynomial.legendre.leggauss(nmu)
    mu, w = mu[nmu // 2:], w[nmu // 2:]
    if nmu % 2:
        w[0] *= 0.5
    w /= w.sum()

    def mean(a):
        return np.einsum("ij,j->i", a.real, w)

    loss = 5.0 + 1j * k[:, None] * mu

    def rhs(a):
        return 5.0 * mean(a)[:, None] - loss * a

    u = np.ones_like(loss)
    dt = time / steps
    for _ in range(steps):
        a = rhs(u)
        b = rhs(u + (dt / 2) * a)
        c = rhs(u + (dt / 2) * b)
        d = rhs(u + dt * c)
        u += (dt / 6) * (a + 2 * (b + c) + d)
    return mean(u), -np.einsum("ij,j->i", u.imag, w * mu)


def _basis(n, m, sigma):
    """Cell integrals divided by cell width, with sigma in box lengths."""
    # Use the continuous periodic Gaussian spectrum, even beyond the mesh
    # Nyquist frequency. Average each harmonic before sampling its phase.
    amplitude = np.sqrt(2 * np.pi) * sigma * np.exp(-0.5 * (2 * np.pi * sigma * m) ** 2)
    amplitude[1:] *= 2
    amplitude *= np.sinc(m / n)
    phase = np.pi * np.outer((2 * np.arange(n) + 1 - n) / n, m)
    return amplitude * np.cos(phase), amplitude * np.sin(phase)


def slab(nmu, steps, time=.2):
    """Return the 256 (E,F) cell averages for gaussian_pulse_mN."""
    m = np.arange(29)  # First omitted Fourier factor < 1e-18.
    cosine, sine = _basis(256, m, 0.05)
    e, f = _propagator(2 * np.pi * m, nmu, steps, time)
    return np.column_stack((1e-4 + cosine @ e, sine @ f))


def cube(n, nmu, steps):
    """Return (E,Fx,Fy,Fz) for gaussian_diffusion_mN with x varying fastest."""
    m = np.arange(21)  # First omitted Fourier factor exp(-(2.1 pi)^2).
    cosine, sine = _basis(n, m, 0.2 / (2 * np.sqrt(2)))
    q = m * m
    radius2 = q[:, None, None] + q[None, :, None] + q
    shells, index = np.unique(radius2.ravel(), return_inverse=True)
    index = index.reshape(radius2.shape)
    radius = np.sqrt(shells)
    e, f = _propagator(np.pi * radius, nmu, steps)

    def synthesize(coeff, x):
        a = np.einsum("ijk,zi->zjk", coeff[index], cosine)
        b = np.einsum("zjk,yj->zyk", a, cosine)
        return 0.01 * np.einsum("zyk,xk->zyx", b, x)

    energy = 1 + synthesize(e, cosine)
    # By isotropy the Fourier flux is parallel to k. The zero mode has no flux.
    f[1:] /= radius[1:]
    fx = synthesize(f, m * sine)
    return np.column_stack((energy.ravel(), fx.ravel(), fx.swapaxes(1, 2).ravel(),
                            fx.swapaxes(0, 2).ravel()))
