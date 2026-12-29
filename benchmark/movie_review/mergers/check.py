"""Analytic limits and format checks for the two moving puncture movies."""
import numpy as np

from horizon import controls
from weyl import psi4


def check_psi4():
    x = .018 * np.array([-2.8, -1.6, -.5, .5, 1.6, 2.8])
    y = 1.1 * x
    z = 2.0 + .9 * x
    Z, Y, X = np.meshgrid(z, y, x, indexing="ij")
    flat = np.zeros(X.shape + (14,))
    flat[..., [0, 2, 5, 7]] = 1.
    assert abs(psi4(x, y, z, flat)) < 1.e-9

    a = flat.copy()
    psi = 1. + sum(.25 / np.sqrt((X-s)**2 + Y**2 + Z**2) for s in [-1., 1.])
    a[..., 0] = psi**-2
    exact = -1.5 / (np.sqrt(5.) + .5)**5
    np.testing.assert_allclose(psi4(x, y, z, a), exact, rtol=3.e-6, atol=1.e-10)

    # Linearized h = amp cos(k(t - direction*(z-2))), Kij = -dt hij / 2.
    k, hp, hx = 2., 1.e-5, .6e-5
    u = k * (Z - 2.)
    for direction in (1., -1.):
        a = flat.copy()
        for j, amp in ((2, hp), (5, -hp), (3, hx)):
            a[..., j] += amp * np.cos(u)
            a[..., j + 6] = -.5 * direction * k * amp * np.sin(u)
        expected = k*k * (hp - 1j * hx) if direction > 0 else 0j
        np.testing.assert_allclose(psi4(x, y, z, a), expected, atol=1.e-9)


def check_surfaces():
    out = controls(True)
    np.testing.assert_allclose(out["single"]["area"], 16*np.pi, rtol=1.e-8)
    np.testing.assert_allclose(out["single"]["a"][0], .5, rtol=1.e-8)
    for name in ("individual", "common_1.4", "common_1.532"):
        assert out[name]["ok"] and out[name]["residual"] < 1.e-3
    np.testing.assert_allclose(out["common_1.532"]["area"], 196.4163, rtol=1.e-6)
    assert out["common_2.0"] is None and out["common_1.535"] is None


if __name__ == "__main__":
    check_psi4()
    check_surfaces()
    print("Flat, linear waves, Schwarzschild and Brill-Lindquist controls passed.")
