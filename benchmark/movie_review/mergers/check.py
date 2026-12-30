"""Analytic limits and format checks for the two moving puncture movies."""
from pathlib import Path
import tempfile

import numpy as np

from diagnostics import horizon_note
from horizon import controls
from measure import Snapshot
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


def check_crop():
    """A central recording must reproduce the full dump on the shared stencils."""
    n, m = 16, 11
    header = [n, -n, 2.8/n, 38., 0., 1., 0.]
    rng = np.random.default_rng(76)
    fields = rng.normal(0., .001, (n, n, 2*n, 15)).astype("=f4")
    fields[..., [0, 2, 5, 7, 14]] += 1.
    with tempfile.TemporaryDirectory() as folder:
        native, central = Path(folder)/"s.0", Path(folder)/"c.0"
        with native.open("wb") as f:
            np.array(header, "=f8").tofile(f)
            fields.tofile(f)
        with central.open("wb") as f:
            np.array(header+[m], "=f8").tofile(f)
            fields[:m, :m, n-m:n+m].tofile(f)
        a, b = Snapshot(native), Snapshot(central)
        np.testing.assert_array_equal(b.x, a.x[n-m:n+m])
        np.testing.assert_array_equal(b.plane(), a.plane()[n-m:n+m, n-m:n+m])
        points = rng.uniform(-1., 1., (32, 3))
        for full, crop in zip(a.fields(points, 6), b.fields(points, 6), strict=True):
            np.testing.assert_array_equal(full, crop)
        np.testing.assert_array_equal(b.observe(1.), a.observe(1.))
        with np.testing.assert_raises(FloatingPointError):
            b.weights(np.array([b.x[-1]]), 6)
        with np.testing.assert_raises(ValueError):
            b.observe(b.x[-1])
        with np.testing.assert_raises(ValueError):
            b.mass()


def check_study():
    """A native-only time can be present without a second dense reference."""
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"surfaces.csv"
        path.write_text("n,t,step,degree,mode,accepted,area,scaled_expansion\n"
                        "112,19.11,2184,12,dense,0,0,0\n"
                        "112,19.17125,2191,12,dense,1,38,.01\n"
                        "112,19.17125,2191,14,continued,1,37,.01\n"
                        "112,23.52,2688,12,dense,1,41,.002\n")
        rows = [(19.1625, 37., .015), (19.17125, 38., .01), (23.52, 41., .002)]
        assert "19.16250000" in horizon_note(path, 112, rows)
        with np.testing.assert_raises(ValueError):
            horizon_note(path, 112, rows[:-1])
        with np.testing.assert_raises(ValueError):
            horizon_note(path, 112, rows[:2]+[(23.52, 40., .002)])


if __name__ == "__main__":
    check_crop()
    check_study()
    check_psi4()
    check_surfaces()
    print("Central crop, flat, linear waves, Schwarzschild and Brill-Lindquist controls passed.")
