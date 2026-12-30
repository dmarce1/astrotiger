"""Geometry, sign and recording checks for the magnetic movie pipeline."""
import argparse
from pathlib import Path

import numpy as np

from magnetic import PLANAR, UNIFORM, Tracer, recording


def controls(trace):
    z = np.zeros((48, 48), dtype="<f4")
    assert not trace.trace(z, z, .001)
    assert not trace.trace(z+1.e-5, z, .001)
    for u, v in ((1, 0), (0, -1), (1, 1), (-1, .5)):
        paths = trace.trace(z+u, z+v, .001)
        assert len(paths) >= 10
        for line in paths:
            assert np.all((line >= 0) & (line <= 1))
            x, y = np.diff(line, axis=0).T
            assert np.min(x*u+y*v) > 0
            np.testing.assert_allclose(x*v-y*u, 0., atol=2.e-7)
    q = (np.arange(len(z), dtype="f4")+.5)/len(z)-.5
    paths = trace.trace(z-q[:, None], z+q, .001)
    assert len(paths) > 3
    for line in paths:
        r = np.linalg.norm(line-.5, axis=1)
        assert np.ptp(r) < .002
    print("Field-line direction, null, edge and circular controls passed")


def uniform(root):
    for label, count in UNIFORM.items():
        case = label.removesuffix("_80")
        sheet = case == "current_sheet_3d"
        sizes = (32, 64) if sheet else (40 if label == case else 80,)
        for n in sizes:
            data = recording(root, case, n, count)
            first = data["data"][0]
            if sheet:
                np.testing.assert_allclose(first[2], 0., atol=1.e-7)
                np.testing.assert_array_equal(first[0], first[3])
                assert first[3, 0, 0] > 0 > first[3, 0, n//2]
                assert first[3, 0, -1] > 0
            elif "rotor" in case:
                np.testing.assert_allclose(first[[3, 5]], 5/np.sqrt(4*np.pi), rtol=1.e-6)
                np.testing.assert_allclose(first[[4, 6, 7, 8]], 0., atol=1.e-7)
            elif "blast" in case:
                np.testing.assert_allclose(first[3:], 1/np.sqrt(3), rtol=1.e-6)
            else:
                assert first[3, n//8, n//4] < 0 < first[4, n//8, n//4]
            assert not np.array_equal(first, data["data"][-1])
            print(case, n, count, "frames checked")


def planar(root):
    for label in PLANAR:
        folder = root/label
        n = 64 if label == "current_sheet_amr" else 96
        path = folder/(label+".0.xy.bin")
        by = np.fromfile(path, dtype="<f4", offset=8).reshape(3, n, n)[1]
        bx = np.fromfile(str(path)+".bx", dtype="<f4", offset=8).reshape(n, n)
        if "rotor" in label:
            np.testing.assert_allclose(bx, 5.)
            np.testing.assert_allclose(by, 0., atol=1.e-6)
        elif "blast" in label:
            np.testing.assert_allclose(bx, np.sqrt(2*np.pi), rtol=1.e-6)
            np.testing.assert_allclose(by, bx)
        elif "sheet" in label:
            assert by[0, 0] > 0 > by[0, n//2] and by[0, -1] > 0
        else:
            assert bx[n//4, n//8] < 0 < by[n//4, n//8]
        print(label, "initial components checked")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("library", type=Path)
    p.add_argument("--uniform", type=Path)
    p.add_argument("--planar", type=Path)
    args = p.parse_args()
    controls(Tracer(args.library))
    if args.uniform:
        uniform(args.uniform)
    if args.planar:
        planar(args.planar)
