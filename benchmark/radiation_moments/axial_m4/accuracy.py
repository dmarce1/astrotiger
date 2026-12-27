"""Compare saved baseline and optimized 256-cell M4 pulses at the same final time."""
import argparse
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import gaussian


def load(path):
    table = np.genfromtxt(path, delimiter=",", names=True)
    state = np.stack([table[k] for k in ("E", "F", "Pxx", "Qxxx", "Rxxxx")], axis=1)
    np.testing.assert_array_equal(table["x"], (np.arange(256) + .5) / 256)
    assert np.isfinite(state).all()
    assert (np.abs(state[:, 1:]) <= state[:, :1]).all()
    np.testing.assert_allclose(state[:, 0].mean(), 1.e-4 + np.sqrt(2*np.pi)*.05, atol=1.e-13, rtol=0)
    for i in range(5):
        np.testing.assert_allclose(state[:, i], (-1)**i * state[::-1, i], rtol=0, atol=1.e-12)
    return state


def check(original, modified, time):
    a, b = load(original), load(modified)
    exact = gaussian.slab(64, 512, time)
    scale = np.abs(exact - [1.e-4, 0]).sum(axis=0)
    before, after = [np.abs(x[:, :2] - exact).sum(axis=0) / scale for x in (a, b)]
    for name, errors in (("baseline", before), ("optimized", after)):
        print(f"{time:g} {name} relative L1 E={errors[0]:.14g} F={errors[1]:.14g}")
    print("Max absolute change in E F Pxx Qxxx Rxxxx", np.abs(a-b).max(axis=0))
    np.testing.assert_allclose(a, b, atol=1.e-12, rtol=0)
    np.testing.assert_allclose(before, after, atol=1.e-12, rtol=0)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("original", type=Path)
    p.add_argument("modified", type=Path)
    p.add_argument("time", type=float)
    args = p.parse_args()
    check(args.original, args.modified, args.time)
