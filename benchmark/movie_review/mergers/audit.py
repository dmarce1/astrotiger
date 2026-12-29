"""Check saved data before rendering a binary. No new evolution here."""
import argparse
import json
from pathlib import Path

import numpy as np

from horizon import Horizon
from measure import Snapshot, area_screen


def crosscheck(folder):
    data = json.loads((folder/"surfaces.json").read_text())
    area_screen(data)
    frames = data["solutions"]
    with np.load(folder/"frames.npz") as a:
        track, wave, t = a["track"], a["wave"], a["time"]
    if len(t) != len(frames) or not np.all(np.isfinite(wave)):
        raise ValueError("Incomplete reduction")
    paths = sorted(folder.glob("s.[0-9]*"), key=lambda p: int(p.suffix[1:]))
    if len(paths) != len(frames):
        raise ValueError("Use all frames for the final check")
    common = [j for j, v in enumerate(frames) if v and v["common"]]
    separate = [j for j, v in enumerate(frames) if v and not v["common"]]
    if len(common) < 3:
        raise ValueError("No sustained common surface")
    print("Individual pairs", len(separate), "common", len(common),
          "unresolved", len(frames)-len(separate)-len(common))
    print("Common t", t[common[0]], t[common[-1]], "peak scaled expansion",
          max(frames[j]["residual"] for j in common))
    if data["orbit"]:
        phase = np.unwrap(np.arctan2(track[:, 1], track[:, 0]))
        print("Initial to common, turns", (phase[common[0]]-phase[0])/(2*np.pi))
        if phase[common[0]] <= 0:
            raise ValueError("Unexpected sense of orbit")
    else:
        np.testing.assert_allclose(track[:, 1], 0, atol=1.e-10)
        np.testing.assert_allclose(wave[:, 2], 0, atol=1.e-10)
        r, val = wave[0, :2]
        d = track[0, 0]
        exact = -1.5*d*d/(np.hypot(d, r)+.5)**5
        print("Initial Re Psi4", val, "exact", exact, "relative error", abs(val/exact-1))
        np.testing.assert_allclose(val, exact, rtol=.05)
    # A larger seed and more angular modes should recover the same branch.
    f = Horizon(data["degree"]+2, "binary" if data["orbit"] else "head")
    for j in (common[len(common)//3], common[-1]):
        snap = Snapshot(paths[j])
        out = f.solve(lambda p: snap.fields(p, data["order"]), np.zeros(3), 1.25,
                      [snap.track, -snap.track], maxiter=150, tol=2.e-6)
        if not out or not out["ok"]:
            raise ValueError(f"Could not independently resolve common horizon at index {j}")
        print("Independent area check", j, out["area"], frames[j]["area"])
        np.testing.assert_allclose(out["area"], frames[j]["area"], rtol=.003)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    crosscheck(parser.parse_args().folder)
