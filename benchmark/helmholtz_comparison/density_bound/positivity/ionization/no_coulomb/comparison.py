"""Compare the two new runs to the four published matched carbon runs."""
import math
from pathlib import Path
import sys

import numpy as np

published = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(published))
from analyze import cells, compare, history, rows, width, write

solvers = ("hll", "hllc")
models = ("full", "saha", "off")
reference = Path("../ionstudy")


def load_run(name, folder, initial, profiles):
    model, solver = name.split("_")
    start = compare.load(folder / "initial.csv")
    final = compare.load(folder / "final.csv")
    np.testing.assert_array_equal(start, initial.setdefault(model, start))
    np.testing.assert_array_equal(start[:, :5], initial["full"][:, :5])
    np.testing.assert_array_equal(start[:, :2], final[:, :2])
    x, y = (start[:, :2] - 0.5).T
    bins = np.floor(width * np.hypot(x, y)).astype(int)
    counts = np.bincount(bins)
    assert len(counts) == 45 and counts[0] == 4 and counts[9] == 60
    excess = start[:, 5] - start[0, 5]
    np.testing.assert_allclose(excess, 1024.0 * ((abs(x) < 1/64) & (abs(y) < 1/64)),
                               rtol=0, atol=2.e-12)
    assert abs(math.fsum(excess) / cells - 1) < 1.e-13
    rho, mx, my, energy = final[:, 2:].T
    assert np.all(energy > 0.5 * (mx**2 + my**2) / rho) and np.all(rho > 0)
    drift = [math.fsum(final[:, k]) / math.fsum(start[:, k]) - 1 for k in (2, 5)]
    assert max(map(abs, drift)) < 1.e-10
    trace, stats = history(folder, solver, final, density_only=model == "density")
    # With no rejected visits every reflected partner was checked. Otherwise
    # distinguish short visits before interpreting one-sided intervention counts.
    assert stats["retries"] == 0 and stats["checked"] == (4*len(trace) + 2) * cells
    profile = profiles[name] = np.bincount(bins, weights=rho) / counts
    summary = dict(case=name, **stats, ambient_energy=start[0, 5], core=profile[0],
                   ring=profile[9], peak_annular=profile.max(), peak_inner=profile.argmax()/width,
                   peak_cell=rho.max(), mass_drift=drift[0], energy_drift=drift[1])
    if model in ("off", "guard", "density"):
        assert stats["temperature"] > 0
    else:
        # Exact comparisons cover all counts, all visits reduced to step history
        # and every radial bin of both previous studies.
        saved = next(r for r in rows(published / "summary.csv") if r["case"] == name)
        assert set(saved) == set(summary)
        for k, value in summary.items():
            if isinstance(value, str):
                assert value == saved[k], (name, k, value, saved[k])
            elif k == "mean_partial":
                # Different NumPy builds group this sum differently.
                assert math.isclose(float(saved[k]), value, rel_tol=8 * np.finfo(float).eps)
            else:
                assert float(saved[k]) == float(value), (name, k, value, saved[k])
        np.testing.assert_array_equal(profile, [float(s[name]) for s in rows(published / "profiles.csv")])
        prev = [s for s in rows(published / "steps.csv") if s["case"] == name]
        assert len(trace) == len(prev)
        for step, old in zip(trace, prev, strict=True):
            assert all(float(old[k]) == float(v) for k, v in step.items()), (name, step, old)
    return summary, trace, rho, counts


def main():
    manifest = Path("build.log").read_text()
    assert "1c9d8c863b7a55ad6d80d87841113f252451167c3d85b99a73ddb4a4aea2d5e1  saha.cpp" in manifest
    probe = np.loadtxt("probe.txt")
    assert probe.shape == (16,) and probe[-1] > 0
    np.testing.assert_array_equal(probe[10:13], [0., 0., 0.])
    np.testing.assert_allclose(probe[[0, 1, 3]],
        [10859565.498691652, 301561760910.5911, 0.16266698874365187], rtol=1.e-10, atol=0.)
    initial, profiles, fields = {}, {}, {}
    summaries, steps = [], []
    for model in models:
        for solver in solvers:
            name = f"{model}_{solver}"
            if model == "full":
                folder = reference / ("carbon_" + name)
                if not folder.exists():
                    folder = Path("../positivity") / solver
            elif model == "saha":
                folder = reference / ("carbon_" + name)
            else:
                folder = Path("carbon_saha_" + solver)
            summary, trace, fields[name], counts = load_run(name, folder, initial, profiles)
            summaries.append(summary)
            steps.extend(dict(case=name, **row) for row in trace if model == "off")
    pairs = [(m + "_" + s, "off_" + s) for m in ("saha", "full") for s in solvers]
    pairs += [(m + "_hll", m + "_hllc") for m in models]
    differences = []
    for a, b in pairs:
        d = profiles[b] - profiles[a]
        j = int(abs(d).argmax())
        differences.append(dict(first=a, second=b, annular_mean_abs=abs(d).mean(),
                                signed_peak_change=d[j], inner=j/width, outer=(j+1)/width,
                                grid_mean_abs=abs(fields[b] - fields[a]).mean()))
    write("summary", summaries)
    write("differences", differences)
    write("profiles", [dict(r=(j+0.5)/width, cells=count, **{k: v[j] for k, v in profiles.items()})
                       for j, count in enumerate(counts)])
    write("steps", steps)
    print("Matched four published controls and checked the two new final states.")


if __name__ == "__main__":
    main()
