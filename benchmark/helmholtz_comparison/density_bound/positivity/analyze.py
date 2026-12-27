"""Check the two scaled trajectories against the original Helmholtz sweep."""
import csv
import sys
from pathlib import Path

import numpy as np

parent = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(parent))
import compare

epsilon = "0.0031622776601683794"


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name + ".csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def split(events):
    # Count each reduced cell only once per visit even if several partners pass.
    def asymmetric(v, i):
        j = (i % 64) * 64 + i // 64
        return any((v, k) not in events for k in (i ^ 4032, i ^ 63, j))
    return sum(asymmetric(*key) for key in events)


def repairs(lines, stats):
    events = {}
    for line in lines:
        if not line.startswith("positivity,"):
            continue
        _, visit, index, scale = line.split(",")
        key = int(visit), int(index)
        assert key not in events and 0 <= int(index) < 4096
        assert 0 <= float(scale) < 1 and 0 <= int(visit) < stats["cells_checked"] // 4096
        events[key] = float(scale)
    resets = {key for key, value in events.items() if value == 0}
    assert len(resets) == stats["cells_reset"]
    factors = np.array([x for x in events.values() if x > 0])
    assert len(factors) > 0
    return dict(reductions=len(events), partial=len(factors), asymmetric_reductions=split(events),
                asymmetric_resets=split(resets), min_factor=min(factors),
                median_factor=np.median(factors), mean_factor=factors.mean(),
                below_half=np.count_nonzero(factors < 0.5))


def main():
    compare.OUT.mkdir(exist_ok=True)
    original = {r["flux"]: r for r in read_csv(parent / "symmetry/totals.csv")}
    sweep = np.genfromtxt(parent / "results/sweep_profiles.csv", names=True, delimiter=",")
    summary, steps, profiles = [], [], {}
    init = compare.load(Path("../eps_" + epsilon + "_hll/initial.csv"))
    idx = (64 * np.hypot(init[:, 0] - 0.5, init[:, 1] - 0.5)).astype(int)
    counts = np.bincount(idx)
    assert len(counts) == 45 and counts[9] == 60
    for solver in compare.SOLVERS:
        for method in ("zero", "scaled"):
            folder = Path("../eps_" + epsilon + "_" + solver if method == "zero" else solver)
            assert np.array_equal(compare.load(folder / "initial.csv"), init)
            final = compare.load(folder / "final.csv")
            assert np.array_equal(init[:, :2], final[:, :2])
            rho, mx, my, energy = final[:, 2:].T
            assert np.all(energy > 0.5 * (mx**2 + my**2) / rho)
            stats = compare.measure(folder, solver, "smooth", init, final,
                                    {"time": np.array([0.1])}, float(epsilon))
            n = stats["steps"]
            assert stats["retries"] == 0 and stats["cells_checked"] == (4*n + 2) * 4096
            lines = (folder / "run.log").read_text().splitlines()
            history = np.array([list(map(float, line.split(",")[2:]))
                                for line in lines if line.startswith("symmetry,")])
            times = [float(line.split(",")[2]) for line in lines if line.startswith("cfl,")]
            peak = history[2:].reshape(n, 4, 3).max(axis=(1, 2))
            steps.extend(dict(solver=solver, method=method, step=i+1, time=t, error=e)
                         for i, (t, e) in enumerate(zip(times, peak, strict=True)))
            key = solver + "_" + method
            p = profiles[key] = np.bincount(idx, weights=rho) / counts
            if method == "zero":
                saved = original[solver]
                assert int(saved["steps"]) == n and int(saved["resets"]) == stats["cells_reset"]
                assert float(saved["peak"]) == history.max()
                assert float(saved["final"]) == history[-1].max()
                np.testing.assert_array_equal(p, sweep[folder.name.replace(".", "")])
                a = int(saved["distinct_split_resets"])
                repair = dict(reductions=stats["cells_reset"], partial=0, asymmetric_reductions=a,
                              asymmetric_resets=a, min_factor="", median_factor="", mean_factor="",
                              below_half="")
            else:
                repair = repairs(lines, stats)
            summary.append(dict(solver=solver, method=method, steps=n, retries=stats["retries"],
                                peak_error=history.max(), final_error=history[-1].max(),
                                transpose=history[-1, 0], mirror_x=history[-1, 1], mirror_y=history[-1, 2],
                                full_resets=stats["cells_reset"], **repair, checked=stats["cells_checked"],
                                core=p[0], ring=p[9], peak_annular=p.max(), peak_inner=p.argmax()/64,
                                peak_cell=rho.max(),
                                reductions_per_1000=1000 * repair["reductions"] / stats["cells_checked"],
                                mass_drift=stats["mass_drift"], energy_drift=stats["energy_drift"]))
    comparisons = []
    for a, b in (("hll_zero", "hll_scaled"), ("hllc_zero", "hllc_scaled"),
                 ("hll_zero", "hllc_zero"), ("hll_scaled", "hllc_scaled")):
        diff = np.abs(profiles[b] - profiles[a])
        comparisons.append(dict(first=a, second=b, mean_abs=np.mean(diff), max_abs=max(diff),
                                inner=diff.argmax()/64, outer=(diff.argmax()+1)/64))
    write("differences", comparisons)
    write("summary", summary)
    write("steps", steps)
    write("profiles", [dict(r=(j+0.5)/64, cells=count, **{k: v[j] for k, v in profiles.items()})
                       for j, count in enumerate(counts)])


if __name__ == "__main__":
    main()
