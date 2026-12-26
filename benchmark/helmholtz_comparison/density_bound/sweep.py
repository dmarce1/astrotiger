"""Check ten smooth Sedov runs and extract density profiles and symmetry errors."""
from pathlib import Path

import numpy as np

from compare import OUT, SOLVERS, load, measure, write

# String identifiers keep the run directory and the input value identical.
EPSILONS = ("0.001", "0.0031622776601683794", "0.01", "0.03162277660168379", "0.1")


def main():
    OUT.mkdir(exist_ok=True)
    initial = load(Path("eps_0.01_hll/initial.csv"))
    radius = np.hypot(initial[:, 0] - 0.5, initial[:, 1] - 0.5)
    bins = (radius * 64).astype(int)
    cells = np.bincount(bins)
    assert len(cells) == 45 and cells[9] == 60

    def profile(field):
        return np.bincount(bins, weights=field) / cells

    edges = np.arange(len(cells) + 1) / 64
    radial = dict(inner=edges[:-1], outer=edges[1:], mean_r=profile(radius), cells=cells)
    counts = {"time": np.arange(101) / 1000}
    rows = []
    for solver in SOLVERS:
        reference = load(Path("eps_0.01_" + solver) / "final.csv")[:, 2]
        midpoint = profile(reference)
        for value in EPSILONS:
            folder = Path(f"eps_{value}_{solver}")
            assert np.array_equal(initial, load(folder / "initial.csv"))
            final = load(folder / "final.csv")
            assert np.array_equal(initial[:, :2], final[:, :2])
            rho, mx, my, energy = final[:, 2:].T
            assert np.all(energy > 0.5 * (mx**2 + my**2) / rho)
            row = measure(folder, solver, "smooth", initial, final, counts, float(value))
            assert row["retries"] == 0 and row["cells_checked"] == 4096 * (2 + 4 * row["steps"])
            assert 0 <= row["cells_reset"] <= row["cells_checked"]
            density = radial[folder.name] = profile(rho)
            peak = density.argmax()
            row.update(epsilon=value, core=density[0], ring_density=density[9],
                       peak_annulus=density[peak], peak_inner=edges[peak], peak_outer=edges[peak+1],
                       resets_per_1000=1000 * row["cells_reset"] / row["cells_checked"],
                       final_error=max(row["transpose_difference"], row["mirror_x"], row["mirror_y"]),
                       worst_error=max(row["peak_transpose"], row["peak_mirror"]),
                       cell_mean_abs_vs_midpoint=np.mean(abs(rho - reference)),
                       profile_max_abs_vs_midpoint=np.max(abs(density - midpoint)))
            rows.append(row)
    write("sweep_summary.csv", rows)
    np.savetxt(OUT / "sweep_profiles.csv", np.column_stack(list(radial.values())), delimiter=",",
               fmt="%.17g", header=",".join(radial), comments="")
    np.savetxt(OUT / "sweep_steps.csv", np.column_stack(list(counts.values())), delimiter=",",
               fmt=["%.3f"] + ["%d"] * (len(counts) - 1), header=",".join(counts), comments="")


if __name__ == "__main__":
    main()
