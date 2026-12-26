"""Verify the periodic Sedov runs and compare the 64² cell means."""
import csv
import math
from itertools import combinations
from pathlib import Path

import numpy as np

OUT = Path("results")
SOLVERS = ("hll", "hllc")
STENCILS = {"control": 0, "bounded": 4, "eight": 8, "common": 8, "smooth": 8}


def write(path, rows):
    with (OUT / path).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load(path):
    data = np.loadtxt(path, delimiter=",", skiprows=1, usecols=range(6))
    assert data.shape == (64**2, 6) and np.isfinite(data).all()
    assert np.all(data[:, 2] > 0)
    return data


def measure(folder, solver, kind, initial, final, counts, epsilon=0.01):
    neighbors = STENCILS[kind]
    common = kind == "common"
    smooth = kind == "smooth"
    bounded = neighbors > 0
    log = (folder / "run.log").read_text().splitlines()
    assert "flux=" + solver in log and log[-1].startswith("steps=")
    # The archived controls and face-only runs predate the stencil label.
    labels = [line for line in log if line.startswith("neighbors=")]
    if labels or neighbors == 8:
        assert labels == [f"neighbors={neighbors}"]
    if common or any(line.startswith("common=") for line in log):
        assert f"common={int(common)}" in log
    scales = [float(line.split("=")[1]) for line in log if line.startswith("transition=")]
    assert scales == ([epsilon] if smooth else [])
    steps = int(log[-1].split()[0].split("=")[1])
    attempts = np.array([line.split(",")[1:] for line in log if line.startswith("attempt,")],
                        dtype=float)
    t, dt, stages, ok = attempts[:, :4].T
    assert np.all(dt > 0) and t[0] == 0 and ok[-1] == 1 and t[-1] + dt[-1] == 0.1
    assert np.array_equal(t[1:], (t + dt * ok)[:-1])
    accepted = ok == 1
    assert steps == accepted.sum() and np.all(stages[accepted] == 3)
    counts[folder.name] = np.searchsorted(t[accepted], counts["time"])
    flux = attempts[:, 4:].astype(np.int64).reshape(-1, 2, 4)
    assert np.all(flux[:, :, 0] == 64**2 * 4 * stages[:, None])
    points, _, fallbacks, _ = flux.sum(axis=(0, 1))

    # The earlier comparison saved the CFL maxima separately.
    if (folder / "cfl.csv").exists():
        assert not bounded
        cfl = np.genfromtxt(folder / "cfl.csv", delimiter=",", names=True)[:-1]
        assert np.array_equal(cfl["t"], t[accepted])
        ratios = cfl["x_rho"] / cfl["x_rho_mean"]
    else:
        assert "bound=" + str(int(bounded)) in log
        cfl = np.array([line.split(",")[1:] for line in log if line.startswith("cfl,")],
                       dtype=float)
        assert np.array_equal(cfl[:, 0], np.arange(steps))
        assert np.array_equal(cfl[:, 1], t[accepted])
        assert np.array_equal(cfl[:, 2], dt[accepted])
        ratios = cfl[:, 4]
    assert len(ratios) == steps and np.all(ratios > 0)
    checked = limited = flattened = worst = ""
    checks = [line.split(",")[1:] for line in log if line.startswith("checks,")]
    if bounded or checks:
        (count, reductions, resets, miss), = checks
        flattened = int(resets)
        if bounded:
            checked, limited, worst = int(count), int(reductions), float(miss)
            assert checked >= 64**2 * (2 + 4 * steps) and 0 < limited <= checked
            assert 0 <= worst <= 64 * np.finfo(float).eps

    # The six archived replays stored these diagnostics by step and annulus.
    zero = ring_resets = ""
    if (folder / "annuli.csv").exists():
        with (folder / "annuli.csv").open() as f:
            header = next(f).strip().split(",")
            columns = [header.index(key) for key in ("bin", "zero", "flat")]
            markers = np.loadtxt(f, delimiter=",", usecols=columns, dtype=int)
        zero = int(markers[:, 1].sum())
        ring_resets = int(markers[markers[:, 0] == 9, 2].sum())
        assert int(markers[:, 2].sum()) == flattened
    elif common or any(line.startswith("zero_scales=") for line in log):
        zero, = [int(line.split("=")[1]) for line in log if line.startswith("zero_scales=")]
        ring_resets, = [int(line.split("=")[1]) for line in log if line.startswith("ring_resets=")]
    if zero != "":
        assert 0 <= zero <= (limited or 0)
        assert 0 <= ring_resets <= flattened

    def drift(k):
        before = math.fsum(initial[:, k])
        return (math.fsum(final[:, k]) - before) / before

    assert max(abs(drift(2)), abs(drift(5))) < 1.e-10
    rho = final[:, 2].reshape(64, 64)

    def errors(a):
        return (np.max(abs(a - a.T)), np.max(abs(a - a[::-1])), np.max(abs(a - a[:, ::-1])))

    swap, mx, my = errors(rho)
    peak_swap = peak_mirror = retained = ""
    coupled_zero = zero if common else 0
    if smooth:
        def counter(key):
            value, = [int(line.split("=")[1]) for line in log if line.startswith(key + "=")]
            return value

        coupled_zero = counter("coupled_zero")
        retained = counter("retained")
        assert 0 <= retained <= zero <= limited and coupled_zero == 0
        history = np.array([line.split(",")[1:] for line in log if line.startswith("symmetry,")],
                           dtype=float)
        assert np.array_equal(history[:, 0], np.arange(checked // 64**2))
        assert np.isfinite(history).all() and np.all(history[:, 1:] >= 0)
        assert np.array_equal(history[-1, 1:], [swap, mx, my])
        peak_swap = history[:, 1].max()
        peak_mirror = history[:, 2:].max()
        np.savetxt(OUT / (folder.name + "_symmetry.csv"), history, delimiter=",",
                   fmt=["%d", "%.17g", "%.17g", "%.17g"],
                   header="visit,transpose,mirror_x,mirror_y", comments="")
    return dict(solver=solver, bound=int(bounded), neighbors=neighbors, common=int(common),
                smooth=int(smooth), steps=steps,
                retries=len(ok) - steps,
                before_002=int(np.sum(t[accepted] < 0.02)), min_dt=dt[accepted][:-1].min(),
                min_cfl_rho_fraction=ratios.min(), below_tenth=int(np.sum(ratios < 0.1)),
                mass_drift=drift(2), energy_drift=drift(5), peak_cell=rho.max(),
                transpose_difference=swap, mirror_x=mx, mirror_y=my,
                peak_transpose=peak_swap, peak_mirror=peak_mirror,
                coupled_zero=coupled_zero, retained=retained,
                fluxes=points, fallbacks=fallbacks if solver == "hllc" else "",
                cells_checked=checked, cells_scaled=limited, cells_reset=flattened,
                zero_scales=zero, ring_resets=ring_resets,
                max_bound_miss_over_mean=worst)


def main():
    OUT.mkdir(exist_ok=True)
    initial = load(Path("control_hll/initial.csv"))
    x, y = initial[:, :2].T - 0.5
    r = np.hypot(x, y)
    bins = np.floor(64 * r).astype(int)
    cells = np.bincount(bins)

    def average(a):
        return np.bincount(bins, weights=a) / cells

    edges = np.arange(cells.size + 1) / 64
    profile = dict(inner=edges[:-1], outer=edges[1:], mean_r=average(r), cells=cells)
    summary, density = [], {}
    counts = {"time": np.arange(101) / 1000}
    for solver in SOLVERS:
        for kind in STENCILS:
            name = kind + "_" + solver
            folder = Path(name)
            assert np.array_equal(initial, load(folder / "initial.csv"))
            final = load(folder / "final.csv")
            assert np.array_equal(initial[:, :2], final[:, :2])
            row = measure(folder, solver, kind, initial, final, counts)
            density[name] = final[:, 2]
            radial = profile[name] = average(density[name])
            row.update(core=radial[0], ring_density=radial[9], peak_annulus=radial.max(),
                       peak_inner=edges[radial.argmax()], peak_outer=edges[radial.argmax()+1])
            summary.append(row)
    gaps = []
    pairs = [(f"{a}_{solver}", f"{b}_{solver}")
             for solver in SOLVERS for a, b in combinations(STENCILS, 2)]
    pairs.extend((f"{kind}_hll", f"{kind}_hllc") for kind in STENCILS)
    for a, b in pairs:
        change = abs(density[b] - density[a])
        radial = abs(profile[b] - profile[a])
        gaps.append(dict(first=a, second=b, mean_abs=change.mean(), max_abs=change.max(),
                         radial_max=radial.max(), radial_max_inner=edges[radial.argmax()]))
    write("summary.csv", summary)
    np.savetxt(OUT / "steps.csv", np.column_stack(list(counts.values())), delimiter=",",
               fmt=["%.3f"] + ["%d"] * (len(counts) - 1), header=",".join(counts), comments="")
    write("differences.csv", gaps)
    np.savetxt(OUT / "profiles.csv", np.column_stack(list(profile.values())), delimiter=",",
               fmt="%.17g", header=",".join(profile), comments="")


if __name__ == "__main__":
    main()
