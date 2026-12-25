"""Read the four benchmark runs and write the comparison in code units."""

import csv
import io
import math
import subprocess
from pathlib import Path

import numpy as np

SOLVERS = ("hll", "hllc")
FIELDS = ("rho", "mx", "energy", "pressure")
OUT = Path("results")


def write_csv(filename, rows):
    with (OUT / filename).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load(path):
    data = np.genfromtxt(path, delimiter=",", names=True).reshape(64, 64)
    for field in data.dtype.names:
        assert np.isfinite(data[field]).all()
    return data


def measure(folder, solver, end, original, final):
    log = (folder / "run.log").read_text().splitlines()
    assert "flux=" + solver in log and log[-1].startswith("steps=")
    steps = int(log[-1].split()[0].split("=")[1])
    attempts = np.array([line.split(",")[1:] for line in log if line.startswith("attempt,")],
                        dtype=float)
    t, dt, stages, accepted = attempts[:, :4].T
    mask = accepted == 1
    assert np.array_equal(t[1:], (t + dt * accepted)[:-1])
    assert t[0] == 0 and mask[-1] and t[-1] + dt[-1] == end
    assert mask.sum() == steps and np.all(stages[mask] == 3)
    # Each attempt reports total, two-sided, fallback and ordering failures per axis.
    axes = attempts[:, 4:].astype(np.int64).reshape(-1, 2, 4)
    assert np.all(axes[:, :, 0] == 64 * 64 * 4 * stages[:, None])
    assert np.all(np.diff(axes, axis=2) <= 0)
    total, fans, fallback, unordered = axes.sum(axis=1).T
    hllc = solver == "hllc"
    if hllc and folder.name == "sedov_hllc":
        rows = [dict(t_start=x, accepted=int(ok), points=n, two_sided=f, fallback=k)
                for x, ok, n, f, k in zip(t, mask, total, fans, fallback)]
        write_csv("sedov_fallback.csv", rows)

    def drift(field):
        before = math.fsum(original[field].ravel())
        return (math.fsum(final[field].ravel()) - before) / before

    assert abs(drift("rho")) < 1e-10 and abs(drift("energy")) < 1e-10
    return dict(case=folder.name, time=end, steps=steps, retries=len(mask) - steps,
                points=total.sum(), two_sided=fans.sum() if hllc else "",
                fallback=fallback.sum() if hllc else "",
                wave_order_failures=unordered.sum() if hllc else "",
                accepted_fallback=fallback[mask].sum() if hllc else "",
                affected_steps=np.count_nonzero(fallback[mask]) if hllc else "",
                peak_per_step=fallback[mask].max() if hllc else "",
                mass_relative_drift=drift("rho"), energy_relative_drift=drift("energy"))


def sod_reference():
    fan = np.loadtxt("fan.csv", delimiter=",", skiprows=1)
    # Integrate the piecewise linear fan in similarity space. Coincident
    # endpoints delimit the two jumps and contribute no volume.
    left, right = fan[:-1, 0], fan[1:, 0]
    assert np.all(right >= left)
    edges = np.linspace(-2, 2, 33)
    means = []
    for a, b in zip(edges, edges[1:]):
        take = (right > left) & (left < b) & (right > a)
        lo, hi = np.maximum(left[take], a), np.minimum(right[take], b)
        w = ((lo + hi) / 2 - left[take]) / (right[take] - left[take])
        q = fan[:-1, 1:4][take] + w[:, None] * np.diff(fan[:, 1:4], axis=0)[take]
        means.append(np.sum(q * (hi - lo)[:, None], axis=0) / (b - a))
    ref = np.vstack([means, np.asarray(means)[::-1] * [1, -1, 1]])
    # Apply the EOS to conserved means on both sides of the comparison.
    stream = io.StringIO()
    np.savetxt(stream, ref, fmt="%.17g")
    p = subprocess.check_output(["./build/sod_reference", "pressure"],
                                input=stream.getvalue(), text=True)
    i = np.flatnonzero(right == left)[0]
    return np.column_stack([ref, np.fromstring(p, sep=" ")]), fan[i:i+2, :2]


def contact_width(state, contact):
    (xi, high), (_, low) = contact
    center = 0.25 + 0.125 * xi
    x = state["x"][:32, 0]
    widths = []
    for rho in (state["rho"][:32, 0], state["rho"][::-1, 0][:32]):
        positions = []
        for fraction in (0.9, 0.1):
            y = low + fraction * (high - low)
            i = np.flatnonzero((rho[:-1] >= y) & (rho[1:] < y))
            xs = x[i] + (y - rho[i]) * (x[i+1] - x[i]) / (rho[i+1] - rho[i])
            positions.append(xs[np.argmin(abs(xs - center))])
        widths.append(64 * (positions[1] - positions[0]))
    return float(np.mean(widths))


def sod(runs):
    ref, contact = sod_reference()
    assert abs(ref[:, 0].mean() - 0.5625) < 1e-8
    table = {"x": runs["hll"]["x"][:, 0]}
    rows = []
    for j, field in enumerate(FIELDS):
        table["reference_" + field] = ref[:, j]
    for solver, data in runs.items():
        stats = dict(solver=solver, contact_width_cells=contact_width(data, contact))
        for j, field in enumerate(FIELDS):
            table[solver + "_" + field] = data[field].mean(axis=1)
            stats[field + "_L1"] = abs(data[field] - ref[:, j, None]).mean()
        rows.append(stats)
    write_csv("sod_errors.csv", rows)
    return table


def sedov(runs):
    x, y = runs["hll"]["x"] - 0.5, runs["hll"]["y"] - 0.5
    r = np.hypot(x, y)
    index = np.floor(64 * r.ravel()).astype(int)
    count = np.bincount(index)

    def average(q):
        return np.bincount(index, weights=q.ravel()) / count

    edges = np.arange(len(count) + 1) / 64
    table = dict(inner=edges[:-1], outer=edges[1:], mean_r=average(r), cells=count)
    for solver, data in runs.items():
        for field in ("rho", "energy", "pressure"):
            table[solver + "_" + field] = average(data[field])
        vr = (x * data["mx"] + y * data["my"]) / (r * data["rho"])
        table[solver + "_vr"] = average(vr)
    return table


def main():
    OUT.mkdir(exist_ok=True)
    summary, gaps = [], []
    for name, end, profile in [("sod", 0.125, sod), ("sedov", 0.1, sedov)]:
        runs = {}
        initial = load(Path(name + "_hll") / "initial.csv")
        for solver in SOLVERS:
            folder = Path(name + "_" + solver)
            assert np.array_equal(initial, load(folder / "initial.csv"))
            runs[solver] = load(folder / "final.csv")
            summary.append(measure(folder, solver, end, initial, runs[solver]))
        for field in ("rho", "mx", "my", "energy", "pressure"):
            diff = abs(runs["hllc"][field] - runs["hll"][field])
            gaps.append(dict(problem=name, field=field, mean_absolute_difference=diff.mean(),
                             max_absolute_difference=diff.max()))
        table = profile(runs)
        np.savetxt(OUT / (name + "_profile.csv"), np.column_stack(list(table.values())),
                   delimiter=",", header=",".join(table), fmt="%.17g", comments="")
    write_csv("summary.csv", summary)
    write_csv("differences.csv", gaps)


if __name__ == "__main__":
    main()
