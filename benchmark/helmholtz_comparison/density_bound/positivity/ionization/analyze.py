"""Run in the comparison work directory. Verify the four carbon trajectories."""
import csv
import math
from pathlib import Path
import sys

import numpy as np

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parents[1]))
import compare

width = 64
cells = width**2
eps = 10.0**-2.5


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def write(name, data):
    with open(name + ".csv", "w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=data[0].keys(), lineterminator="\n")
        out.writeheader()
        out.writerows(data)


def history(folder, solver, final, *, density_only=False):
    # Accumulate by attempt. A failure in checkedMean can stop a visit before
    # the first cell or after just a subset. Keep all actions in the gross count.
    visits, steps, attempts = [], [], []
    slices = []
    events = {}
    counts = np.zeros((2, 4), dtype=np.int64)
    labels = {}
    pending = 2
    time = 0.0
    with (folder / "run.log").open() as stream:
        for line in stream:
            line = line.strip()
            tag, *values = line.split(",")
            if tag == "symmetry":
                assert int(values[0]) == len(visits)
                visits.append(tuple(map(float, values[1:])))
            elif tag == "positivity":
                v, i = map(int, values[:2])
                factor = float(values[2])
                assert v == len(visits) - 1 and 0 <= i < cells
                assert (v, i) not in events and 0 <= factor < 1
                events[v, i] = factor
            elif tag == "attempt":
                t, dt = map(float, values[:2])
                stages, ok = map(int, values[2:4])
                assert time == t and dt > 0 and ok in (0, 1)
                flux = np.array(list(map(int, values[4:]))).reshape(2, 4)
                assert np.all(flux[:, 0] == stages * 4 * cells)
                assert np.all(flux >= 0) and np.all(flux[:, :-1] >= flux[:, 1:])
                counts += flux
                attempts.append(ok)
                if ok:
                    assert stages == 3 and len(visits) == pending + 4
                    slices.append((pending, len(visits)))
                    block = np.array(visits[pending:])
                    time += dt
                    steps.append(dict(step=len(steps) + 1, start=t, time=time, dt=dt,
                                      peak=block.max(), final=block[-1].max()))
                else:
                    assert 0 < stages <= 3 and stages <= len(visits) - pending <= stages + 1
                pending = len(visits)
            elif tag == "cfl":
                assert int(values[0]) == len(steps) - 1
                assert tuple(map(float, values[1:3])) == (steps[-1]["start"], steps[-1]["dt"])
                assert min(map(float, values[3:])) > 0 and "speed" not in steps[-1]
                steps[-1]["speed"] = float(values[3])
            elif tag == "checks":
                checked, limited, resets = map(int, values[:3])
                miss = float(values[3])
            elif tag == "ambient":
                p, energy, temp, sound = map(float, values)
                assert abs(p / 1.e-4 - 1) < 1.e-10 and min(energy, temp, sound) > 0
                labels["temperature"] = temp
            elif "=" in line:
                labels.update(word.split("=") for word in line.split())
    assert line.startswith("steps=") and time == float(labels["time"]) == 0.1
    assert len(steps) == int(labels["steps"]) and all("speed" in step for step in steps)
    assert labels["flux"] == solver
    if density_only:
        assert {"transition", "coupled_zero", "retained"}.isdisjoint(labels)
    else:
        assert float(labels["transition"]) == eps and int(labels["coupled_zero"]) == 0
    assert labels["neighbors"] == "8" and labels["bound"] == "1" and labels["common"] == "0"
    assert 0 < limited <= checked
    assert 0 <= miss <= 64 * np.finfo(float).eps
    assert (4 * len(steps) + 2) * cells <= checked <= len(visits) * cells
    if len(attempts) == len(steps):
        assert checked == len(visits) * cells
    if "gas" in labels:
        assert labels["gas"] == folder.name.rsplit("_", 1)[0]
        assert [float(labels[k]) for k in ("abar", "zbar", "densityUnit", "velocityUnit")] == [
            12, 6, 1.e-4, 2.e8]
    h = np.array(visits)
    assert h.shape[1] == 3 and np.isfinite(h).all() and h.min() >= 0
    r = final[:, 2].reshape(width, width)
    partners = (r.T, r[::-1], r[:, ::-1])
    np.testing.assert_array_equal(h[-1], [np.abs(r - other).max() for other in partners])
    axis = h[-1].argmax()
    i, j = np.unravel_index(np.abs(r - partners[axis]).argmax(), r.shape)
    u, w = ((j, i), (width - 1 - i, j), (i, width - 1 - j))[axis]
    worst = dict(final_i=i, final_j=j, partner_i=u, partner_j=w,
                 rho_first=r[i, j], rho_partner=r[u, w],
                 radius=math.hypot(i + 0.5 - width/2, j + 0.5 - width/2) / width)
    factors = [f for f in events.values() if f > 0]
    assert len(events) - len(factors) == resets
    split = 0
    first_split = len(visits)
    for v, i in events:
        if any((v, j) not in events for j in (i ^ 4032, i ^ 63, (i % 64)*64 + i//64)):
            split += 1
            first_split = min(first_split, v)
    total, fans, fallback, unordered = counts.sum(axis=0)
    for step, (lo, hi) in zip(steps, slices, strict=True):
        step["first_visit"] = lo
        step["peak_stage"] = int(h[lo:hi].max(axis=1).argmax()) + 1

    def locate(visit):
        for k, (lo, hi) in enumerate(slices, 1):
            if lo <= visit < hi:
                return f"{k}/{visit - lo + 1}", steps[k - 1]["time"]
        return ("none" if visit == len(visits) else "initialization or rejected"), ""

    crossing = next((v for v, row in enumerate(visits) if max(row) > 1.e-3), len(visits))
    one_sided, split_t = locate(first_split)
    over, over_t = locate(crossing)
    peak, peak_t = locate(int(h.max(axis=1).argmax()))
    return steps, dict(steps=len(steps), retries=len(attempts) - len(steps),
                       peak_error=h.max(), final_error=h[-1].max(), transpose=h[-1, 0],
                       mirror_x=h[-1, 1], mirror_y=h[-1, 2], full_resets=resets,
                       partial=len(factors), one_sided=split, checked=checked,
                       first_one_sided=one_sided, split_step_end=split_t,
                       first_over_0p001=over, crossing_step_end=over_t,
                       peak_step_stage=peak, peak_step_end=peak_t, **worst,
                       zero_density_factors=int(labels["zero_scales"]),
                       repairs_per_1000=1000 * len(events) / checked,
                       mean_partial=np.mean(factors) if factors else "",
                       minimum_partial=min(factors, default=""), max_bound_miss=miss,
                       fluxes=total, hllc_fans=fans if solver == "hllc" else "",
                       hllc_fallbacks=fallback if solver == "hllc" else "",
                       unordered=unordered if solver == "hllc" else "",
                       temperature=labels.get("temperature", ""))


def main():
    # Both original full-ionization runs are from the scaled control, not
    # the earlier zero-reset study. Verify against the published CSVs.
    reference = root.parent
    saved = {r["solver"]: r for r in rows(reference / "summary.csv") if r["method"] == "scaled"}
    saved_profiles = rows(reference / "profiles.csv")
    saved_steps = rows(reference / "steps.csv")
    summary, steps, profiles, density, initial = [], [], {}, {}, {}
    for gas in ("full", "saha"):
        for solver in compare.SOLVERS:
            name = gas + "_" + solver
            folder = Path("carbon_" + name)
            if gas == "full" and not folder.exists():
                folder = Path("../positivity", solver)
            init = compare.load(folder / "initial.csv")
            final = compare.load(folder / "final.csv")
            np.testing.assert_array_equal(init, initial.setdefault(gas, init))
            np.testing.assert_array_equal(init[:, :5], initial["full"][:, :5])
            np.testing.assert_array_equal(final[:, :2], init[:, :2])
            x, y = (init[:, :2] - 0.5).T
            bins = np.floor(64 * np.hypot(x, y)).astype(int)
            n = np.bincount(bins)
            assert len(n) == 45 and n[0] == 4 and n[9] == 60
            energy = init[:, 5]
            expected = (np.abs(x) < 1/64) & (np.abs(y) < 1/64)
            np.testing.assert_allclose(energy - energy[0], expected * 1024., atol=2.e-12, rtol=0)
            assert abs(math.fsum(energy - energy[0]) / cells - 1) < 1.e-13
            rho, mx, my, e = final[:, 2:].T
            assert np.all(e > 0.5 * (mx**2 + my**2) / rho)
            drift = [math.fsum(final[:, i]) / math.fsum(init[:, i]) - 1 for i in (2, 5)]
            assert max(map(abs, drift)) < 1.e-10
            trace, stats = history(folder, solver, final)
            steps.extend(dict(case=name, **r) for r in trace)
            density[name] = rho
            p = profiles[name] = np.bincount(bins, weights=rho) / n
            summary.append(dict(case=name, **stats, ambient_energy=energy[0], core=p[0], ring=p[9],
                                peak_annular=p.max(), peak_inner=p.argmax()/64, peak_cell=rho.max(),
                                mass_drift=drift[0], energy_drift=drift[1]))
            if gas == "full":
                for key in ("steps", "peak_error", "final_error", "full_resets", "partial", "checked"):
                    assert stats[key] == float(saved[solver][key])
                assert stats["one_sided"] == int(saved[solver]["asymmetric_reductions"])
                np.testing.assert_array_equal(p, [float(row[solver + "_scaled"]) for row in saved_profiles])
                np.testing.assert_array_equal([(s["start"], s["peak"]) for s in trace],
                    [(float(s["time"]), float(s["error"])) for s in saved_steps
                     if s["solver"] == solver and s["method"] == "scaled"])
    differences = []
    for a, b in (("full_hll", "saha_hll"), ("full_hllc", "saha_hllc"),
                 ("full_hll", "full_hllc"), ("saha_hll", "saha_hllc")):
        d = profiles[b] - profiles[a]
        i = np.abs(d).argmax()
        differences.append(dict(first=a, second=b, annular_mean_abs=np.abs(d).mean(),
                                signed_peak_change=d[i], inner=i/64, outer=(i+1)/64,
                                grid_mean_abs=np.abs(density[b] - density[a]).mean()))
    write("summary", summary)
    write("differences", differences)
    write("profiles", [dict(r=(j+0.5)/64, cells=count, **{k: v[j] for k, v in profiles.items()})
                       for j, count in enumerate(n)])
    write("steps", steps)


if __name__ == "__main__":
    main()
