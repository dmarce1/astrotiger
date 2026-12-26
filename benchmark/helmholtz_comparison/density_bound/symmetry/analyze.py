"""Verify the paired visits against the sweep and write a compact event report."""
import csv
from pathlib import Path

import numpy as np


def read(path):
    return np.genfromtxt(path, names=True, delimiter=",", dtype=None, encoding="utf-8")


def rows(label):
    return read(Path(label) / "history.csv")


def log(label):
    lines = (Path(label) / "run.log").read_text().splitlines()
    return [line for line in lines if line.startswith(
        ("attempt,", "cfl,", "symmetry,", "checks,", "steps=", "coupled_zero=", "ring_resets="))]


def check(label, totals):
    old = "../eps_0.0031622776601683794_" + label
    data = rows(label)
    lines = log(label)
    assert lines == log(old), f"{label} diverged from the sweep"
    for f in ("initial.csv", "final.csv"):
        assert (Path(label) / f).read_bytes() == (Path(old) / f).read_bytes()
    visits = data[::3]
    means = np.array([line.split(",")[2:] for line in lines if line.startswith("symmetry,")], float)
    assert np.array_equal(data["rho"].reshape(-1, 3), means)
    assert np.array_equal(visits["v"], np.arange(len(visits)))
    assert np.array_equal(data["d"], np.tile(np.arange(3), len(visits)))
    assert not data["extra"].any()
    assert "coupled_zero=0" in lines
    assert float(lines[-1].split("time=")[1]) == 0.1
    checks, = [line.split(",") for line in lines if line.startswith("checks,")]
    assert int(checks[1]) == 4096 * len(visits)
    assert int(checks[3]) == visits["resets"].sum()
    with (Path(label) / "events.csv").open() as f:
        events = list(csv.DictReader(f))
    indices = [3 * int(e["v"]) + int(e["d"]) for e in events]
    assert np.array_equal(np.bincount(indices, minlength=len(data)), data["flips"])
    splits = {int(e["v"]) for e in events}
    failed = {(e["v"], e["i"] if int(e["mask_i"]) else e["j"]) for e in events}
    print(label, "resets", visits["resets"].sum(), "split visits", len(splits),
          "split pairs", len(events), "unique failures with a passing partner", len(failed),
          "first split", min(splits, default=None), "peak", data["rho"].max(),
          "final", data["rho"][-3:].max())
    totals.append((label, (len(visits) - 2) // 4, visits["resets"].sum(), len(splits),
                   len(events), len(failed), data["rho"].max(), data["rho"][-3:].max()))
    return data


def peak(data, key):
    return data[key].reshape(-1, 3).max(axis=1)


def at(data, v):
    return data[data["v"] == v]


def partner(i, d):
    return ((i % 64) * 64 + i // 64, i ^ 4032, i ^ 63)[d]


def write_csv(name, header, lines):
    with open(name + ".csv", "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(lines)


def milestones(label, data):
    for cut in (0, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1):
        match = data[data["rho"] > cut]
        if not len(match):
            break
        v = match[0]["v"]
        visit = at(data, v)
        row = visit[visit["rho"].argmax()]
        d, i = int(row["d"]), int(row["i_rho"])
        yield (label, cut, v, (v - 2) // 4 + 1, (v - 2) % 4 + 1, "TXY"[d],
               *divmod(i, 64), *divmod(partner(i, d), 64), row["rho"], visit["flips"].sum())


def corner_state(modes, q):
    x, y = (1 if q & 12 else -1), (1 if q & 3 else -1)
    return modes.reshape(4, 6) @ [1, y, x, 1, x * y, 1]


def specific(u):
    mx, my, rho, energy = u
    return (energy - 0.5 * mx * (mx / rho) - 0.5 * my * (my / rho)) / rho


def corners():
    # Track the corner q=0 of (31,20) along with its seven D4 images.
    data = read(Path("reference/details.csv"))
    modes = np.loadtxt("reference/modes.csv", delimiter=",")
    for tr in range(2):
        for mask in (0, 1, 2, 3):
            i, q = (1311 if tr else 2004), 0
            if mask & 1:
                i, q = i ^ 4032, q ^ 12
            if mask & 2:
                i, q = i ^ 63, q ^ 3
            pt, = data[(data["v"] == 1171) & (data["i"] == i) & (data["q"] == q)]
            m, = modes[(modes[:, 0] == 1171) & (modes[:, 1] == i)]
            mx, my, rho, energy = (pt[k] for k in ("mx", "my", "rho", "E"))
            raw = corner_state(m[9:33], q)
            mm = corner_state(m[33:], q)
            mean = m[33::6]
            scaled = mean + (mm - mean) * [m[8], m[8], m[7], m[8]]
            np.testing.assert_allclose(scaled, [mx, my, rho, energy], rtol=0, atol=1e-13)
            e = specific((mx, my, rho, energy))
            assert (e < 0) == (pt["p"] == 0) == bool(m[2]) == (i in (2004, 2027))
            yield (*divmod(i, 64), q, int(m[2]), m[21], m[7], m[8], specific(raw), specific(mm), rho, mx, my, energy, e, pt["p"])


def controls(hll):
    ref, paired = rows("reference"), rows("paired")
    ref, paired = ref[6:], paired[6:]
    assert np.array_equal(ref, hll[1170 * 3:1182 * 3])
    assert np.array_equal(ref[:3], paired[:3])
    assert np.array_equal(at(ref, 1171)["rho"], at(paired, 1171)["rho"])
    assert paired["extra"][::3].sum() == at(paired, 1171)[0]["extra"] == 6
    assert paired["v"][-1] == 1181
    assert not paired["flips"][paired["v"] > 1171].any()
    for label, run in [("original", ref), ("paired", paired)]:
        for v in range(1170, 1182):
            r = at(run, v)
            yield (label, v, (v - 2) // 4 + 1, (v - 2) % 4 + 1, r[0]["resets"],
                   r[0]["extra"], r["flips"].sum(), r["rho"].max(), r["bound"].max(), r["post"].max())


def windows(hll):
    for control in ("early", "late"):
        case = rows(control)[6:]
        assert not case["phi"].any()
        assert case["v"][-1] == (325 if control == "early" else 1181)
        lo, hi = case["v"][0], case["v"][-1]
        orig = hll[3 * lo:3 * (hi + 1)]
        assert np.array_equal(orig["v"], case["v"])
        assert np.array_equal(orig["rho"][:3], case["rho"][:3])
        for label, run in [("original", orig), ("paired_phi", case)]:
            yield (label, (lo - 2) // 4 + 1, (hi - 2) // 4 + 1, run["rho"][:3].max(),
                   run["rho"].max(), run["rho"][-3:].max(), run["flips"].sum())


def front(hll):
    # Validate the unmodified two-step restart before reading the transposed modes.
    assert np.array_equal(rows("front")[6:], hll[1162 * 3:1170 * 3])
    modes = np.loadtxt("front/modes.csv", delimiter=",")
    for i, mode in ((1376, 2), (2069, 1)):
        m, = modes[(modes[:, 0] == 1165) & (modes[:, 1] == i)]
        rho = m[21]
        amplitude = max(rho - m[3], m[4] - rho)
        delta = amplitude / rho
        phi = (1e-5 + m[7] * delta**2) / (1e-5 + delta**2)
        assert np.isclose(phi, m[8], rtol=0, atol=1e-14)
        slope = m[51 + mode]
        yield (*divmod(i, 64), rho, m[6], delta, m[7], m[8], slope, m[8] * slope)


def presplit(label, data):
    # Compare steps starting strictly before the HLL step with the first split.
    cfl = [float(l.split(",")[2]) for l in log(label) if l.startswith("cfl,")]
    n = int(np.searchsorted(cfl, 0.031765561223516786))
    prior = data[:3 * (4 * n + 2)]
    return (label, n, prior["resets"][::3].sum(), prior["flips"].sum(),
            *(prior[k].max() for k in ("rho", "phi", "impact", "post")))


def compare_shock(hllc):
    assert np.array_equal(rows("same_time")[6:], hllc[1402 * 3:1418 * 3])
    cells = [64 * x + y for x, y, *_ in corners()]
    for label, flux, step, v in (("reference", "hll", 293, 1171), ("same_time", "hllc", 353, 1411)):
        # Both are second stages at t + dt. Keep each time, with no interpolation.
        cfl, = [l.split(",") for l in log(label) if l.startswith(f"cfl,{step - 1},")]
        time = float(cfl[2]) + float(cfl[3])
        a = read(Path(label) / "details.csv")
        modes = np.loadtxt(Path(label) / "modes.csv", delimiter=",")
        for i in cells:
            pts = a[(a["v"] == v) & (a["i"] == i)]
            assert np.array_equal(pts["q"], np.arange(16))
            e = specific([pts[k] for k in ("mx", "my", "rho", "E")])
            m, = modes[(modes[:, 0] == v) & (modes[:, 1] == i)]
            assert bool(m[2]) == (min(pts["p"]) <= 0)
            yield (flux, step, time, *divmod(i, 64), m[21], m[27], e.min(), pts["p"].min(), int(m[2]))


if __name__ == "__main__":
    totals = []
    hll, hllc = check("hll", totals), check("hllc", totals)
    write_csv("totals", "flux steps resets split_visits split_pairs distinct_split_resets peak final", totals)
    assert hll[hll["flips"] > 0][0]["v"] == 1171
    assert not hllc["flips"].any()
    write_csv("onset", "flux threshold visit step phase map x y other_x other_y max_rho split_pairs",
              [*milestones("hll", hll), *milestones("hllc", hllc)])
    write_csv("corners", "x y node failed_mask mean_rho theta phi raw_e minmod_e rho mx my energy e pressure", corners())
    write_csv("reset", "run visit step phase resets extra split_pairs max_rho max_bound max_post",
              controls(hll))
    write_csv("factor", "run first_step last_step initial_rho_error peak_rho_error final_rho_error split_pairs",
              windows(hll))
    write_csv("front", "x y rho upper amplitude_over_mean theta phi slope limited_slope", front(hll))
    write_csv("presplit", "solver steps resets split_pairs max_rho max_phi max_factor_term max_post",
              [presplit("hll", hll), presplit("hllc", hllc)])
    write_csv("shock", "solver step stage_time x y mean_rho mean_energy min_e min_pressure failed_mask",
              compare_shock(hllc))
