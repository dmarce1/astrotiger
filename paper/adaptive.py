"""Recompute the adaptive comparisons and write the paired limiter table."""
from collections import defaultdict
from csv import DictReader
from pathlib import Path
from statistics import median


def rows(name):
    with (Path(__file__).parent / "studies" / "adaptive" / (name + ".csv")).open() as f:
        return list(DictReader(f))


def stellar():
    data = rows("balanced")
    n = [int(r["width"]) for r in data]
    d = [float(r["analytic_ppm"]) for r in data]
    retained = [float(r["retained_pct"]) for r in data]
    div = [float(r["initial_div_rms"]) for r in data]
    assert n == [8, 12, 16, 20, 24, 32] and min(d) == d[2]
    assert retained == sorted(retained) and (retained[0], retained[-1]) == (86.35, 99.98)
    assert div == sorted(div, reverse=True)
    for start, order in ((0, 2.86), (3, 0.82)):
        a, b, c = n[start:start+3]
        x, y, z = d[start:start+3]
        ratio = (x - y) / (y - z)
        lo, hi = 0., 5.
        for _ in range(48):
            p = (lo + hi) / 2
            if ((b/a)**p - 1) / (1 - (b/c)**p) < ratio:
                lo = p
            else:
                hi = p
        assert round(p, 2) == order


def performance():
    gravity = rows("trees")
    assert len(gravity) == 324
    t = {}
    for r in gravity:
        if r["nodes"] != "4":
            continue
        key = (r["boundary"], int(r["n"]), int(r["sites"]), r["solver"])
        assert key not in t
        t[key] = median(float(r[f"f{i}_ms"]) for i in (1, 2, 3))
        assert t[key] == float(r["force_ms"])
    for case, gain in (("periodic", 1.62), ("isolated", 1.65)):
        for n in (64, 128, 256):
            for m in (4, 8, 16, 32, 64):
                assert t[case, n, m, "ordered"] > t[case, n, m, "combined"]
        assert round(t[case, 256, 64, "ordered"] / t[case, 256, 64, "combined"], 2) == gain
        assert min((t[case, 256, m, "combined"], m) for m in (4, 8, 16, 32, 64))[1] == 32
    assert t["periodic", 64, 64, "tree"] < t["periodic", 64, 64, "combined"]
    pressure = defaultdict(list)
    for r in rows("pressure"):
        pressure[r["mesh"]].append(int(r["baseline_ns"]) / int(r["reuse_ns"]))
    gains = [median(v) for v in pressure.values()]
    assert len(gains) == 3 and all(len(v) == 16 and min(v) > 1 for v in pressure.values())
    assert [round(f(gains), 4) for f in (min, max)] == [1.1497, 1.1574]
    paired = sorted((int(r["leaves"]), float(r["matched_old_gpu_ms"]),
                     float(r["matched_new_gpu_ms"])) for r in rows("ampere")
                    if r["matched_old_gpu_ms"])
    assert len(paired) == 9 and paired[0][0] == 160 and paired[-1][0] == 655360
    assert paired[0][1] < paired[0][2] and all(a > b for _, a, b in paired[1:])
    _, a, b = paired[-1]
    assert (round(a, 2), round(b, 2), round(100*(1-b/a), 1)) == (360.28, 299.14, 17.0)


def limiter_table():
    pairs = defaultdict(dict)
    for r in rows("detector"):
        group = (r["eos"], r["case"], r["integrator"])
        pair = pairs[group].setdefault(r["pair"], {})
        active = float(r["threshold"]) > 0
        assert active not in pair and float(r["threshold"]) in (0., .03)
        pair[active] = r
    assert len(pairs) == 5
    print(r"""\begin{table}[!ht]
\centering
\caption{Effect of Selective Limiting on a Newtonian DG Step Sequence}\label{tab:fs}
\begin{tabular}{llrrrr}
\toprule
Gas and problem & Stepper & $t_0$ (ms) & $t_s$ (ms) & Paired ratio & $\Delta L^1_\rho$ (\%) \\
\midrule""")
    for (eos, problem, scheme), group in sorted(pairs.items(), reverse=True):
        assert len(group) == 6
        assert sum(int(g[True]["slot"]) for g in group.values()) == 3
        assert all(g[True]["steps"] == g[False]["steps"] for g in group.values())
        t, err = [], []
        for active in (False, True):
            t.append([1e3 * float(g[active]["seconds"]) for g in group.values()])
            errors = {float(g[active]["rho_l1"]) for g in group.values()}
            err.append(errors.pop())
            assert not errors
        gain = [a/b for a, b in zip(*t)]
        change = 100 * (err[1]/err[0] - 1)
        name = "Ideal" if eos == "ideal" else "Helmholtz"
        print(f"{name}, {problem.title()} & {scheme.upper()} & "
              f"{median(t[0]):.2f} & {median(t[1]):.2f} & {median(gain):.3f} & "
              f"{change:+.3f}" + r" \\")
    print(r"""\bottomrule
\end{tabular}
\tablecomments{The two times are separate medians with a full sweep and with the detector, respectively. The ratio is the median of six paired values of $t_0/t_s$. Positive error changes denote a larger density error with the detector.}
\end{table}""")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the archive checks.")
    stellar()
    performance()
    limiter_table()
