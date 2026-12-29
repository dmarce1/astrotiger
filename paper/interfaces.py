"""Verify recorded comparisons in the interfaces section and emit the stellar table."""
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import median


def rows(name):
    with (Path(__file__).parent / "studies" / "interfaces" / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def gravity():
    groups = defaultdict(dict)
    for r in rows("cutoffs"):
        key = (r["nodes"], r["sites"], r["n"], r["boundary"])
        cutoff = int(r["cutoff"])
        assert cutoff not in groups[key]
        assert median(float(r[f"s{i}_ms"]) for i in (1, 2, 3)) == float(r["solve_ms"])
        groups[key][cutoff] = r
    best = [min(g, key=lambda c: float(g[c]["solve_ms"])) for g in groups.values()]
    assert (len(best), best.count(16)) == (36, 30)
    g = groups["4", "32", "128", "periodic"]
    assert len({r["digest"] for r in g.values()}) == 1
    for col, drop, digits in (("packets", 13.3, 1), ("bytes", 0.37, 2)):
        pct = 100 * (1 - int(g[16][col]) / int(g[4][col]))
        assert round(pct, digits) == drop
    assert int(g[64]["bytes"]) < int(g[16]["bytes"])
    assert float(g[64]["solve_ms"]) > 2 * float(g[16]["solve_ms"])
    data = {}
    for r in rows("scaling"):
        if (r["nodes"], r["sites"]) != ("4", "32"):
            continue
        assert median(float(r[f"f{i}_ms"]) for i in (1, 2, 3)) == float(r["force_ms"])
        data[r["boundary"], r["n"], r["solver"]] = r
    for case, expected, ratio in (("periodic", [398.49, 73.90, 6.83], 1038),
                                  ("isolated", [77.49, 75.13, 18.18], 205)):
        a, b, c = (data[case, "128", m] for m in ("original", "mg", "fft4"))
        assert [round(float(r["force_ms"]), 2) for r in (a, b, c)] == expected
        assert round(float(b["force_l2"]) / float(c["force_l2"])) == ratio
        d = data[case, "128", "fft2"]
        assert float(d["force_ms"]) < float(c["force_ms"])
        assert float(d["force_l2"]) > float(c["force_l2"])


def histories():
    rates = {(r["n"], r["sub"]): r for r in rows("extended_rates")}
    final = {(r["n"], r["sub"]): float(r["b_l2"]) for r in rows("extended_samples")
             if float(r["fraction"]) == 1}
    for sub, expected in (("0", 2.9791), ("1", 2.9797)):
        for n in ("48", "64"):
            assert final[n, sub] == float(rates[n, sub]["b_l2"])
        p = math.log(final["48", sub] / final["64", sub]) / math.log(64 / 48)
        assert math.isclose(p, float(rates["64", sub]["order"]), abs_tol=1e-12)
        assert round(p, 4) == expected
    changes = {int(r["n"]): round(100 * (float(r["shaped_range"]) /
                                        float(r["settled_range"]) - 1), 1)
               for r in rows("bow_shock_shaped_standoff") if float(r["end"]) == 32}
    assert changes == {25: -48.2, 37: -32.2, 49: 2.1, 61: -4.3}
    runs = rows("ader_pascal")
    assert len(runs) == 22
    for r in runs:
        assert r["control_transfer_bytes"] == r["optimized_transfer_bytes"]
        assert r["ader_state_match"] == "True"
    for sm, cells, digits, times in [("61", "40960", 0, [4180, 3160, 109]),
                                      ("80", "655360", 1, [366.7, 366.3, 525.4])]:
        r, = [r for r in runs if r["cells"] == cells and r["sm"] == sm and r["steps"] == "4"]
        assert [round(float(r[k]), digits) for k in
                ("control_gpu_ms", "optimized_gpu_ms", "optimized_cpu_ms")] == times


def table():
    records = rows("stellar_drift")
    assert [int(r["width"]) for r in records] == [8, 12, 16, 20]
    for col in ("grhd_percent", "grmhd_percent"):
        a, b, c, d = (float(r[col]) for r in records)
        assert a < b < 0 < d < c < -b
    print(r"""\begin{table}[!ht]
\centering
\caption{Signed Change in Central Rest Density at $t=2$}\label{tab:tovdrift}
\begin{tabular}{rrrr}
\hline\hline
Elements per axis & Steps & GRHD (\%) & GRMHD (\%) \\
\hline""")
    for r in records:
        print(r"%s & %s & $%s$ & $%s$ \\" %
              (r["width"], r["steps"], r["grhd_percent"], r["grmhd_percent"]))
    print(r"""\hline
\end{tabular}
\end{table}""")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions to verify the recorded comparisons.")
    gravity()
    histories()
    table()
