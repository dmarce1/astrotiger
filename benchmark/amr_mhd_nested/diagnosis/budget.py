"""Partition the change in squared error scaled by n^6, and compare same-state flux pairs."""
import itertools
import math
from pathlib import Path

from split import parse, save


def fit(rows, ns):
    x = [math.log(n) for n in ns]
    y = [math.log(rows[n]["b_l2"]) for n in ns]
    mean = sum(x) / len(ns)
    return sum((mean-a)*b for a, b in zip(x, y)) / sum((a-mean)**2 for a in x)


def read(folder, model="strip", flux="hlld", step="cfl", sub=0):
    depth = int(model == "cube")
    data = {}
    for path in folder.glob(f"{model}-*-{depth}-{sub}-{flux}-{step}.log"):
        row = list(parse(path, False))[-1]
        data[row["n"]] = row
    return data


def partition(name, rows):
    degrees = ["deg0", "deg1", "deg2", "deg3", "deg4"]
    ns = sorted(rows)
    print(name, " n   B/h^3   degree 0,1,2,3,4+ scaled norms  interface RMS   interface share of E^2")
    for n, r in sorted(rows.items()):
        near = r["interface_b_rms"]**2*r["interface_volume"]/r["b_l2"]**2
        print(n, *(f"{r[k]*n**3:.5f}" for k in ["b_l2", *degrees]), f"{r['interface_b_rms']:.6g}", near)
    for a, b in [(8, 16), (8, 20), (12, 16), (16, 24), (16, 32), (32, 64), (64, 128), (128, 256)]:
        if a in ns and b in ns:
            def growth(k):
                return (b**3*rows[b][k])**2 - (a**3*rows[a][k])**2
            print(a, b, "order", round(fit(rows, [a,b]), 6), "fractions",
                  *(round(growth(k)/growth("b_l2"), 4) for k in degrees))
    if len(ns) >= 3:
        print("fit", ns, fit(rows, ns), "last three", fit(rows, ns[-3:]))


def main():
    folder = Path("runs")
    standard = read(folder)
    partition("strip", standard)
    for sub in [0, 1]:
        if rows := read(folder, "cube", sub=sub):
            partition("AMR " + str(sub), rows)
    factors = []
    for fluid, induction in itertools.product(["hlld", "hll"], repeat=2):
        path = folder if fluid == induction else Path("exchange/runs")
        rows = read(path, flux=fluid)
        if rows:
            print("fluid", fluid, "CT", induction)
            for n in [16, 32, 64]:
                r = rows[n]
                rate = fit(rows, [n//2, n]) if n > 16 else 0
                print(n, r["b_l2"], rate, r["deg4"]*n**3)
                factors.append(dict(fluid=fluid, induction=induction, n=n, b_l2=r["b_l2"],
                                    rate=rate or "", scaled_high=r["deg4"]*n**3,
                                    divergence=r["divergence"], jump=r["jump"]))
    save("fluxes.csv", factors)
    small = read(folder, step="small")
    print("step cap", [(n, round(r["cycles"]/standard[n]["cycles"], 4),
                        round(r["b_l2"]/standard[n]["b_l2"]-1, 8)) for n, r in sorted(small.items())])
    modes = []
    for path in Path("more/runs").glob("strip-*.log"):
        n = int(path.stem.split("-")[1])
        for first, second in zip(parse(folder / path.name, False), parse(path, False), strict=True):
            assert first["cycles"] == second["cycles"]
            assert abs(first["b_l2"] - second["b_l2"]) < 1e-14
        last = dict(s.split("=") for s in path.read_text().splitlines()[-1].split())
        modes.append(dict(n=n, **{k: float(v) for k, v in last.items() if k.startswith("mode")}))
    modes.sort(key=lambda r: r["n"])
    assert [r["n"] for r in modes] == [8, 12, 16, 20, 24, 32, 48, 64, 96, 128]
    save("shapes.csv", modes)
    for a, b in [(8, 16), (16, 32), (32, 64)]:
        def delta(r):
            return (b**3*r[b])**2 - (a**3*r[a])**2
        den = delta({i: standard[i]["b_l2"] for i in [a,b]})
        values = {k: delta({m["n"]: m[k] for m in modes})/den for k in modes[0] if k != "n"}
        print("modes", a, b, sorted(values.items(), key=lambda p: -p[1])[:6])


if __name__ == "__main__":
    main()
