"""Validate the convergence runs, including pairs and the coarse/fine interface mask."""
import csv
from collections import defaultdict
import math
from pathlib import Path

metrics = "b_l2 m_l2 wave density rho_l2 p_l2 interface_b_rms".split()


def fields(line):
    return dict(item.split("=", 1) for item in line.split())


def read(path):
    proj, n, depth, sub = path.stem.split("-")
    n, depth, sub = int(n), int(depth), int(sub)
    lines = path.read_text().splitlines()
    info = fields(next(line for line in lines if line.startswith("n=")))
    assert (n, depth, sub) == tuple(int(info[k]) for k in ("n", "depth", "sub"))
    assert n % 4 == 0 and info["solver"] == "hlld"
    assert int(info["mixed"]) == 6 * depth * n**2
    counts = [7 * n**3 // 8] * depth + [n**3]
    assert [int(info[f"l{i}"]) for i in range(4)] == counts + [0] * (3 - depth)
    steps = sum(c << (i * sub) for i, c in enumerate(counts))
    shell = (6 * (n // 2)**2 + (n**3 - (n - 2)**3) / 8) / n**3
    volume = sum(shell / 8**i for i in range(depth))
    samples = [fields(line) for line in lines if "status=" in line]
    assert samples[0]["status"] == "initial" and float(samples[0]["time"]) == 0
    assert samples[-1]["status"] in ("complete", "failed"), path
    stop = float(info["stop"])
    if samples[-1]["status"] == "complete":
        assert float(samples[-1]["time"]) == stop
    else:
        assert proj == "off" and "failure No admissible patch MHD timestep" in lines
    result = []
    for s in samples:
        status = s.pop("status")
        row = {k: float(v) for k, v in s.items()}
        assert all(math.isfinite(v) for v in row.values())
        assert row["fine_steps"] == row["cycles"] * 2**(depth * sub)
        assert row["updates"] == row["cycles"] * steps
        assert abs(row["interface_volume"] - volume) < 1.e-11
        assert max(row["divergence"], row["jump"], row["drift"], row["p2_change"]) < 1.e-11
        if proj == "on" and status != "initial":
            assert row["correction"] < 1.e-11 and row["min_gauss_p"] > 0
        frac = row["time"] * math.sqrt(3)
        if status != "failed":
            frac = round(frac, 2)
            assert frac in (0, .25, 1) and abs(frac - row["time"] * math.sqrt(3)) < 1.e-14
        result.append(dict(depth=depth, sub=sub, projection=proj, n=n, fraction=frac,
                           status=status, **s))
    assert result[1]["fraction"] == .25 or result[1]["status"] == "failed"
    return result


def order(series, sizes, key):
    x = [math.log(n) for n in sizes]
    y = [math.log(float(series[n][key])) for n in sizes]
    avg = sum(x) / len(x)
    return round(sum((avg - a) * b for a, b in zip(x, y)) / sum((a - avg)**2 for a in x), 6)


def save(path, rows):
    with open(path, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    runs = {}
    groups = defaultdict(dict)
    rows = []
    for file in sorted(Path("runs").glob("*.log")):
        samples = read(file)
        for r in samples:
            d, c, f, p, n = (r[k] for k in ("depth", "sub", "fraction", "projection", "n"))
            if r["status"] == "failed":
                print("failed", file, f)
            else:
                groups[d, c, f, p][n] = r
            rows.append(r)
        runs[d, c, p, n] = samples
    for (d, c, p, n), samples in runs.items():
        if not d and c:
            other = runs[d, 0, p, n]
            assert [dict(s, sub=0) for s in samples] == other
        if p == "off":
            other = runs[d, c, "on", n]
            assert dict(samples[0], projection="on") == other[0]
    rows.sort(key=lambda r: (r["depth"], r["sub"], r["projection"], r["n"], r["fraction"]))
    save("errors.csv", rows)
    slopes = []
    for (d, c, f, p), group in sorted(groups.items()):
        keys = metrics[:] if f else ["b_l2", "m_l2", "correction"]
        if d == 0 and "interface_b_rms" in keys:
            keys.remove("interface_b_rms")
        other = groups.get((d, c, f, "off" if p == "on" else "on"), {})
        sizes = sorted(group)
        common = sorted(group.keys() & other.keys())
        fits = [("all", sizes), ("matched", common)]
        fits.extend(("pair", [a, b]) for a, b in zip(sizes, sizes[1:]))
        for kind, ns in fits:
            if len(ns) < 2 or (kind == "matched" and sizes == common):
                continue
            rates = {key: order(group, ns, key) for key in keys}
            slopes.append(dict(depth=d, sub=c, fraction=f, projection=p, fit=kind,
                               widths=" ".join(map(str, ns)), **rates))
            if kind != "pair":
                print(d, c, f, p, kind, ns, *(f"{k}={v:.3f}" for k, v in rates.items()))
    columns = ["depth", "sub", "fraction", "projection", "fit", "widths", *metrics, "correction"]
    save("orders.csv", [{k: r.get(k, "") for k in columns} for r in slopes])
    print(len(runs), "runs,", len(rows), "samples")
    for k in ("divergence", "jump", "p2_change", "drift"):
        print(k, max(float(r[k]) for r in rows if r["projection"] == "on"))


if __name__ == "__main__":
    main()
