"""Read complete wave logs, accounting for the multiplicity of a phase cell."""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path

fields = ["b_l2", "m_l2", "rho_l2", "p_l2", "wave", "density", "interface_b_rms",
          "b0", "b1", "b2", "deg0", "deg1", "deg2", "deg3", "deg4", "longitudinal",
          "transverse", "p2", "high"]
diagnostics = ["time", "cycles", "fine_steps", "divergence", "jump", "drift", "min_gauss_p",
               "correction", "p2_change", "interface_volume"]
bands = [f"{prefix}{d}" for prefix in ("par", "near") for d in range(5)]


def parse(path, partial):
    model, width, depth, sub, flux, step = path.stem.split("-")
    n, depth, sub = int(width), int(depth), int(sub)
    lines = path.read_text().splitlines()
    if partial and (not lines or "status=complete" not in lines[-1]):
        return
    assert "status=complete" in lines[-1], path
    info = dict(s.split("=") for s in next(l for l in lines if l.startswith("n=")).split())
    assert (n, depth, sub) == tuple(int(info[k]) for k in ("n", "depth", "sub"))
    assert info["solver"] == flux and int(info["mixed"]) == 6 * n**2 * depth
    assert int(info["cells"]) == (n if model == "strip" else n**3 * (8 + 7*depth) // 8)
    outputs = [l for l in lines if "status=" in l]
    assert len(outputs) == 3
    for frac, line in zip([0, 0.25, 1], outputs):
        r = dict(s.split("=", 1) for s in line.split())
        m = {k: float(v) for k, v in r.items() if k != "status"}
        assert all(math.isfinite(x) for x in m.values())
        assert abs(m["time"] * math.sqrt(3) - frac) < 1e-14
        assert m["fine_steps"] == m["cycles"] * 2**(depth * sub)
        if model == "strip":
            for k in ("b_l2", "m_l2", "rho_l2", "p_l2", "correction"):
                m[k] *= n
            for k in ("wave", "density", "drift"):
                m[k] *= n**2
        norm = lambda prefix, degrees: math.hypot(*(m[f"{prefix}{l}"] for l in degrees))
        m["longitudinal"] = norm("par", range(5))
        m["transverse"] = math.sqrt(max(0, m["b_l2"]**2 - m["longitudinal"]**2))
        m["p2"] = norm("deg", range(3))
        m["high"] = norm("deg", range(3, 5))
        for check in (norm("b", range(3)), norm("deg", range(5))):
            assert abs(check - m["b_l2"]) < 1e-13, (path, check, m["b_l2"])
        if depth:
            assert abs(norm("near", range(5)) -
                       math.sqrt(m["interface_volume"]) * m["interface_b_rms"]) < 1e-13
        assert max(m["divergence"], m["jump"], m["drift"], m["p2_change"]) < 1e-10
        yield dict(model=model, depth=depth, sub=sub, flux=flux, step=step, n=n, fraction=frac,
                   **{k: m[k] for k in fields + diagnostics + bands})


def save(name, rows):
    with open(name, "w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--prior", default="../errors.csv")
    args = parser.parse_args()
    series = defaultdict(dict)
    for path in sorted(Path("runs").glob("*.log")):
        for row in parse(path, args.partial):
            key = tuple(row[k] for k in ("model", "depth", "sub", "flux", "step", "fraction"))
            series[key][row["n"]] = row
    with open(args.prior) as f:
        old = {(int(r["depth"]), int(r["sub"]), int(r["n"]), float(r["fraction"])): r
               for r in csv.DictReader(f) if r["projection"] == "on"}
    rates, samples = [], []
    overlap = {"uniform": [], "AMR": []}
    for key, group in sorted(series.items()):
        model, d, c, flux, step, frac = key
        last = None
        if frac == 1:
            print(model, d, c, flux, step, "   n    B L2    rate   e/h^3    mean   d1    d2    d3    d4+   parallel   P2    high")
        for n, r in sorted(group.items()):
            samples.append(r)
            if flux == "hlld" and step == "cfl":
                other = old.get((d, c, n, frac))
                if model == "strip" and n in series.get(("cube", d, c, flux, step, frac), {}):
                    other = series["cube", d, c, flux, step, frac][n]
                if other:
                    assert r["cycles"] == float(other["cycles"])
                    diff = abs(float(other["b_l2"]) - r["b_l2"])
                    overlap["AMR" if d else "uniform"].append(diff)
                    assert diff < 1e-14, (key, n, diff)
            if last and frac:
                slopes = {k: round(math.log(last[k] / r[k]) / math.log(n/last["n"]), 5)
                          if r[k] and last[k] else "" for k in fields}
                rates.append(dict(model=model, depth=d, sub=c, flux=flux, step=step,
                                  fraction=frac, lower=last["n"], upper=n, **slopes))
            if frac == 1:
                print(f"{n:4d} {r['b_l2']:.6g}", slopes["b_l2"] if last else "-",
                      f"{r['b_l2']*n**3:.4f}",
                      *(f"{r[k]/r['b_l2']:.3f}" for k in fields[10:]))
            last = r
    print("snapshots", len(samples))
    for label, diffs in overlap.items():
        print(label, "cross-checks", len(diffs), "max abs B norm difference", max(diffs, default=0))
    for k in ("divergence", "jump", "drift"):
        print(k, max(r[k] for r in samples))
    if not args.partial:
        assert len(overlap["uniform"]) == 15 and len(overlap["AMR"]) == 18
        assert len(samples) == 99
        for d in (0, 1):
            group = [r for r in samples if r["depth"] == d]
            print("depth", d, "maxima", {k: max(r[k] for r in group)
                  for k in ("divergence", "jump", "drift", "p2_change")},
                  "min pressure", min(r["min_gauss_p"] for r in group))
        save("fields.csv", samples)
        save("rates.csv", rates)


if __name__ == "__main__":
    main()
