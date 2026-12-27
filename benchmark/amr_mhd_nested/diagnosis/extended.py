"""Measure 48³ and 64³ wave logs, or verify the rates from the archived samples."""
import argparse
import csv
import math
from pathlib import Path

from budget import fit
from split import save

HERE = Path(__file__).resolve().parent
COUNTS = ("cycles", "fine_steps", "updates")
FIELDS = ("time", *COUNTS, "b_l2", "rho_l2", "m_l2", "p_l2", "wave", "density",
          "interface_b_rms", "divergence", "jump", "drift", "min_rho", "min_gauss_p",
          "p2_change", "b0", "b1", "b2", "deg0", "deg1", "deg2", "deg3", "deg4")


def read_log(directory, n, sub):
    path = directory / f"cube-{n}-1-{sub}-hlld-cfl.log"
    lines = path.read_text().splitlines()
    assert len(lines) >= 11 and "status=complete" in lines[-1], path
    patches = [list(map(int, line.split()[1:])) for line in lines if line.startswith("patch ")]
    assert len(patches) == 7
    assert [p for p in patches if p[0]] == [[1, *([n//2]*3), *([3*n//2]*3)]]
    header = dict(word.split("=") for word in lines[7].split())
    coarse, fine = 7*n**3//8, n**3
    for name, expected in dict(n=n, depth=1, sub=sub, patches=7, cells=coarse+fine,
                               mixed=6*n*n, l0=coarse, l1=fine, l2=0, l3=0).items():
        assert int(header[name]) == expected, (path, name)
    assert header["solver"] == "hlld" and float(header["cap"]) == 1.
    assert math.isclose(float(header["stop"]), 1/math.sqrt(3), rel_tol=1e-14)
    assert int(header["l1"])/(2*n)**3 == 1/8
    # One coarse cell layer and the outer shell of the refined cube.
    volume = 6*(n//2)**2/n**3 + (n**3-(n-2)**3)/(2*n)**3
    outputs = lines[8:]
    for i, line in enumerate(outputs):
        data = dict(s.split("=") for s in line.split())
        status = data.pop("status")
        assert status == ("initial" if i == 0 else "complete" if i == len(outputs)-1 else "progress")
        r = {k: float(v) for k, v in data.items()}
        assert all(math.isfinite(v) for v in r.values()), path
        assert abs(r["interface_volume"] - volume) < 1e-12
        near = math.hypot(*(r[f"near{d}"] for d in range(5)))
        assert abs(near - r["interface_b_rms"]*math.sqrt(volume)) < 1e-13
        yield dict(n=n, sub=sub, fraction=r["time"]*math.sqrt(3), **{k: r[k] for k in FIELDS})


def samples(directory):
    cases = [(n, sub) for n in (48, 64) for sub in (0, 1)]
    if directory:
        rows = [r for n, sub in cases for r in read_log(directory, n, sub)]
    else:
        with (HERE / "extended_samples.csv").open() as f:
            rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    for r in rows:
        assert all(math.isfinite(v) for v in r.values())
        for k in ("n", "sub", *COUNTS):
            assert int(r[k]) == r[k]
            r[k] = int(r[k])
        n, sub = r["n"], r["sub"]
        assert (n, sub) in cases
        assert abs(r["fraction"] - r["time"]*math.sqrt(3)) < 1e-14
        assert r["fine_steps"] == (1 + sub)*r["cycles"]
        assert r["updates"] == (7*n**3//8)*r["cycles"] + n**3*r["fine_steps"]
        assert r["min_gauss_p"] > 0 and r["min_rho"] > 0
        for k in ("divergence", "jump", "p2_change", "drift"):
            assert 0 <= r[k] < 1e-10
        for prefix, count in [("b", 3), ("deg", 5)]:
            assert abs(math.hypot(*(r[f"{prefix}{i}"] for i in range(count))) - r["b_l2"]) < 1e-13
    initial = {}
    for n, sub in cases:
        run = [r for r in rows if (r["n"], r["sub"]) == (n, sub)]
        start = {k: run[0][k] for k in FIELDS}
        initial.setdefault(n, start)
        assert start == initial[n]
        assert run[0]["fraction"] == 0 and abs(run[-1]["fraction"]-1) < 1e-14
        assert all(a["fraction"] < b["fraction"] for a, b in zip(run, run[1:]))
        quarter, = (r for r in run if abs(r["fraction"] - .25) < 1e-14)
        last = run[-1]["cycles"]
        expected = set(range(0, last, 32)) | {quarter["cycles"], last}
        assert [r["cycles"] for r in run] == sorted(expected)
        print(n, sub, "snapshots", len(run), "maxima",
              {k: max(r[k] for r in run) for k in ("divergence", "jump", "drift", "p2_change")},
              "min pressure", min(r["min_gauss_p"] for r in run))
    return rows


def rates(snapshots):
    widths = [32, 48, 64]
    with (HERE / "fields.csv").open() as f:
        prior = {(r["model"], int(r["sub"]), int(r["n"])): r for r in csv.DictReader(f)
                 if r["flux"] == "hlld" and r["step"] == "cfl" and float(r["fraction"]) == 1
                 and (r["model"] == "strip" or r["depth"] == "1")}
    results = []
    for sub in (0, 1):
        rows = {32: {k: float(prior["cube", sub, 32][k]) for k in
                     ("b_l2", "rho_l2", "m_l2", "p_l2", "wave", "density",
                      "interface_b_rms", "divergence", "jump")}}
        rows.update({r["n"]: r for r in snapshots if r["sub"] == sub and abs(r["fraction"]-1) < 1e-14})
        for j, n in enumerate(widths):
            def order(k):
                if j:
                    last = widths[j-1]
                    return math.log(rows[last][k]/rows[n][k])/math.log(n/last)
                return ""
            r = rows[n]
            u = float(prior["strip", 0, n]["b_l2"])
            results.append(dict(n=n, sub=sub, b_l2=r["b_l2"], order=order("b_l2"),
                                rho_l2=r["rho_l2"], rho_order=order("rho_l2"),
                                m_l2=r["m_l2"], m_order=order("m_l2"),
                                p_l2=r["p_l2"], p_order=order("p_l2"),
                                wave_l1=r["wave"], wave_order=order("wave"),
                                density_l1=r["density"], density_order=order("density"),
                                scaled=n**3*r["b_l2"], uniform_ratio=r["b_l2"]/u,
                                interface_rms=r["interface_b_rms"], interface_order=order("interface_b_rms"),
                                divergence=r["divergence"], jump=r["jump"]))
        print("sub", sub, "fit", fit(rows, widths), "doubling", fit(rows, [32, 64]),
              "48 to 64", results[-1]["order"])
    for a, b in zip(results[:3], results[3:]):
        print(a["n"], "subcycled relative change", b["b_l2"]/a["b_l2"] - 1)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logs", type=Path, nargs="?", help="raw log directory to regenerate both CSVs")
    directory = parser.parse_args().logs
    if not __debug__:
        parser.error("validation requires Python assertions")
    data = samples(directory)
    results = rates(data)
    if directory:
        save("extended_samples.csv", data)
        save("extended_rates.csv", results)
    else:
        with (HERE / "extended_rates.csv").open() as f:
            for r, saved in zip(results, csv.DictReader(f), strict=True):
                assert saved.keys() == r.keys()
                for k, v in r.items():
                    if v == "":
                        assert saved[k] == ""
                    else:
                        assert math.isclose(v, float(saved[k]), rel_tol=1e-12), (k, v, saved[k])


if __name__ == "__main__":
    main()
