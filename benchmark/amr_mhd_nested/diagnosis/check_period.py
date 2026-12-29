"""Check both endpoints of every fine-step pair and compare to the 6fc9ece wave."""
import argparse
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PERIOD = 1 / math.sqrt(3)
ERRORS = ("b_l2", "rho_l2", "m_l2", "p_l2", "wave", "density", "interface_b_rms")
CHECKS = ("div", "mixed", "jump", "end_div", "end_mixed", "end_jump")


def load(path):
    with path.open() as file:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(file)]


def save(path, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def extract(directory, n):
    with (directory / f"w{n}.log").open() as file:
        boxes = [list(map(int, next(file).split()[1:])) for _ in range(7)]
        assert [p for p in boxes if p[0]] == [[1, *([n//2]*3), *([3*n//2]*3)]]
        header = dict(item.split("=") for item in next(file).split())
        assert header["solver"] == "hlld" and float(header["cap"]) == 1
        assert math.isclose(float(header["stop"]), PERIOD, rel_tol=1e-14)
        for name, value in dict(n=n, depth=1, sub=1, patches=7, cells=15*n**3//8,
                                mixed=6*n*n, l0=7*n**3//8, l1=n**3, l2=0, l3=0).items():
            assert int(header[name]) == value
        pairs, outputs = [], []
        status = None
        for line in file:
            data = dict(item.split("=") for item in line.split())
            status = data.pop("status", None)
            r = {k: float(v) for k, v in data.items()}
            assert all(map(math.isfinite, r.values()))
            if status is None:
                pairs.append(dict(n=n, **r))
            else:
                assert status == ("initial" if not pairs else
                                  "complete" if math.isclose(r["time"], PERIOD, rel_tol=1e-14)
                                  else "progress")
                assert r["cycles"] == len(pairs)
                assert r["fine_steps"] == 2*len(pairs)
                assert r["updates"] == len(pairs)*23*n**3//8
                assert r["min_gauss_p"] > 0 and r["min_rho"] > 0
                assert abs(math.hypot(*(r[f"b{i}"] for i in range(3))) - r["b_l2"]) < 1e-13
                outputs.append(dict(n=n, **{k: r[k] for k in (
                    "cycles", "time", *ERRORS, "divergence", "jump", "min_gauss_p", "min_rho")}))
        assert status == "complete"
        return pairs, outputs


def check(pairs, outputs, n):
    assert pairs and outputs
    t = 0.
    for i, r in enumerate(pairs, 1):
        assert r["n"] == n and r["pair"] == i and t < r["mid"] < r["end"] <= PERIOD
        assert math.isclose(r["mid"], .5*(t+r["end"]), rel_tol=5e-16)
        for prefix in ("", "end_"):
            assert 0 <= r[prefix+"div"] < 2e-12
            assert 0 <= r[prefix+"mixed"] <= r[prefix+"jump"] < 2e-12
        t = r["end"]
    assert t == PERIOD
    quarter, = (int(r["pair"]) for r in pairs if r["end"] == PERIOD/4)
    assert [r["cycles"] for r in outputs] == sorted(set(range(0, len(pairs), 32)) |
                                                    {quarter, len(pairs)})
    for r in outputs:
        time = pairs[int(r["cycles"])-1]["end"] if r["cycles"] else 0.
        assert math.isclose(r["time"], time, rel_tol=1e-14)
        assert all(map(math.isfinite, r.values()))
        assert 0 <= r["divergence"] < 2e-12 and 0 <= r["jump"] < 2e-12
        assert r["min_gauss_p"] > 0 and r["min_rho"] > 0
    print(n, len(pairs), "pairs", len(outputs), "snapshots")
    for k in CHECKS:
        peak = max(pairs, key=lambda r: r[k])
        print(k, peak[k], "cycle", int(peak["pair"]))
    return outputs[-1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logs", nargs="?", type=Path, help="regenerate CSV files from w48.log and w64.log")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions enabled")
    baseline = load(HERE / "extended_samples.csv")
    samples = HERE / "period_errors.csv"
    widths = (48, 64)
    errors = [] if args.logs else load(samples)
    old, new, records = {}, {}, {}
    for n in widths:
        path = HERE / f"period_pairs_{n}.csv"
        if args.logs:
            pairs, outputs = extract(args.logs, n)
            records[path] = pairs
            errors.extend(outputs)
        else:
            pairs = load(path)
            outputs = [r for r in errors if r["n"] == n]
        new[n] = check(pairs, outputs, n)
        earlier = [r for r in baseline if r["n"] == n and r["sub"] == 1]
        assert [r["cycles"] for r in outputs] == [r["cycles"] for r in earlier]
        assert earlier[-1]["fraction"] == 1 and earlier[-1]["fine_steps"] == 2*len(pairs)
        old[n] = earlier[-1]
        print(n, "largest absolute change in sampled magnetic L2",
              max(abs(a["b_l2"] - b["b_l2"]) for a, b in zip(outputs, earlier)))
    assert all(r["n"] in widths for r in errors)

    def order(data, k):
        return math.log(data[48][k] / data[64][k]) / math.log(64/48)

    for k in ERRORS:
        print(k, "old", old[48][k], old[64][k], order(old, k),
              "new", new[48][k], new[64][k], order(new, k),
              "relative changes", *(new[n][k]/old[n][k]-1 for n in widths))
    if args.logs:
        for path, pairs in records.items():
            save(path, pairs)
        save(samples, errors)


if __name__ == "__main__":
    main()
