"""Reduce verified per-locality profiles. No timestamps compared across hosts."""
import csv
from collections import defaultdict
import math
from pathlib import Path
from statistics import median
import sys


phases = "smooth halo defect prolong remap boundary source restore residual fold chain vote".split()
widths = [2**i for i in range(1, 8)]
keys = "nodes sites n boundary mode coarse".split()


def require(ok, context):
    if not ok:
        raise ValueError(context)


def records(path):
    groups = defaultdict(lambda: defaultdict(dict))
    verified = False
    with path.open() as stream:
        for row in csv.reader(stream):
            if row == ["MG_VERIFIED"]:
                verified = True
            if row[:1] != ["MG"]:
                continue
            require(len(row) == 57 and not verified, row)
            key = tuple(row[1:7])
            rep, rank = map(int, row[7:9])
            data = list(map(float, row[9:]))
            require(all(map(math.isfinite, data)) and rank not in groups[key][rep], row)
            groups[key][rep][rank] = data
    require(verified and groups, path)
    placements = {(k[0], k[1]) for k in groups}
    require(len(placements) == 1, path)
    _, peers = placements.pop()
    expected = {(str(n), b, "0", "4") for n in (64, 128) for b in ("periodic", "isolated")}
    if int(peers) > 1:
        for n in ("64", "128"):
            expected.update((n, "periodic", str(mode), str(cut))
                            for mode, cut in [(1, 4), (2, 4), (2, 16), (2, 32), (0, 32)])
            expected.update((n, "isolated", "0", cut) for cut in ("16", "32"))
    require({key[2:] for key in groups} == expected, path)
    return groups


def topology(key, cycles, sums):
    _, peers, n, boundary, mode, cut = key
    p, n, cut = int(peers), int(n), int(cut)
    ring = boundary == "periodic"
    total = 0
    for i, m in enumerate(widths):
        a = min(p, m // 2) if cut < m <= n else 1
        rounds = 8 * cycles if a > 1 else 0
        total += rounds
        edges = (a if a == 2 else 2 * a) if ring else 2 * (a - 1)
        expected = [rounds * (p if ring else a), rounds * edges,
                    rounds * 8 * (a if ring else a - 1) * m * m]
        require(expected == [sums[k + i] for k in (27, 34, 41)], (key, m, expected))
    return total if ring and mode == "0" else 0


def summary(key, reps):
    p = int(key[1])
    require(set(reps) == {-1, 0, 1, 2}, key)
    trace = reps[-1]
    for rows in reps.values():
        require(sorted(rows) == list(range(p)), key)
        worst = max(row[3] for row in rows.values())
        for rank, row in rows.items():
            require(row[:2] == trace[0][:2] and row[4:6] == trace[rank][4:6], key)
            require(abs(worst - row[2]) < 1.e-6 and 0 <= row[1] <= 1.e-11, key)
    critical = max(trace, key=lambda rank: trace[rank][3])
    row = trace[critical]
    require(all(t[6:8] == row[6:8] and sum(t[8:20]) <= t[3] + 1.e-5
                and abs(sum(t[20:27]) - t[9]) < 1.e-5 for t in trace.values()), key)
    sums = [sum(values) for values in zip(*trace.values())]
    rounds = topology(key, int(row[0]), sums)
    timed = [reps[i][0][2] for i in range(3)]
    result = dict(zip(keys, key))
    result.update(cycles=int(row[0]), residual=row[1], median_ms=median(timed),
                  t1_ms=timed[0], t2_ms=timed[1], t3_ms=timed[2],
                  packets=int(sums[4]), bytes=int(sums[5]),
                  halo_packets=int(sum(sums[34:41])), halo_bytes=int(sum(sums[41:48])),
                  halo_all_to_all=rounds,
                  other_all_to_all=int(row[7]) if key[3:5] in
                  (("periodic", "0"), ("periodic", "1")) and p > 1 else 0,
                  all_reduce=int(row[6]) if p > 1 else 0, trace_rank=critical, trace_ms=row[3])
    result.update(zip((phase + "_ms" for phase in phases), row[8:20]))
    result.update((f"mean_{name}_ms", round(total / p, 6))
                  for name, total in zip(phases, sums[8:20]))
    result.update(zip((f"halo{m}_ms" for m in widths), row[20:27]))
    return result


def main(paths):
    rows = []
    for path in paths:
        for key, reps in records(Path(path)).items():
            rows.append(summary(key, reps))
    require(len({tuple(r[k] for k in keys) for r in rows}) == len(rows), "Duplicate run")
    writer = csv.DictWriter(sys.stdout, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    seen = {}

    def match(row):
        return tuple(row[k] for k in keys if k != "mode")

    original = {match(r): r for r in rows if r["mode"] == "0"}
    for row in rows:
        base = tuple(row[k] for k in ("n", "boundary"))
        solution = row["cycles"], row["residual"]
        require(seen.setdefault(base, solution) == solution, row)
        if match(row) in original:
            baseline = original[match(row)]
            require(all(baseline[k] == row[k] for k in
                        ("bytes", "packets", "halo_bytes", "halo_packets", "all_reduce")), row)
        writer.writerow(row)


if __name__ == "__main__":
    main(sys.argv[1:])
