"""Check every launch and produce comparable timings and exclusive rank profiles."""
from collections import defaultdict
import csv
import math
from pathlib import Path
from statistics import mean, median
import sys


KEYS = "pass nodes sites workers cores n bc".split()
FIELDS = ("setup_ms cold_ms s1 s2 s3 cold_force_ms f1 f2 f3 "
          "phi_l2 force_l2 cycles residual bytes packets digest").split()
PHASE = ("prepare moments moment_comm faces smooth post halo_wait replay restriction "
         "down down_wait up up_wait parked prolong norm vote restore control").split()
WORK = ("serial_wall task_wall chunk_sum chunk_max launches chunks distinct "
        "sends payload remote_sends remote_bytes rounds checks").split()
ALL = PHASE + WORK
TRIALS = "late small large split both repeat".split()


def ensure(condition, reason):
    if not condition:
        raise ValueError(str(reason)[:600])


def launches():
    for sites, workers in ((32, 1), (32, 2), (64, 1), (16, 4), (32, 4), (64, 2),
                           (128, 1), (128, 2), (64, 4)):
        yield "main", 4, sites, workers, 256
    for sites, workers in ((32, 4), (64, 2), (128, 1)):
        yield "main", 4, sites, workers, 128
    yield "local", 1, 32, 2, 256
    for sites, workers in ((64, 4), (64, 2), (32, 4)):
        yield "reverse", 4, sites, workers, 256


def check_mask(path, nodes, sites, workers):
    ranks, cores, hosts = set(), set(), {}
    for line in path.read_text().splitlines():
        if line.startswith("QB_POOL "):
            _, rank, host, cpu, count, *mask = line.split()
            rank = int(rank)
            ensure(int(count) == len(mask) == len(set(mask)) == workers and cpu in mask, line)
            ensure(rank not in ranks and all((host, c) not in cores for c in mask), line)
            ranks.add(rank)
            cores.update((host, c) for c in mask)
            ensure(hosts.setdefault(rank // (sites // nodes), host) == host, line)
    ensure(ranks == set(range(sites)) and len(set(hosts.values())) == nodes, path)


def load(path, expected, nodes, sites, workers, width):
    check_mask(path.with_suffix(".err"), nodes, sites, workers)
    verified = False
    trials, marks = {}, defaultdict(dict)
    with path.open() as stream:
        for r in csv.reader(stream):
            if r == ["QB_VERIFIED"]:
                ensure(not verified, path)
                verified = True
            if not r or r[0] not in ("QB", "P"):
                continue
            ensure(not verified, path)
            if r[0] == "P":
                bc, method, rank = r[1], r[2], int(r[3])
                size = 3 + (9 * len(ALL) if method == "trace" else 0)
                group = marks[bc, method]
                ensure(rank not in group and len(r) == 4 + 3 * size, (rank, path, len(r)))
                data = list(map(float, r[4:]))
                ensure(all(math.isfinite(x) and x >= 0 for x in data), (rank, path))
                group[rank] = [data[i:i + size] for i in range(0, len(data), size)]
                continue
            ensure(len(r) == 7 + len(FIELDS) and list(map(int, r[1:4])) == [nodes, sites, width], r)
            bc, method = r[4:6]
            ensure((bc, method) not in trials and int(r[6]) == (0 if method == "fft4" else 16), r)
            row = dict(zip(FIELDS, r[7:]))
            for k in FIELDS[:-1]:
                row[k] = int(row[k]) if k in ("cycles", "bytes", "packets") else float(row[k])
                ensure(math.isfinite(row[k]) and row[k] >= 0, row)
            row["solve_ms"] = median(row[k] for k in ("s1", "s2", "s3"))
            row["force_ms"] = median(row[k] for k in ("f1", "f2", "f3"))
            ensure(0 < row["solve_ms"] <= row["force_ms"], row)
            ensure(row["residual"] <= 1.e-11 and (method == "fft4") == (row["cycles"] == 0), row)
            trials[bc, method] = row
    ensure(verified and set(trials) == {(b, m) for b in ("periodic", "isolated")
                                       for m in expected}, path)
    ensure(set(marks) == {key for key in trials if key[1] in ("trace", "fft4")}, path)
    for key, ranks in marks.items():
        ensure(set(ranks) == set(range(sites)), (key, path))
        for i in range(3):
            peak = max(r[i][0] for r in ranks.values())
            ensure(abs(peak - trials[key][f"s{i+1}"]) < 1.e-4, (path, key, i, peak))
    return trials, marks


def active(n, sites, m, rank):
    finest = min(n // 2, sites)
    owners = finest if m == n else (1 if m <= 16 else min(m // 2, sites))
    return rank < finest and rank % (finest // owners) == 0


def profile(key, summary, ranks, fft):
    # Pick the actual sample attaining the median slowest-rank wall time.
    # Keep its rank zero (active through the bottom solve), its slowest
    # rank, and the average over localities distinct. No summed maxima.
    _, _, sites, workers, _, n, _ = key
    med = min(range(3), key=lambda i: abs(max(r[i][0] for r in ranks.values()) - summary["solve_ms"]))
    slow = max(ranks, key=lambda rank: ranks[rank][med][0])
    data = []
    levels = defaultdict(list)
    for rank in range(sites):
        wall, transforms, copies, *raw = ranks[rank][med]
        total = [0.] * len(ALL)
        for i in range(0, len(raw), len(ALL)):
            m = 0 if not i else 2 ** (i // len(ALL))
            row = raw[i:i + len(ALL)]
            total = [a + b for a, b in zip(total, row)]
            if m <= n:
                levels[m].append(row)
            else:
                ensure(not any(row), key)
        if not fft:
            ensure(abs(sum(total[:len(PHASE)]) - wall) < max(.05, wall * .002), (key, wall, total))
            t = dict(zip(ALL, total))
            ensure(t["checks"] == summary["cycles"], (key, t))
            ensure(t["launches"] <= t["distinct"] <= t["chunks"] <= workers * t["launches"], key)
            ensure(t["chunk_max"] <= t["task_wall"] + .001, key)
        data.append([wall, transforms, copies] + total)
    if not fft:
        for k, name in (("sends", "packets"), ("payload", "bytes")):
            ensure(sum(r[3 + ALL.index(k)] for r in data) == summary[name], (k, key))
    records = []
    for label, subset in (("slowest", [data[slow]]), ("root", [data[0]]), ("mean", data)):
        kind = "fft4" if fft else "trace"
        row = [mean(v) for v in zip(*subset)]
        records.append([*key, kind, med + 1, slow, label, *row])
    grids = []
    for m in sorted(levels, reverse=True):
        grid = levels[m]
        owners = [r for i, r in enumerate(grid) if not m or active(n, sites, m, i)]
        times = [mean(col) for col in zip(*owners)]
        idle = [r for i, r in enumerate(grid) if m and not active(n, sites, m, i)]
        grids.append([*key, med + 1, m, len(owners), sum(sum(r[:len(PHASE)]) for r in idle) / sites,
                      *times])
    return records, grids


def write(name, header, rows):
    with open(name + ".csv", "w", newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(header)
        for row in rows:
            ensure(len(row) == len(header), name)
            w.writerow([round(x, 10) if isinstance(x, float) and abs(x) > .0001 else x for x in row])


def main(directory):
    hashes, errors, times, records, levels = {}, {}, [], [], []
    for tag, nodes, sites, workers, n in launches():
        screen = n == 256 and (sites, workers) in ((32, 4), (64, 2), (64, 4))
        stem = f"{tag}_{nodes}_{sites}_{workers}_{n}_"
        rows, profiles = {}, {}
        for program, methods in (("plain", ["production", "fft4"]),
                                 ("probe", ["base", "trace"] + (TRIALS if screen else []))):
            values, samples = load(directory / (stem + program + ".csv"), methods,
                                   nodes, sites, workers, n)
            rows.update(values)
            profiles.update(samples)
        for (bc, method), row in sorted(rows.items()):
            key = [tag, nodes, sites, workers, sites * workers, n, bc]
            fft = method == "fft4"
            if not fft:
                signature = tuple(row[k] for k in ("cycles", "residual", "digest", "bytes", "packets"))
                ensure(hashes.setdefault((sites, n, bc), signature) == signature, (key, method, row))
            norm = row["phi_l2"], row["force_l2"]
            old = errors.setdefault((n, bc, fft), norm)
            ensure(all(math.isclose(a, b, abs_tol=1.e-10, rel_tol=1.e-8)
                       for a, b in zip(norm, old)), (key, norm, old))
            times.append([*key, method, *[row[k] for k in FIELDS], row["solve_ms"], row["force_ms"]])
            if (bc, method) in profiles:
                stages, grids = profile(key, row, profiles[bc, method], fft)
                records.extend(stages)
                levels.extend(grids)
    write("samples", KEYS + ["method"] + FIELDS + ["solve_ms", "force_ms"], times)
    write("phases", KEYS + ["method", "sample", "slow_rank", "view", "wall", "transforms",
                            "redistribute"] + ALL, records)
    write("levels", KEYS + ["sample", "width", "active", "idle_ms_per_site"] + ALL, levels)
    print("Verified", len(times), "measurements,", len(records), "profiles,", len(levels), "levels")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
