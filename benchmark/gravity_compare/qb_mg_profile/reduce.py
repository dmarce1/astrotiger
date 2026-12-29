"""Validate matched solver fingerprints, traffic, partition and phase accounting."""
from collections import defaultdict
import csv
import math
from pathlib import Path
from statistics import mean, median
import sys


phases = ("smooth interior halo halo_wait restrict prolong remap remap_wait source restore "
          "residual_scan fold scalar_link vote boundary_eval moment moment_link broadcast").split()
levels = [f"{phase}_{n}" for phase in ("halo", "remap") for n in (32, 64, 128, 256)]
kinds = "halo remap scalar moment broadcast".split()
traffic = [f"{name}_{stat}" for name in kinds for stat in ("sends", "bytes", "cross", "cross_bytes")]


def require(condition, key):
    if not condition:
        raise ValueError(key)


def rows(path, tag, key):
    nodes, peers, n = key
    cpus, hosts, placement = set(), set(), {}
    with path.with_suffix(".err").open() as log:
        for line in log:
            if line.startswith(tag + "_SITE "):
                _, r, host, core = line.split()
                rank = int(r)
                require(0 <= rank < peers and rank not in placement, line)
                require(int(core) >= 0 and (host, core) not in cpus, line)
                placement[rank] = host
                hosts.add(host)
                cpus.add((host, core))
    require(len(cpus) == peers and len(hosts) == nodes, path)
    for r in range(peers):
        require(placement[r] == placement[r // (peers // nodes) * (peers // nodes)], path)
    verified = False
    with path.open() as stream:
        for row in csv.reader(stream):
            if row == [tag + "_VERIFIED"]:
                verified = True
            if row[:1] == [tag]:
                require(not verified and tuple(map(int, row[1:4])) == key, row)
                yield row
    require(verified, path)


def controls(path, key):
    result = {}
    for row in rows(path, "QB", key):
        require(len(row) == 23, path)
        values = list(map(float, row[7:22]))
        require(all(math.isfinite(v) and v >= 0 for v in values), row)
        k = tuple(row[4:6])
        require(k not in result, row)
        result[k] = dict(solve=median(values[2:5]), force=median(values[6:9]),
                         phi=values[9], g=values[10], cycles=int(values[11]), residual=values[12],
                         bytes=int(values[13]), sends=int(values[14]), digest=row[22])
    require(len(result) == 6, path)
    return result


def trial(group, traced):
    peak = group[0][10]
    require(all(row[10] == peak for row in group), group[0][:11])
    local = [list(map(float, row[11:])) for row in group]
    require(all(math.isfinite(x) and x >= 0 for r in local for x in r), group[0][:11])
    require(math.isclose(max(r[0] for r in local), float(peak), abs_tol=1e-8), peak)
    digest = 0
    for r in local:
        digest = ((digest << 9) & ((1 << 64) - 1) | (digest >> 55)) ^ (int(r[3]) << 32 | int(r[4]))
    total = [sum(col) for col in zip(*local, strict=True)]
    common = dict(cycles=int(group[0][8]), residual=float(group[0][9]),
                  phi=math.sqrt(total[5] / total[6]), g=math.sqrt(total[7] / total[8]),
                  digest=f"{digest:016x}", sends=int(total[1]), bytes=int(total[2]))
    if not traced:
        require(len(total) == 11, common)
        return common, dict(peak=float(peak))
    require(all(r[9:11] == local[0][9:11] for r in local), common)
    require(all(sum(r[11:11+len(phases)]) <= r[0] + 1.e-6 for r in local), common)
    average = dict(zip(phases + levels, (x / len(local) for x in total[11:11+len(phases)+len(levels)]),
                       strict=True))
    for name in ("halo", "remap"):
        require(math.isclose(sum(average[f"{name}_{n}"] for n in (32, 64, 128, 256)),
                             average[name] + average[name + "_wait"], abs_tol=1.e-6), common)
    costs = dict(zip(traffic, map(int, total[-len(traffic):]), strict=True))
    for name in ("sends", "bytes", "cross", "cross_bytes"):
        value = sum(costs[k + "_" + name] for k in kinds)
        require(value == common.get(name, value), common)
        costs[name] = value
    costs.update(votes=int(local[0][9]), sums=int(local[0][10]))
    avg = total[0] / len(local)
    return common | costs, dict(peak=float(peak), avg=avg, rest=avg - sum(average[p] for p in phases),
                                **average)


def reduce_file(path):
    key = tuple(map(int, path.stem.split("_")[:3]))
    nodes, peers, n = key
    ref = controls(path.with_name(path.name.replace("_profile", "_compare")), key)
    groups = defaultdict(lambda: defaultdict(list))
    for row in rows(path, "MG", key):
        groups[tuple(row[4:6])][int(row[6])].append(row)
    require(len(groups) == 14, path)
    for (bc, mode), samples in sorted(groups.items()):
        signature, times, traces = {}, [], []
        require(set(samples) == set(range(6)), path)
        for r, group in sorted(samples.items()):
            require([int(row[7]) for row in group] == list(range(peers)), path)
            common, timing = trial(group, r % 2)
            for field, value in common.items():
                require(signature.setdefault(field, value) == value, (path, bc, mode, field))
            (traces if r % 2 else times).append(timing)
        base = ref[bc, "mg"]
        require(signature["cycles"] == base["cycles"] and 0 <= signature["residual"] <= 1.e-11, path)
        same = signature["digest"] == base["digest"]
        if mode in ("base", "stride", "fewer", "delayed"):
            require(same and math.isclose(signature["residual"], base["residual"], rel_tol=1.e-14),
                    (path, bc, mode, signature, base))
        if mode == "base":
            require(all(base[k] == signature[k] for k in ("sends", "bytes")), path)
        for k in ("phi", "g"):
            require(math.isclose(signature[k], base[k], abs_tol=2.e-12, rel_tol=1.e-8), (path, k, signature))
        times = [r["peak"] for r in times]
        traced = sorted(traces, key=lambda r: r["peak"])[1]
        result = dict(nodes=nodes, sites=peers, n=n, boundary=bc, mode=mode,
                      ms=median(times), t1=times[0], t2=times[1], t3=times[2],
                      matches=int(same), **signature, **traced)
        for solver in ("mg", "fft2", "fft4"):
            for k in ("solve", "force", "sends", "bytes", "g"):
                result[f"{solver}_{k}"] = ref[bc, solver][k]
        yield result


def main():
    files = sorted(Path(sys.argv[1]).glob("*_profile.csv"))
    require(files, "no profiles")
    writer = None
    for path in files:
        for result in reduce_file(path):
            if not writer:
                writer = csv.DictWriter(sys.stdout, list(result), lineterminator="\n")
                writer.writeheader()
            writer.writerow({k: (format(v, ".12g") if isinstance(v, float) else v)
                             for k, v in result.items()})


if __name__ == "__main__":
    main()
