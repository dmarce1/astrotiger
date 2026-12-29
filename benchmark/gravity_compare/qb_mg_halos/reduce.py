"""Validate Queen Bee halo traces against the timer-free reference."""
import csv
from collections import defaultdict
from hashlib import sha256
from math import isclose, isfinite, sqrt
from pathlib import Path
from statistics import median
import sys

screen = "base pair small cut32 four small32 pre post one thin fine".split()
follow = "base pair skip64 skip128 skipPair one fine onePair finePair skipOne skipFine".split()
exact = set(screen[:6] + follow[:5])
phases = "faces wait_faces replay down wait_down up wait_up parked local".split()
costs = [kind + "_" + name for kind in ("halo", "down", "up", "rest")
         for name in ("sends", "bytes", "cross", "cross_bytes")]
fields = ["rounds"] + phases + costs
cases = [(4, 16, 128), (4, 32, 128), (4, 64, 128), (4, 16, 256),
         (4, 32, 256), (4, 64, 256), (4, 128, 256), (1, 64, 128), (1, 64, 256)]


def require(ok, where):
    if not ok:
        raise ValueError(where)


def read(path, nodes, ranks, width, probe, modes):
    slots, cpus, hosts = set(), set(), {}
    for line in path.with_suffix(".err").read_text().splitlines():
        if line.startswith("MG_SITE "):
            _, rank, host, cpu = line.split()
            rank = int(rank)
            group = rank // (ranks // nodes)
            require(rank not in slots and (host, cpu) not in cpus and int(cpu) >= 0, path)
            require(hosts.setdefault(group, host) == host, path)
            slots.add(rank)
            cpus.add((host, cpu))
    require(slots == set(range(ranks)) and len(set(hosts.values())) == nodes, path)
    groups = defaultdict(dict)
    verified = False
    with path.open() as stream:
        for row in csv.reader(stream):
            if row == ["MG_VERIFIED"]:
                verified = True
                continue
            if row[:1] != ["MG"]:
                continue
            require(not verified and list(map(int, row[1:4])) == [nodes, ranks, width], path)
            bc, mode = row[4:6]
            sample, rank = map(int, row[6:8])
            vals = list(map(float, row[8:]))
            traced = probe and sample % 2
            require(len(vals) == 12 + (9 * len(fields) if traced else 0), path)
            require(all(isfinite(x) and x >= 0 for x in vals), (path, row[:10]))
            require(vals[0] > 0 and vals[1] <= 1.e-11 and vals[2] > 0, path)
            dest = groups[bc, mode, sample]
            require(rank not in dest, path)
            dest[rank] = vals
    expected = {(bc, m, s) for bc in ("periodic", "isolated")
                for m in (modes if probe and ranks != 16 else ["base"])
                for s in range(6 if probe else 3)}
    require(verified and set(groups) == expected, (path, set(groups) ^ expected))
    return groups


def trial(rows, ranks):
    require(set(rows) == set(range(ranks)), "missing rank")
    values = [rows[i] for i in range(ranks)]
    require(all(v[:3] == values[0][:3] for v in values), "inconsistent maximum")
    cycles, residual, peak = values[0][:3]
    require(isclose(peak, max(v[3] for v in values), abs_tol=1.e-8), "invalid peak")
    total = [sum(v[i] for v in values) for i in range(4, 12)]
    sends, size = map(int, total[:2])
    digest = sha256(b"".join(int(x).to_bytes(4, "big") for v in values for x in v[6:8]))
    phi, force = sqrt(total[4]/total[5]), sqrt(total[6]/total[7])
    require(isfinite(phi) and isfinite(force), "invalid norm")
    return dict(cycles=int(cycles), residual=residual, phi=phi, force=force, sends=sends,
                bytes=size, digest=digest.hexdigest()[:16]), peak


def breakdown(rows, ranks, result):
    levels = {}
    for index in range(9):
        offset = 12 + index * len(fields)
        part = [r[offset:offset+len(fields)] for r in rows.values()]
        agg = dict(zip(fields, map(sum, zip(*part))))
        agg["rounds"] = int(max(r[0] for r in part))
        for key in phases:
            agg[key] /= ranks
        for key in costs:
            agg[key] = int(agg[key])
        if agg["rounds"] or any(agg[key] for key in costs):
            levels[2**index if index else 0] = agg
    all_levels = {name: sum(v[name] for v in levels.values()) for name in fields}
    for name in ("sends", "bytes"):
        require(sum(all_levels[g+"_"+name] for g in ("halo", "down", "up", "rest"))
                == result[name], "unaccounted traffic")
    return levels, all_levels


def check_links(base, levels, result):
    # All tested partitions are dyadic. Each departing slab has exactly
    # one parent and needs a slice with two extra ghost planes on return.
    p, n, mode = base["ranks"], base["width"], base["mode"]
    cycles = result["cycles"]
    isolated = base["bc"] == "isolated"
    widths = sorted((w for w in levels if w), reverse=True)
    require(widths[0] == n and widths[-1] == (64 if mode in ("cut32", "small32") else 32), base)
    lost = 0
    for i, w in enumerate(widths):
        row = levels[w]
        links = row["halo_sends"] // row["rounds"]
        active = links // 2 + int(isolated)
        require(active == p - lost and links == 2 * (active - int(isolated)), (base, w))
        require(row["halo_sends"] == links * row["rounds"], (base, w))
        require(row["down_sends"] == row["up_sends"] and row["down_sends"] % cycles == 0, base)
        lost += row["down_sends"] // cycles
        plane = (w // 2)**2 * 8
        require(row["down_bytes"] == row["down_sends"] * plane * (w // (2 * active)), (base, w))
        require(row["up_bytes"] == row["down_bytes"] + row["up_sends"] * 2 * plane, (base, w))
        if i:
            require(w * 2 == widths[i - 1], base)
        row["owners"] = active
    require(lost == p - 1, ("departing owners", base))


def analyze(root, placement, modes):
    nodes, ranks, width = placement
    out, parts, untraced = [], [], {}
    for program in ("plain", "probe"):
        path = root / f"{nodes}_{ranks}_{width}_{program}.csv"
        groups = read(path, *placement, program == "probe", modes)
        for bc, mode, sample in sorted(groups):
            if sample:
                continue
            base = dict(study="screen" if modes is screen else "follow", nodes=nodes, ranks=ranks, width=width, bc=bc, mode=mode)
            checks, peak = [], []
            for r in range(3 if program == "plain" else 6):
                values, t = trial(groups[bc, mode, r], ranks)
                checks.append(values)
                peak.append(t)
            require(all(x == checks[0] for x in checks), ("repeatability", base))
            result = checks[0]
            if program == "plain":
                untraced[bc] = (result, peak)
                continue
            ref, samples = untraced[bc]
            if mode == "base":
                require(result == ref, ("instrumented reference", base))
            if mode in exact:
                for key in ("residual", "cycles", "digest", "phi", "force"):
                    require(result[key] == ref[key], ("exact path", base, key))
            for key in ("phi", "force"):
                require(isclose(result[key], ref[key], rel_tol=1.e-6, abs_tol=1.e-10),
                        ("changed analytic error", base, key, result[key], ref[key]))
            timed, traced = peak[::2], peak[1::2]
            pick = 1 + 2 * traced.index(median(traced))
            trace = groups[bc, mode, pick]
            levels, sums = breakdown(trace, ranks, result)
            check_links(base, levels, result)
            mean = sum(r[3] for r in trace.values()) / ranks
            remainder = mean - sum(sums[key] for key in phases if key != "local")
            require(remainder >= 0, ("overlap", base))
            out.append(dict(**base, **result, reference_ms=median(samples), ms=median(timed),
                            traced_ms=median(traced), trace_mean=mean, remainder=remainder,
                            **{f"ref{i}": x for i, x in enumerate(samples)},
                            **{f"s{i}": x for i, x in enumerate(timed)},
                            **{f"t{i}": x for i, x in enumerate(traced)}, **sums))
            for size, values in sorted(levels.items()):
                if size:
                    parts.append(dict(**base, level=size, **values))
    return out, parts


def save(name, rows):
    with open(name, "w", newline="") as stream:
        table = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        table.writeheader()
        for row in rows:
            table.writerow({k: format(x, ".12g") if isinstance(x, float) else x for k, x in row.items()})
    print(name, len(rows))


def main():
    results, levels = [], []
    for path, modes in ((sys.argv[1], screen), (sys.argv[2], follow)):
        for placement in cases:
            if modes is follow and (placement[0] == 1 or placement[1] == 16):
                continue
            rows, parts = analyze(Path(path), placement, modes)
            results.extend(rows)
            levels.extend(parts)
    signatures = {}
    for r in results:
        key = (r["ranks"], r["width"], r["bc"], r["mode"])
        signature = tuple(r[k] for k in ("cycles", "residual", "digest", "rounds", "sends", "bytes"))
        require(signatures.setdefault(key, signature) == signature, ("placement mismatch", key))
    save("samples.csv", results)
    save("levels.csv", levels)


if __name__ == "__main__":
    main()
