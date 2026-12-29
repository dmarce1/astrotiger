"""Validate all solver calls, including the discarded first method in each binary."""
import csv
import math
from pathlib import Path
from statistics import mean, median
import sys

FIELDS = ("setup_ms cold_ms s1 s2 s3 cold_force_ms f1 f2 f3 "
          "phi_l2 force_l2 cycles residual bytes packets digest").split()
METHODS = "original halo prefix fmg fft4".split()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def placement(path, sites, workers):
    ranks, cores, hosts = set(), set(), {}
    for line in path.read_text().splitlines():
        if line.startswith("QB_POOL "):
            _, rank, host, cpu, count, *mask = line.split()
            rank = int(rank)
            check(int(count) == len(mask) == len(set(mask)) == workers and cpu in mask, line)
            check(rank not in ranks and all((host, c) not in cores for c in mask), line)
            ranks.add(rank)
            cores.update((host, c) for c in mask)
            check(hosts.setdefault(rank // (sites // 4), host) == host, line)
    check(ranks == set(range(sites)) and len(set(hosts.values())) == 4, path)


def load(path, sites, workers, width, methods):
    placement(path.with_suffix(".err"), sites, workers)
    verified = False
    rows = {}
    with path.open() as stream:
        for r in csv.reader(stream):
            if r == ["QB_VERIFIED"]:
                check(not verified, path)
                verified = True
            if not r or r[0] != "QB":
                continue
            check(not verified and len(r) == 7 + len(FIELDS), path)
            check(list(map(int, r[1:4])) == [4, sites, width], r)
            bc, method = r[4:6]
            fft = method == "fft4"
            check((bc, method) not in rows and int(r[6]) == (0 if fft else 16), r)
            row = dict(zip(FIELDS, r[7:]))
            for k in FIELDS[:-1]:
                row[k] = int(row[k]) if k in ("cycles", "bytes", "packets") else float(row[k])
                check(math.isfinite(row[k]) and row[k] >= 0, r)
            row["solve_ms"] = median(row[k] for k in ("s1", "s2", "s3"))
            row["force_ms"] = median(row[k] for k in ("f1", "f2", "f3"))
            check(0 < row["solve_ms"] <= row["force_ms"], r)
            check(row["residual"] <= 1.e-11 and fft == (row["cycles"] == 0), r)
            rows[bc, method] = row
    check(verified and set(rows) == {(bc, m) for m in methods
                                     for bc in ("periodic", "isolated")}, path)
    return rows


def main(directory):
    times, hashes, errors, samples = {}, {}, {}, []
    for tag in ("main", "reverse"):
        for n, layouts in [(256, [(32, 1), (32, 2), (64, 1), (32, 4), (64, 2), (128, 1),
                                  (64, 4), (128, 2)]),
                           (128, [(16, 2), (32, 2), (32, 4), (64, 4)])]:
            for sites, workers in layouts:
                for binary, methods in (("control", METHODS[:1]), ("compare", METHODS[1:])):
                    path = directory / f"{tag}_4_{sites}_{workers}_{n}_{binary}.csv"
                    rows = load(path, sites, workers, n, ["warmup"] + methods)
                    for (bc, name), row in rows.items():
                        fmg, fft = name == "fmg", name == "fft4"
                        if not fft:
                            signature = tuple(row[k] for k in ("cycles", "residual", "digest",
                                                                 "bytes", "packets"))
                            key = n, sites, bc, fmg
                            check(hashes.setdefault(key, signature) == signature, (path, name, key))
                        norm = row["phi_l2"], row["force_l2"]
                        original = errors.setdefault((n, bc, fft), norm)
                        check(all(math.isclose(x, y, rel_tol=1.e-7, abs_tol=1.e-10)
                                  for x, y in zip(norm, original)), (path, name, norm, original))
                        if name != "warmup":
                            key = n, sites * workers, sites, workers, bc
                            times.setdefault(key, {}).setdefault(name, []).append(row["solve_ms"])
                        samples.append([tag, binary, n, sites * workers, sites, workers, bc, name,
                                        *[row[k] for k in FIELDS], row["solve_ms"], row["force_ms"]])
    header = ["pass", "binary", "n", "cores", "sites", "workers", "bc", "method"]
    with open("samples.csv", "w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header + FIELDS + ["solve_ms", "force_ms"])
        writer.writerows(samples)
    print("Checked", len(samples), "measurements including warmups")
    print("n cores sites workers boundary", *METHODS)
    for key, methods in sorted(times.items()):
        check(all(len(methods[m]) == 2 for m in METHODS), key)
        print(*key, *[f"{mean(methods[m]):.2f}" for m in METHODS])
    for a, b in (("original", "halo"), ("halo", "prefix"), ("original", "prefix"),
                 ("prefix", "fmg"), ("original", "fmg")):
        for bc in ("periodic", "isolated"):
            delta = [100 * (1 - y / x) for key, trials in times.items() if key[-1] == bc
                     for x, y in zip(trials[a], trials[b])]
            print(bc, a, "to", b, "median savings", round(median(delta), 2),
                  "wins", sum(t > 0 for t in delta), "/", len(delta))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
