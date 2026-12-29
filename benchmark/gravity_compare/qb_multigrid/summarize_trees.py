"""Check all Queen Bee placements and write the production MG and FFT samples."""
import csv
import math
from pathlib import Path
import sys

from summarize import columns, read


def placement(path, nodes, sites):
    ranks, cores, hosts = set(), set(), {}
    for line in path.read_text().splitlines():
        if not line.startswith("QB_SITE "):
            continue
        _, rank, host, cpu = line.split()
        rank = int(rank)
        if rank in ranks or (host, cpu) in cores or int(cpu) < 0:
            raise ValueError(("Duplicate worker", path, line))
        ranks.add(rank)
        cores.add((host, cpu))
        group = rank // (sites // nodes)
        if hosts.setdefault(group, host) != host:
            raise ValueError(("Interleaved ranks", path))
    if ranks != set(range(sites)) or len(set(hosts.values())) != nodes:
        raise ValueError(("Missing ranks or hosts", path))


def launches():
    for peers in (4, 8, 16, 32, 64):
        yield 4, peers, 0
        yield 4, peers, 256
    for peers in (1, 2, 4, 8, 16, 32, 64):
        yield 1, peers, 0
    yield 2, 64, 0
    yield 1, 1, 256


def check(directory):
    trials, fields, traffic, errors, cycles = {}, {}, {}, {}, {}
    for nodes, sites, width in launches():
        path = directory / f"{nodes}_{sites}_{width}.csv"
        placement(path.with_suffix(".err"), nodes, sites)
        methods = ["ordered", "combined", "fft2", "fft4"]
        if sites >= 16:
            methods.extend(["placed", "tree"])
        expected = {(n, bc, name) for n in ([width] if width else [64, 128])
                    for bc in ("periodic", "isolated") for name in methods}
        for row in read(path):
            n, bc, method = row["n"], row["boundary"], row["solver"]
            key = (n, bc, method)
            if (row["nodes"], row["sites"]) != (nodes, sites) or key not in expected:
                raise ValueError(("Unexpected trial", path, row))
            expected.remove(key)
            trials[n, bc, nodes, sites, method] = row
            mg = not method.startswith("fft")
            if mg:
                if row["cutoff"] != 16 or not row["cycles"] or float(row["residual"]) > 1.e-11:
                    raise ValueError(("Multigrid convergence", row))
                if cycles.setdefault((n, bc), row["cycles"]) != row["cycles"]:
                    raise ValueError(("Cycle change", row))
                reduction = method in ("combined", "tree")
                partition = (n, bc, sites)
                signature = (row["digest"], row["residual"])
                if fields.setdefault((*partition, reduction), signature) != signature:
                    raise ValueError(("Field changed at fixed partition and reduction", row))
                spaced = method in ("combined", "placed")
                costs = (row["bytes"], row["packets"])
                if traffic.setdefault((*partition, spaced), costs) != costs:
                    raise ValueError(("Traffic changed at fixed placement", row))
            elif row["cycles"] or row["cutoff"] or float(row["residual"]):
                raise ValueError(("Unexpected FFT diagnostics", row))
            norm = (float(row["phi_l2"]), float(row["force_l2"]))
            ref = errors.setdefault((n, bc, "mg" if mg else method), norm)
            if any(not math.isclose(a, b, rel_tol=1.e-9, abs_tol=2.e-13) for a, b in zip(norm, ref)):
                raise ValueError(("Inconsistent analytic error", row))
        if expected:
            raise ValueError(("Missing trials", path, expected))
    return trials


def main():
    trials = check(Path(sys.argv[1]))
    with open("trees.csv", "w", newline="") as out:
        table = csv.DictWriter(out, [*columns, "solve_ms", "force_ms"], lineterminator="\n")
        table.writeheader()
        for key in sorted(trials):
            table.writerow(trials[key])
    print(len(trials), "verified trials")
    for bc in ("periodic", "isolated"):
        pairs = [(r, trials[n, b, h, p, "combined"])
                 for (n, b, h, p, label), r in trials.items() if b == bc and label == "ordered"]
        print(bc, len(pairs), "paired cases")
        for name in ("phi_l2", "force_l2", "residual"):
            print("max abs change", name, max(abs(float(a[name])-float(b[name])) for a, b in pairs))
        for name in ("bytes", "packets"):
            print(name, "saved", sorted(set(a[name]-b[name] for a, b in pairs)))
        print("equal fingerprints", sum(a["digest"] == b["digest"] for a, b in pairs))
        print("combined faster", sum(a["force_ms"] > b["force_ms"] for a, b in pairs))


if __name__ == "__main__":
    main()
