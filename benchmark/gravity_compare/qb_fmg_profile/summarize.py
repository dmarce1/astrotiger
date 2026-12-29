"""Validate strict controls and summarize actual slowest-locality median samples."""
from collections import defaultdict
import csv
import math
from pathlib import Path
from statistics import mean
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "qb_mg_worker_profile"))
from reduce import ALL, FIELDS, KEYS, ensure, load, profile, write


def extras(path, sites, rows, warm, keys, histories, startup):
    marks = defaultdict(dict)
    with path.open() as file:
        for r in csv.reader(file):
            if not r or r[0] not in ("H", "M"):
                continue
            kind, bc, name, rank = r[0], r[1], r[2], int(r[3])
            data = list(map(float, r[4:]))
            bucket = marks[kind, bc, name]
            ensure(rank not in bucket and all(math.isfinite(t) and t >= 0 for t in data), path)
            bucket[rank] = data
    for (bc, name), row in rows.items():
        if name != "trace" and not name.startswith("w"):
            continue
        cycles = row["cycles"]
        ranks = marks["H", bc, name]
        ensure(set(ranks) == set(range(sites)), path)
        ensure(all(len(r) == 4 * (cycles + 1) for r in ranks.values()), path)
        previous = None
        for i in range(cycles + 1):
            total, face, edge = [math.fsum(r[i * 4 + k] for r in ranks.values()) for k in range(3)]
            peak = max(r[i * 4 + 3] for r in ranks.values())
            ensure(total > 0 and total * 1.0000001 >= face + edge, path)
            error = math.sqrt(total)
            histories.append(keys + [bc, name, i, error, error / previous if previous else "",
                                     face / total, edge / total, peak])
            previous = error
        ensure(math.isclose(row["residual"], previous, rel_tol=1.e-7), (name, previous, row))
        if name == "trace" and warm:
            clocks = marks["M", bc, name]
            ensure(set(clocks) == set(range(sites)) and all(len(r) == 12 for r in clocks.values()), path)
            time = warm[bc, name]
            sample = min(range(3), key=lambda j: abs(max(r[j][0] for r in time.values()) - row["solve_ms"]))
            stage = list(zip(*(r[sample*4:sample*4 + 4] for r in clocks.values())))
            t, size, rounds, scan = stage
            fraction = sum(scan) / (keys[-1] ** 3 * cycles)
            ensure(0 < fraction <= 1 and sum(size) <= row["bytes"], path)
            startup.append(keys + [bc, sample + 1, mean(t), max(t), round(sum(size)),
                                   int(max(rounds)), fraction])


def main(path, pilot, tune, variants):
    times, phase, fine, histories, startup, screening = [], [], [], [], [], []
    hashes, errors = {}, {}
    cases = []
    for n, sites in [(128, 32), (256, 64)]:
        cases.append(("screen", n, sites, 4, "probe", pilot / f"p{sites}.csv", None))
        cases.append(("refine", n, sites, 4, "probe", tune / f"p{sites}.csv", SECOND))
    for tag in ("main", "reverse"):
        for n, sites, workers in LAYOUTS:
            for program in ("plain", "probe"):
                stem = f"{tag}_4_{sites}_{workers}_{n}_{program}.csv"
                cases.append((tag, n, sites, workers, program, path / stem, variants))
    for tag, n, sites, workers, program, file, names in cases:
        if program == "plain":
            methods = ["prime", "production", "fft4"]
        else:
            methods = ["prime", "base", "trace", "repeat"] + (names or SCREEN)
        keys = [tag, 4, sites, workers, sites * workers, n]
        rows, warm = load(file, methods, 4, sites, workers, n)
        if program == "probe":
            extras(file, sites, rows, warm if tag in ("main","reverse") else {}, keys, histories, startup)
        for (bc, method), row in rows.items():
            fft = method == "fft4"
            if not fft:
                code = method if method.startswith("w") else "default"
                signature = tuple(row[k] for k in ("cycles", "residual", "digest", "bytes", "packets"))
                ident = sites, n, bc, code
                ensure(hashes.setdefault(ident, signature) == signature, (tag, method, ident))
            norm = row["phi_l2"], row["force_l2"]
            old = errors.setdefault((n, bc, fft), norm)
            ensure(all(math.isclose(a, b, abs_tol=1.e-10, rel_tol=1.e-7)
                       for a, b in zip(norm, old)), (tag, method, norm, old))
            key = keys + [bc]
            data = screening if tag in ("screen", "refine") else times
            data.append(key + [program, method] + [row[k] for k in FIELDS] +
                        [row["solve_ms"], row["force_ms"]])
            if tag in ("main", "reverse") and (bc, method) in warm:
                stages, levels = profile(key, row, warm[bc, method], fft)
                phase.extend(stages)
                fine.extend(levels)
    fields = KEYS + ["program", "method"] + FIELDS + ["solve_ms", "force_ms"]
    write("samples", fields, times)
    write("pilot", fields, screening)
    write("phases", KEYS + ["method", "sample", "slow_rank", "view", "wall", "transforms",
                            "redistribute"] + ALL, phase)
    write("levels", KEYS + ["sample", "width", "active", "idle_ms_per_site"] + ALL, fine)
    write("startup", KEYS + ["sample", "init_mean", "init_max", "init_bytes",
                             "init_rounds", "scan_fraction"], startup)
    scales = KEYS + ["method", "cycle", "relative", "factor", "face_fraction", "edge_fraction", "peak"]
    for name, select in (("convergence", "trace"), ("weights", "w")):
        write(name, scales, [r for r in histories if r[len(KEYS)].startswith(select) and
                             r[0] == "main" and r[2:4] == [r[5] // 4, 4]])
    print("Checked", len(screening), "screen rows,", len(times), "main rows,",
          len(phase), "phase views,", len(histories), "residual samples")


LAYOUTS = [[256,32,1],[256,32,2],[256,32,4],[256,64,2],[256,64,4],[256,128,2],[128,32,4],[128,64,4]]
SCREEN = "w100_100_100_o w100_100_100_t w105_105_100_d w110_110_100_d w115_115_100_d w120_120_100_d w125_125_100_d w115_100_100_d w100_115_100_d w110_110_100_o w115_115_100_o w120_120_100_o w115_115_100_f w115_115_100_t w100_100_95_d w100_100_105_d w100_100_110_d w115_115_105_o w115_115_110_o w115_115_95_o".split()
SECOND = "w100_100_100_f w100_100_110_f w100_100_115_f w100_100_120_f w115_115_105_f w115_115_110_f w115_115_115_f w115_115_120_f w110_110_110_f w120_120_110_f w125_125_110_f w115_100_110_f w100_115_110_f w115_115_115_o w115_115_120_o w120_120_115_o".split()
RUN = "w100_100_110_d w100_100_100_f w115_115_100_f w115_115_110_f".split()

if __name__ == "__main__":
    main(*(Path(x) for x in sys.argv[1:]), RUN)
