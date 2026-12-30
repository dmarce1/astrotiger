"""Check paired method coverage and retain only verified launch data."""
from collections import defaultdict
import csv
import math
from pathlib import Path
from statistics import mean, median
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "qb_mg_worker_profile"))
from reduce import ALL, FIELDS, PHASE, check_mask, ensure, write


def read(stem):
    spec, per, iso = stem.with_suffix(".spec").read_text().splitlines()
    program, *shape = spec.split()
    nodes, sites, workers, n, color, multi, history = map(int, shape)
    check_mask(stem.with_suffix(".err"), nodes, sites, workers)
    expected = {(bc, i, method) for bc, plan in (("periodic", per), ("isolated", iso))
                for i in range(4 if multi else 1)
                for method in (["prime"] if i == 0 else []) + plan.split()}
    samples = {}
    aux = defaultdict(dict)
    verified = False
    with stem.with_suffix(".csv").open() as f:
        for r in csv.reader(f):
            if r == ["QB_VERIFIED"]:
                ensure(not verified, stem)
                verified = True
                continue
            if not r or r[0] not in ("QB", "P", "M", "H"):
                continue
            ensure(not verified, stem)
            if r[0] != "QB":
                label, bc, tag = r[:3]
                key = bc, int(tag[0]), tag[1:]
                rank = int(r[3])
                bucket = aux[key, label]
                values = list(map(float, r[4:]))
                ensure(rank not in bucket and all(math.isfinite(x) and x >= 0 for x in values), r)
                bucket[rank] = values
                continue
            ensure(len(r) == 7 + len(FIELDS) and list(map(int, r[1:4])) == [nodes, sites, n], r)
            method = r[5][1:]
            key = r[4], int(r[5][0]), method
            ensure(key in expected, (stem, r))
            expected.remove(key)
            fft = method == "fft4"
            ensure(int(r[6]) == (0 if fft else 32 if method == "cut32" else 16), r)
            row = dict(zip(FIELDS, r[7:]))
            for k in FIELDS[:-1]:
                row[k] = int(row[k]) if k in ("cycles", "bytes", "packets") else float(row[k])
                ensure(math.isfinite(row[k]) and row[k] >= 0, row)
            row["solve"] = median(row[k] for k in ("s1", "s2", "s3"))
            row["force"] = median(row[k] for k in ("f1", "f2", "f3"))
            ensure(0 < row["solve"] <= row["force"], row)
            limit = {"r5": 1.e-5, "r7": 1.e-7}.get(method, 1.e-11)
            ensure(row["residual"] <= limit and (row["cycles"] == 0) == fft, row)
            samples[key] = row
    ensure(verified and not expected, (stem, expected))
    return [stem.name, program, n, sites, workers, nodes, color], history, samples, aux


def phases(key, row, clocks, meta, trace, phase, levels):
    _, _, n, sites, workers = key[:5]
    cycles = row["cycles"]
    step = 3 + (9 * len(ALL) if trace else 0)
    ensure(all(len(v) == step * 3 for v in clocks.values()), key)
    peaks = [max(v[j*step] for v in clocks.values()) for j in range(3)]
    ensure(all(abs(t - row[f"s{j+1}"]) < 1.e-5 for j, t in enumerate(peaks)), key)
    slot = peaks.index(median(peaks))
    slow = max(clocks, key=lambda p: clocks[p][step*slot])
    samples = []
    grids = defaultdict(list)
    for rank in range(sites):
        wall, fft, copy, *raw = clocks[rank][slot*step:(slot+1)*step]
        total = [0.] * len(ALL)
        start = [0.] * 4
        if trace:
            for j in range(9):
                width = (1 << j) if j else 0
                data = raw[j*len(ALL):(j+1)*len(ALL)]
                if width > n:
                    ensure(not any(data), key)
                    continue
                grids[width].append(data)
                total = [a + b for a, b in zip(total, data)]
            ensure(abs(sum(total[:len(PHASE)]) - wall) < max(.05, wall * .003), (key, rank))
            counters = dict(zip(ALL, total))
            checks = cycles if key[-1] == "traceOld" else cycles - 3
            ensure(counters["checks"] == checks, (key, counters))
            ensure(counters["launches"] <= counters["distinct"] <= counters["chunks"]
                   <= workers * counters["launches"], key)
            ensure(len(meta[rank]) == 12, key)
            start = meta[rank][4*slot:4*slot+4]
            ensure(0 <= start[0] <= wall, key)
        samples.append([wall, fft, copy] + start + total)
    if trace:
        for field, code in (("sends", "packets"), ("payload", "bytes")):
            ensure(sum(r[7 + ALL.index(field)] for r in samples) == row[code], (field, key))
    for name, group in (("mean", samples), ("root", [samples[0]]), ("slow", [samples[slow]])):
        phase.append(key + [slot+1, slow, name] + list(map(mean, zip(*group))))
    for width, grid in grids.items():
        # Include parked time on the fine side of the ownership transition.
        owners = sites if not width else 1 if width <= 16 else min(sites, width//2)
        levels.append(key + [slot+1, width, owners] + list(map(mean, zip(*grid))))


def summarize(inputs):
    signatures, fields = {}, {}
    times, phase, levels, defects = [], [], [], []
    for src in inputs:
        base, history, samples, aux = read(src)
        _, program, n, sites, workers, nodes, color = base
        for label, row in samples.items():
            bc, i, method = label
            key = base + list(label)
            fft = method == "fft4"
            signature = tuple(row[k] for k in ("cycles", "residual", "digest"))
            control = {"prime": "now", "traceNow": "now", "traceOld": "old", "repeat": "now",
                       "serial": "now", "each": "now"}.get(method, method)
            ident = n, sites, bc, i, control
            if not fft:
                ensure(signatures.setdefault(ident, signature) == signature, (key, signature))
            if method not in ("r5", "r7"):
                norms = row["phi_l2"], row["force_l2"]
                ref = fields.setdefault((bc, i, n, fft), norms)
                ensure(all(math.isclose(a, b, abs_tol=1.e-9, rel_tol=1.e-7)
                           for a, b in zip(ref, norms)), (key, ref, norms))
            trace = method.startswith("trace")
            def ranks(letter):
                vals = aux.pop((label, letter))
                ensure(set(vals) == set(range(sites)), key)
                return vals
            if trace or fft:
                phases(key, row, ranks("P"), ranks("M") if trace else {}, trace, phase, levels)
            if trace or (history and not fft and method != "prime"):
                data = ranks("H")
                count = row["cycles"] + 1
                ensure(all(len(v) == 4 * count for v in data.values()), key)
                last = 0
                for j in range(count):
                    total, face, edge = [math.fsum(v[j*4+t] for v in data.values()) for t in range(3)]
                    ensure(total > 0 and total * 1.0000001 >= face + edge, key)
                    err = math.sqrt(total)
                    peak = max(v[j*4+3] for v in data.values())
                    defects.append(key + [j, err, err / last if j else "", face / total, edge / total, peak])
                    last = err
                ensure(math.isclose(last, row["residual"], rel_tol=1.e-7), (key, row, last))
            times.append(key + [row[k] for k in FIELDS] + [row["solve"], row["force"]])
        ensure(not aux, (base, aux.keys()))
    keys = "launch program n sites workers nodes color bc id method".split()
    write("samples", keys + FIELDS + ["solve_ms", "force_ms"], times)
    write("phases", keys + "slot slowest view wall fft copy init init_bytes init_rounds scanned".split() + ALL, phase)
    write("levels", keys + ["slot", "width", "owners"] + ALL, levels)
    write("defects", keys + "step residual factor faces edges peak".split(), defects)
    print("Checked", len(times), "records,", len(phase), "phase rows,", len(defects), "residuals")


if __name__ == "__main__":
    stems = [f.with_suffix("") for folder in sys.argv[1:] for f in sorted(Path(folder).glob("*.spec"))]
    ensure(stems, sys.argv)
    summarize(stems)
