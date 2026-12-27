"""Compare one run directory. Input order is baseline, immediate parent, candidate."""
import csv
from collections import defaultdict
from math import isfinite
from pathlib import Path
from statistics import median
import sys

root = Path(sys.argv[1])
base, parent, candidate = (root / "revisions").read_text().splitlines()
counters = "launches graphs d2d_calls d2d_bytes allocations peak_bytes retained_bytes batches limits mortar_faces".split()
timings = "cpu_us gpu_us uploads downloads h2d_bytes d2h_bytes".split()
expected = {(method + " " + schedule, n)
            for method in ("SSPRK3", "ADER") for schedule in ("4 steps", "AMR", "subcycle")
            for n in ((8, 16, 32, 64) if schedule == "4 steps" else (8, 12, 16, 24))}


def read(rev):
    samples, data, stamps = defaultdict(list), {}, []
    for suffix, end in ((".probe", "check"), (".log", "multi")):
        lines = (root / (rev + suffix)).read_text().splitlines()
        if "DONE " + end not in lines:
            raise ValueError("Incomplete run for " + rev)
        stamps.append(next(x for x in lines if x.startswith("GPU=")))
        for line in lines:
            if line.startswith("PROBE,"):
                _, kernel, side, *values = line.split(",")
                key = kernel, int(side)
                if key in data or len(values) != len(counters):
                    raise ValueError("Invalid probe " + line)
                data[key] = dict(zip(counters, map(int, values)))
    with (root / (rev + ".csv")).open() as f:
        for r in csv.DictReader(f):
            n = int(r["side"])
            uniform = r["kernel"].endswith("4 steps")
            if (r["family"] != "Hydro" or r["scope"] != "wall" or
                    r["variant"] != ("Euler 2D HLLC" if uniform else "2D mixed") or
                    int(r["cells"]) != (n*n if uniform else 5*n*n//2) or
                    r["gpu_repeats"] != "1" or r["cpu_repeats"] != "1" or
                    not 0 <= float(r["max_scaled_error"]) <= 1e-8):
                raise ValueError("Unexpected sample in " + rev + str(r))
            samples[r["kernel"], n].append(r)
    if set(data) != expected or set(samples) != expected or stamps[0] != stamps[1]:
        raise ValueError("Missing points or probe/timing device mismatch in " + rev)
    for key, rows in samples.items():
        d = data[key]
        d.update((name, median(float(r[name]) for r in rows)) for name in timings)
        if (len(rows) not in (5, 9) or
                {int(r["round"]) for r in rows} != set(range(1, len(rows) + 1)) or
                any(not isfinite(d[k]) or d[k] <= 0 for k in timings) or
                min(d["limits"], d["batches"]) <= 0):
            raise ValueError("Invalid measurements for " + repr(key))
        d["bytes"] = d["h2d_bytes"] + d["d2h_bytes"]
        d["calls"] = d["uploads"] + d["downloads"]
        d["error"] = max(float(r["max_scaled_error"]) for r in rows)
        d["rounds"] = len(rows)
    return stamps[0], data


stamp, new = read(candidate)
rows = []
for rev in (parent, base):
    device, old = read(rev)
    if device != stamp:
        raise ValueError("CPU pin, GPU or compiler mismatch")
    for key in sorted(expected, key=lambda k: (k[0].partition(" ")[2], k[1], k[0])):
        a, b = old[key], new[key]
        cells = key[1]**2 if key[0].endswith("4 steps") else 5*key[1]**2//2
        result = dict(reference=rev, candidate=candidate, case=key[0], side=key[1],
                      cells=cells, saved_launch_calls=a["launches"]-b["launches"],
                      saved_host_bytes=a["bytes"]-b["bytes"],
                      peak_change_bytes=b["peak_bytes"]-a["peak_bytes"],
                      speedup=a["gpu_us"]/b["gpu_us"], saved_us=a["gpu_us"]-b["gpu_us"],
                      cpu_change_pct=100*(b["cpu_us"]/a["cpu_us"] - 1),
                      same_work=int(all(a[k] == b[k] for k in ("batches", "limits", "mortar_faces"))))
        for k in a:
            result["ref_"+k], result["new_"+k] = a[k], b[k]
        rows.append(result)
    subset = rows[-len(expected):]
    print("{} / {}   faster {}/24   median {:.3g}x   differing work counters {}".format(
        rev, candidate, sum(r["speedup"] > 1 for r in subset), median(r["speedup"] for r in subset),
        sum(not r["same_work"] for r in subset)))
with (root / "comparison.csv").open("w", newline="") as f:
    writer = csv.DictWriter(f, list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
