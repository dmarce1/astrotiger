"""Alternate independent processes. Check fields, transfers and CT before reporting paired timings."""
import csv
import math
import os
from pathlib import Path
import statistics
import subprocess
import time


def run(revision, i):
    exe = str(Path(revision) / "probe")
    log = output / f"{revision}-{i}.log"
    begin = time.monotonic()
    with log.open("x") as stream:
        subprocess.run([exe, str(calls)], check=True, stdout=stream)
    wall[revision].append(time.monotonic() - begin)
    cases = {}
    for line in log.read_text().splitlines():
        if not line.startswith(("layout=", "kernel=")):
            continue
        data = dict(x.split("=") for x in line.split())
        if "kernel" in data:
            key = "kernel-{kernel}-{count}-{ct}-{cfl}".format(**data)
            us = float(data.pop("us"))
            resources[revision, key] = [int(data.pop(k)) for k in ("regs", "shared", "local")]
        else:
            key = "step-{layout}-{sub}".format(**data)
            us = float(data.pop("wall_us"))
        assert 0 < us < math.inf
        assert reference.setdefault(key, data) == data, (key, data, reference[key])
        assert key not in cases
        cases[key] = us
    assert len(cases) == (8 if revision == "legacy" else 13)
    return cases


calls = int(os.environ.get("CALLS", "48"))
pairs = int(os.environ.get("PAIRS", "12"))
output = Path(os.environ.get("OUT", "timing"))
output.mkdir()
reference, resources = {}, {}
wall = {"before": [], "after": []}
if Path("legacy/probe").exists():
    wall["legacy"] = []
raw = []
for i in range(pairs):
    order = tuple(wall) if i % 2 == 0 else tuple(reversed(wall))
    results = {r: run(r, i) for r in order}
    for case, old in results["before"].items():
        new = results["after"][case]
        raw.append(dict(case=case, pair=i, first=order[0], before_us=old, after_us=new, speedup=old/new,
                        legacy_us=results.get("legacy", {}).get(case)))
    print("pair", i, "elapsed", *(round(wall[r][-1], 3) for r in order), flush=True)
with (output / "pairs.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(raw[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(raw)
median = statistics.median
for k in reference:
    data = [r for r in raw if r["case"] == k]
    speeds = [r["speedup"] for r in data]
    if data[0]["legacy_us"]:
        print("de832a8 kernel", k, "us", median(r["legacy_us"] for r in data),
              "speedup", median(r["legacy_us"]/r["after_us"] for r in data))
    print(k, *(round(median(r[x] for r in data), 6) for x in ("before_us", "after_us")),
          "speedup", round(median(speeds), 5), "wins", sum(s > 1 for s in speeds),
          "min/max", round(min(speeds), 5), round(max(speeds), 5),
          "resources", *(resources.get((r, k), []) for r in wall))
print("process wall including setup and kernel probes", {k: median(v) for k, v in wall.items()})
