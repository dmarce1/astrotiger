"""Run alternating control and block-vote processes on one idle GPU."""
import csv
import math
import os
from pathlib import Path
import statistics
import subprocess


directory = Path("timing")
directory.mkdir()
reference = {}
resources = {}


def measure(build, i):
    log = directory / f"{build}-{i}.log"
    with log.open("x") as stream:
        subprocess.run([f"{build}/probe", os.environ.get("CALLS", "24")], check=True, stdout=stream)
    sample = {}
    for line in log.read_text().splitlines():
        data = dict(item.split("=") for item in line.split())
        if "kernel" in data:
            name = "kernel-{kernel}-{ct}-{stride}".format(**data)
            elapsed = float(data.pop("us"))
            attr = tuple(int(data.pop(k)) for k in ("regs", "shared", "local"))
            assert resources.setdefault((build, name), attr) == attr
        else:
            name = "step-{layout}-{sub}".format(**data)
            elapsed = float(data.pop("wall_us"))
        assert 0 < elapsed < math.inf and name not in sample
        assert reference.setdefault(name, data) == data, (name, data, reference[name])
        sample[name] = elapsed
    assert len(sample) == 13
    return sample


results = []
for i in range(int(os.environ.get("PAIRS", "12"))):
    order = ("vote", "control") if i % 2 else ("control", "vote")
    samples = {build: measure(build, i) for build in order}
    for case, old in samples["control"].items():
        new = samples["vote"][case]
        results.append(dict(case=case, pair=i, first=order[0], control_us=old,
                            vote_us=new, speedup=old/new))
    print("pair", i, "checked", flush=True)
with (directory / "pairs.csv").open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
for name in reference:
    rows = [r for r in results if r["case"] == name]
    print(name, *(round(statistics.median(r[k] for r in rows), 6)
                  for k in ("control_us", "vote_us", "speedup")),
          "wins", sum(r["speedup"] > 1 for r in rows),
          *(resources.get((build, name), "") for build in ("control", "vote")))
