"""Check all early-rejection measurements against production at each partition."""
import csv
from pathlib import Path
import sys

from reduce import FIELDS, KEYS, ensure, load, write

reference = {}
with Path(sys.argv[1]).open() as stream:
    for row in csv.DictReader(stream):
        if row["method"] == "production" and row["n"] == "256" and row["pass"] == "main":
            key = int(row["sites"]), int(row["workers"]), row["bc"]
            reference[key] = row

results = []
for tag in ("main", "reverse"):
    for sites, workers in ((32, 4), (64, 2), (64, 4), (128, 2)):
        path = Path(sys.argv[2]) / f"{tag}_4_{sites}_{workers}_256_reject.csv"
        data, _ = load(path, ["base", "prefix", "parallel", "late", "repeat"],
                       4, sites, workers, 256)
        for (bc, method), row in sorted(data.items()):
            control = reference[sites, workers, bc]
            for k in ("cycles", "residual", "digest", "bytes", "packets"):
                ensure(str(row[k]) == control[k], (k, row, path))
            results.append([tag, 4, sites, workers, sites * workers, 256, bc, method,
                            *[row[k] for k in FIELDS], row["solve_ms"], row["force_ms"]])
write("reject", KEYS + ["method"] + FIELDS + ["solve_ms", "force_ms"], results)
print("Verified", len(results), "prefix control measurements")
