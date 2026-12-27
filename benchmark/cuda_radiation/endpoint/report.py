import csv
from pathlib import Path
from statistics import median
import sys

root = Path(sys.argv[1])
candidate = sys.argv[2] if len(sys.argv) > 2 else "shuffle"
data = {}
with (root / "samples.csv").open("w", newline="") as dest:
    writer = csv.writer(dest, lineterminator="\n")
    first = True
    for variant in ("original", candidate):
        samples = {}
        rss, wall = [], []
        for path in sorted(root.glob(variant + "-*.csv")):
            index = int(path.stem.split("-")[-1])
            elapsed, memory = path.with_suffix(".rss").read_text().split()
            rss.append(int(memory))
            wall.append(float(elapsed))
            with path.open() as handle:
                for row in csv.DictReader(handle):
                    key = tuple(row[f] for f in ("scope","mode","D","width","depth"))
                    samples.setdefault(key, {})[index] = float(row["us"])
                    if first:
                        writer.writerow(["variant","pair","wall_s","peak_rss_kib",*row])
                        first = False
                    writer.writerow([variant,index,elapsed,memory,*row.values()])
        data[variant] = samples
        print(variant, len(wall), "processes median seconds", median(wall), "max KiB", max(rss))
for key, old in data["original"].items():
    new = data[candidate][key]
    assert old.keys() == new.keys()
    a, b = median(old.values()), median(new.values())
    ratios = [old[i] / new[i] for i in old]
    print(" ".join(key), f"us {a:.3f} -> {b:.3f}, {a / b:.5f}x,",
          f"median paired {median(ratios):.5f}x [{min(ratios):.5f},{max(ratios):.5f}], wins {sum(r > 1 for r in ratios)}/{len(ratios)}")
