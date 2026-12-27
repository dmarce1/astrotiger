import csv
import pathlib
import statistics
import sys

root = pathlib.Path(sys.argv[1])
rows = {}
for tag in ("base", "candidate"):
    samples = {}
    rss = []
    for path in sorted(root.glob(f"{tag}-*.csv")):
        rss.append(int(path.with_suffix(".rss").read_text().split()[1]))
        with path.open() as infile:
            for row in csv.DictReader(infile):
                key = tuple(map(int, (row["D"], row["width"], row["warm"])))
                samples.setdefault(key, []).append(float(row["us"]))
    print(tag, "max RSS KiB", max(rss), "median", statistics.median(rss))
    rows[tag] = samples
for key, old in rows["base"].items():
    new = rows["candidate"][key]
    assert len(old) == len(new) == 18
    a, b = map(statistics.median, (old, new))
    ratios = [x/y for x,y in zip(old, new)]
    print(key, f"us/call {a:.3f} -> {b:.3f}, {a/b:.3f}x, median paired {statistics.median(ratios):.3f}x, wins {sum(r>1 for r in ratios)}/18")
