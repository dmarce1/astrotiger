# Combine alternating process pairs and report per-call medians, including
# whole-process time and peak resident memory exactly once per invocation.
import csv
import pathlib
import statistics
import sys

root = pathlib.Path(sys.argv[1])
for prefix, columns in [("", ["rank", "width", "anisotropic", "warm"]),
                        ("pulse-", ["rank", "width", "steps"])]:
    tags = ("base", "candidate")
    samples = {}
    filename = root / (prefix + "samples.csv")
    if not list(root.glob(prefix + "base-*.csv")):
        continue
    with filename.open("w", newline="") as dest:
        writer = None
        for tag in tags:
            rss, wall = [], []
            samples[tag] = {}
            paths = sorted(root.glob(prefix + tag + "-*.csv"))
            for path in paths:
                pair = int(path.stem.split("-")[-1])
                elapsed, memory = path.with_suffix(".rss").read_text().split()
                rss.append(int(memory))
                wall.append(float(elapsed))
                with path.open() as infile:
                    for row in csv.DictReader(infile):
                        key = tuple(int(row[c]) for c in columns)
                        ident = (pair, int(row.get("round", 0)))
                        samples[tag].setdefault(key, {})[ident] = float(row["us"])
                        if writer is None:
                            writer = csv.writer(dest, lineterminator="\n")
                            writer.writerow(["version", "pair", "wall_s", "peak_rss_kib", *row])
                        writer.writerow([tag, pair, elapsed, memory, *row.values()])
            print(prefix + tag, "processes", len(wall), "max RSS KiB", max(rss),
                  "median seconds", statistics.median(wall))
    old, new = [samples[tag] for tag in tags]
    assert old.keys() == new.keys()
    for key in old:
        assert old[key].keys() == new[key].keys()
        a, b = [statistics.median(s[key].values()) for s in (old, new)]
        ratios = [value / new[key][k] for k, value in old[key].items()]
        print(key, f"us {a:.3f} -> {b:.3f}, {a / b:.5f}x,",
              f"median paired {statistics.median(ratios):.5f}x,",
              f"wins {sum(r > 1 for r in ratios)}/{len(ratios)}")
