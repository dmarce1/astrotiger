"""Alternate old/new and new/old samples on one reserved physical CPU."""
import csv
import math
from pathlib import Path
import statistics
import subprocess
import sys


def sample(tree, pair, repeats):
    path = Path(f"{tree}/sample-{pair}")
    with path.open("x") as f:
        subprocess.run(["/usr/bin/time", "-f", "%M", "-o", str(path) + ".rss",
                        f"./{tree}/trial", str(repeats)], check=True, stdout=f)
    rss = int(Path(str(path) + ".rss").read_text())
    cells = {}
    check = []
    for line in path.read_text().splitlines():
        if line.startswith("D="):
            fields = dict(item.split("=") for item in line.split())
            tag = (int(fields["D"]), int(fields["moving"]))
            elapsed = float(fields.pop("us"))
            assert 0. < elapsed < math.inf
            calls = int(fields.pop("samples"))
            cells[tag] = (elapsed, calls, rss)
            check.append(fields)
        else:
            check.append(line)
    assert len(cells) == 4
    return cells, check


def main(count, repeats):
    rows = []
    expected = None
    for pair in range(count):
        order = ("deferred", "control") if pair % 2 else ("control", "deferred")
        results = {}
        for tree in order:
            results[tree], check = sample(tree, pair, repeats)
            if expected is None:
                expected = check
            assert check == expected
        for (d, moving), (old, old_calls, old_rss) in results["control"].items():
            new, new_calls, new_rss = results["deferred"][d, moving]
            rows.append(dict(d=d, moving=moving, pair=pair, first=order[0],
                             control_calls=old_calls, deferred_calls=new_calls,
                             control_us=old, deferred_us=new, ratio=old/new,
                             control_kib=old_rss, deferred_kib=new_rss))
        print(pair, "verified", flush=True)
    with open("pairs.csv", "x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for tag in results["control"]:
        case = [r for r in rows if (r["d"], r["moving"]) == tag]
        print(tag, *(statistics.median(r[k] for r in case)
                      for k in ("control_us", "deferred_us", "ratio", "control_kib", "deferred_kib")),
              "wins", sum(r["ratio"] > 1 for r in case))


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
