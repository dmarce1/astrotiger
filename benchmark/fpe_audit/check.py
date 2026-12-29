"""Check the two historical inventories in sites.tsv with one git grep per snapshot."""
import collections
import csv
from pathlib import Path
import subprocess


def inventory(revision):
    result = collections.Counter()
    cmd = ["git", "grep", "--threads=1", "-n", "-o", "-E", r"\bisfinite[[:space:]]*\(",
           revision, "--", "include", "src"]
    for row in subprocess.check_output(cmd, text=True).splitlines():
        _, path, number, _ = row.split(":", 3)
        result[path, number] += 1
    return {(path, line if count == 1 else f"{line}.{occurrence}")
            for (path, line), count in result.items()
            for occurrence in range(1, count + 1)}


with Path(__file__).with_name("sites.tsv").open() as source:
    rows = list(csv.DictReader(source, delimiter="\t"))
for revision in ("51f470a6", "71146545"):
    expected = inventory(revision)
    seen = set()
    tally = collections.Counter()
    for row in rows:
        position = row[revision]
        if position == "-":
            continue
        path = row["path"]
        if "#" in position:
            path, position = position.split("#")
        key = path, position
        if key in seen or not row["reason"] or not row["argument"]:
            raise ValueError(row)
        seen.add(key)
        tally[row["decision"]] += 1
    if expected != seen:
        raise ValueError((revision, sorted(expected - seen), sorted(seen - expected)))
    print(revision, len(seen), dict(tally))
