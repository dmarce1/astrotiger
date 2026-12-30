#!/usr/bin/env python3
"""Check the source coordinates and decisions for the 345 original hot sites."""
import csv
import pathlib
import re
import subprocess
from collections import Counter

root = pathlib.Path(__file__).resolve().parent
with (root / "sites.tsv").open() as catalog:
    rows = list(csv.DictReader(catalog, delimiter="\t"))
assert len(rows) == len({row["id"] for row in rows}) == 345
sites = {(r["path_05e27e4c"], r["line"], r["occurrence"]) for r in rows}
assert len(sites) == 345
counts = Counter()
paths = sorted({row["path_05e27e4c"] for row in rows})
refs = "".join(f"05e27e4c:{p}\n" for p in paths)
data = subprocess.check_output(["git", "cat-file", "--batch"], input=refs.encode())
pos = 0
for path in paths:
    end = data.index(b"\n", pos)
    size = int(data[pos:end].split()[2])
    lines = data[end + 1:end + 1 + size].decode().splitlines()
    pos = end + 2 + size
    for row in rows:
        if row["path_05e27e4c"] != path:
            continue
        line = int(row["line"])
        occurrence = int(row["occurrence"])
        checks = list(re.finditer(r"\bisfinite\s*\(", lines[line - 1]))
        offset = checks[occurrence - 1].end()
        rest = "\n".join(lines[line - 1:])[offset:]
        depth = 1
        for end, char in enumerate(rest):
            depth += (char == "(") - (char == ")")
            if not depth:
                break
        assert re.sub(r"\s+", "", rest[:end]) == re.sub(r"\s+", "", row["argument"]), row
        assert row["decision"] in {"hoist", "debug", "keep"} and row["reason"].strip()
        counts[row["decision"]] += 1
print(len(rows), dict(counts))
