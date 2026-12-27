"""Condense matched checkpoint logs from compare.py into a traffic table."""
import ast
import csv
from pathlib import Path
import re
import sys

writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(["sites", "case", "restart", "patches", "levels", "datasets", "dataset_bytes",
                 "transfer_bytes", "transfer_buffers", "remote_cells"])
for path in sys.argv[1:]:
    groups = {}
    for line in Path(path).read_text().splitlines():
        if not line.startswith("exact "):
            continue
        sites, case, restart, variant, fields, counts = re.fullmatch(
            r"exact (\d+) (\S+) (\S+) (\w+) (\[.*\]) (\{.*\})", line).groups()
        entry = groups.setdefault((sites, case, restart), {})
        if variant in entry:
            raise ValueError("duplicate check")
        entry[variant] = ast.literal_eval(fields), ast.literal_eval(counts)
    if len(groups) != 22:
        raise ValueError("incomplete checks")
    for key, entry in groups.items():
        if not entry["early"] == entry["ready"] == entry["control"]:
            raise ValueError("differing counters")
        fields, counts = entry["control"]
        for _, *data in fields:
            writer.writerow([*key, *data, counts["transfer_bytes"], counts["transfer_buffers"],
                             counts["remote_cells"]])
