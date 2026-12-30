"""Alternate ordinary single-owner gather timings and report within-pair ratios."""

import argparse
import csv
import hashlib
import math
from pathlib import Path
import statistics
import subprocess
import sys

FIELDS = ("round", "order", "version", "snapshot_us", "step_us", "rss_kib")


def run(args, writer):
    def invoke(name, *extra):
        command = [args.build.resolve() / ("gas_" + name), *extra]
        if args.launcher:
            command.insert(0, args.launcher)
        return subprocess.check_output(command)

    names = ("reference", "candidate")
    digest = None
    for name in names:
        data = invoke(name)
        checksum = hashlib.sha256(data).hexdigest()
        if len(data) != 9 * 24**3 * 8 or (digest and checksum != digest):
            raise ValueError("Mismatched ordinary gather", name, len(data), checksum)
        digest = checksum
        del data
    print("Ordinary field SHA256", digest, file=sys.stderr)
    marker = None
    for i in range(args.pairs+1):
        for j, name in enumerate(names if i % 2 == 0 else names[::-1]):
            a, first, b, second, size, packets, rss = invoke(name, str(args.batch)).split()
            if first != second or (marker and first != marker) or int(size) or int(packets):
                raise ValueError("Changed output or traffic", name, i)
            marker = first
            if i:
                writer.writerow([i, j+1, name, float(a)*1.e6, float(b)*1.e6, int(rss)])


def report(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    if not rows or len(rows) % 4:
        raise ValueError("Incomplete alternating series")
    for i, row in enumerate(rows):
        name = ("candidate", "reference", "reference", "candidate")[i % 4]
        if (int(row["round"]) != 1+i//2 or int(row["order"]) != 1+i%2 or
                row["version"] != name):
            raise ValueError("Invalid pair order", row)
    pairs = [dict((r["version"], r) for r in rows[i:i+2]) for i in range(0, len(rows), 2)]
    for metric in FIELDS[3:]:
        samples = [[float(p[k][metric]) for p in pairs] for k in ("reference", "candidate")]
        if not all(math.isfinite(x) and x > 0 for group in samples for x in group):
            raise ValueError("Invalid measurements", metric)
        ratios = [b/a for a, b in zip(*samples)]
        print(metric, "reference / candidate medians", *map(statistics.median, samples),
              "paired candidate/reference", statistics.median(ratios),
              "candidate first / last", statistics.median(ratios[::2]),
              statistics.median(ratios[1::2]), "smaller", sum(r < 1 for r in ratios),
              "of", len(ratios))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--build", type=Path, help="Run binaries here. Omit to replay a CSV.")
    parser.add_argument("--launcher", type=Path, help="Optional external CPU affinity wrapper")
    parser.add_argument("--pairs", type=int, default=12)
    parser.add_argument("--batch", type=int, default=16)
    args = parser.parse_args()
    if args.build:
        if args.pairs <= 0 or args.pairs % 2 or args.batch <= 0:
            parser.error("An even positive pair count and a positive batch are required")
        with args.csv.open("x", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(FIELDS)
            run(args, writer)
    report(args.csv)
