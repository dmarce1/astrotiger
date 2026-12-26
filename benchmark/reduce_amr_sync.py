#!/usr/bin/env python3
"""Pair same-host maximum-reduction records from bench_distributed.py --sync-trace.

Read the harness's standard error on stdin. Write one row per collective
on stdout. Use only when all processes share the same steady clock.
"""
import argparse
from collections import defaultdict
import csv
import sys


def collect(lines, sites):
    events = defaultdict(dict)
    counts = defaultdict(int)
    for line in lines:
        if "amr_maximum " not in line and "amr_worker " not in line:
            continue
        case, mode, sample, kind, fields = line.split(maxsplit=4)
        key = case, mode, sample
        values = dict(kv.split("=", 1) for kv in fields.split())
        site = int(values["site"])
        if not 0 <= site < sites:
            raise ValueError(f"unexpected locality {site} for {key}")
        if kind == "amr_worker":
            counts[key, site] += int(values["reductions"])
            continue
        call = int(values["call"])
        rank_times = events[key, call]
        if call <= 0 or site in rank_times:
            raise ValueError(f"invalid or duplicate maximum record for {key}, call {call}")
        rank_times[site] = int(values["begin_ns"]), int(values["end_ns"])
    if not events:
        raise ValueError("missing maximum records, use --sync-trace")
    for key in sorted({k for k, _ in counts} | {k for k, _ in events}):
        total = counts[key, 0]
        if not total or any(counts[key, i] != total for i in range(sites)):
            raise ValueError(f"worker reduction counts disagree for {key}")
        for call in range(1, total + 1):
            times = events.pop((key, call), {})
            if len(times) != sites:
                raise ValueError(f"missing rank records for {key}, call {call}")
            start = min(begin for begin, _ in times.values())
            last = max(begin for begin, _ in times.values())
            first_out = min(end for _, end in times.values())
            end = max(end for _, end in times.values())
            if first_out < last:
                raise ValueError(f"clocks or calls do not align for {key}, call {call}")
            offsets = [t - start for i in range(sites) for t in times[i]]
            yield [*key, call, last - start, end - last, *offsets]
    if events:
        raise ValueError("more maximum records than reported by workers")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--localities", type=int, default=2)
    args = parser.parse_args()
    if args.localities < 2:
        parser.error("expected two or more localities")
    output = csv.writer(sys.stdout, lineterminator="\n")
    fields = [f"rank_{i}_{event}_ns" for i in range(args.localities) for event in ("in", "out")]
    output.writerow(["case", "mode", "repeat", "call", "arrival_spread_ns", "after_last_ns", *fields])
    output.writerows(collect(sys.stdin, args.localities))


if __name__ == "__main__":
    main()
