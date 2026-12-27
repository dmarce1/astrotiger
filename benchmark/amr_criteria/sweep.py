#!/usr/bin/env python3
"""Run each adaptive evolution in a separate process."""
import argparse
import csv
from pathlib import Path
import subprocess

HEADER = ("case,method,threshold,peak_bytes,rss_kib,error,cells,steps,"
          "initial_cells,final_cells,changes,max_drift,end_time,scale")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--plan", type=Path, default=Path(__file__).with_name("thresholds.txt"))
    parser.add_argument("--scale", type=int, default=1, choices=[1, 2, 3, 4])
    args = parser.parse_args()
    exe = str(args.binary.resolve())
    subprocess.run([exe], check=True)
    seen = set()
    if args.output.exists():
        with args.output.open() as stream:
            rows = csv.DictReader(stream)
            if rows.fieldnames != HEADER.split(","):
                raise ValueError("Inconsistent CSV header")
            for row in rows:
                if int(row["scale"]) != args.scale:
                    raise ValueError("Use a fresh output file for a different quadrature")
                seen.add((row["case"], row["method"], row["threshold"]))
    with args.output.open("a") as stream:
        if not stream.tell():
            print(HEADER, file=stream, flush=True)
        for line in args.plan.read_text().splitlines():
            tokens = line.split("#")[0].split()
            if not tokens:
                continue
            case, method, *thresholds = tokens
            for threshold in thresholds:
                key = case, method, threshold
                if key in seen:
                    continue
                result = subprocess.check_output([exe, *key, str(args.scale)], text=True).strip()
                values = result.split(",")
                if tuple(values[:3]) != key or len(values) != len(HEADER.split(",")):
                    raise ValueError(f"Unexpected measurement {result!r}")
                print(result, file=stream, flush=True)
                seen.add(key)


if __name__ == "__main__":
    main()
