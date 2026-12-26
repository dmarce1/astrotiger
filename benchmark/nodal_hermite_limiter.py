"""Join stellar limiter traces by stage, element and interior face for two jet3 builds."""

import argparse
import csv
import math
from pathlib import Path


def read_case(folder, stem, steps, initial):
    with (folder / (stem + ".csv")).open() as stream:
        records = list(csv.DictReader(stream))
    refs = ("auto", "spinwb") if initial == "spin" else ("spinwb",)
    traces = {(k, r): {} for k in ("scalar", "simd") for r in refs}
    with (folder / (stem + ".faces")).open() as stream:
        for face in csv.DictReader(stream):
            trace = traces[face["kernel"], face["reference"]]
            key = tuple(int(face[x]) for x in ("stage", "element", "edge"))
            theta, ulp, same, mass = (float(face[x]) for x in
                                      ("theta", "ulp", "same_endpoints", "rejected_mass"))
            if (key in trace or not 1 <= key[0] <= steps * 10 or not 0 <= key[2] < 144
                    or not 0 <= theta < 1 or same not in (0, 1)
                    or not 0 <= ulp < math.inf or not 0 <= mass < math.inf):
                raise ValueError(f"Invalid face {face}")
            trace[key] = (theta, ulp, int(same), mass)

    rows = {(r["kernel"], r["reference"]): r for r in records}
    if rows.keys() != traces.keys() or len(records) != len(rows):
        raise ValueError(f"Incomplete audit in {folder}/{stem}")
    for key, row in rows.items():
        if (int(row["steps"]) != steps or int(row["stages"]) != steps * 10
                or int(row["limited"]) != len(traces[key])
                or (int(row["packed"]) > 0) != (key[0] == "simd")
                or any(not math.isfinite(float(v)) for k, v in row.items()
                       if k not in ("reference", "kernel"))):
            raise ValueError(f"Inconsistent audit {row}")
    for ref in refs:
        scalar, simd = ("scalar", ref), ("simd", ref)
        if traces[scalar] != traces[simd] or any(
                rows[scalar][k] != rows[simd][k] for k in rows[scalar]
                if k not in ("kernel", "packed")):
            raise ValueError(f"Kernel mismatch in {folder}/{stem}, {ref}")
    return rows, traces


def summarize(trace, other):
    extra = trace.keys() - other.keys()
    rows = list(trace.values())
    return dict(zero=sum(t == 0 for t, *_ in rows),
                same=sum(row[2] for row in rows),
                le_half=sum(row[1] <= .5 for row in rows),
                le_one=sum(row[1] <= 1 for row in rows),
                le_eight=sum(row[1] <= 8 for row in rows),
                le_64=sum(row[1] <= 64 for row in rows),
                max_ulp=max((row[1] for row in rows), default=0),
                rejected_mass=math.fsum(row[3] for row in rows),
                exclusive=len(extra),
                exclusive_same=sum(trace[k][2] for k in extra),
                exclusive_le_one=sum(trace[k][1] <= 1 for k in extra),
                exclusive_le_eight=sum(trace[k][1] <= 8 for k in extra),
                exclusive_mass=math.fsum(trace[k][3] for k in extra))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("old", "new", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--full-only", action="store_true", help="Only the 16 cubed spin replay")
    args = parser.parse_args()
    output = []
    for n, flux, initial, steps in ((16, "HLLC", "spin", 1), (8, "HLLC", "spin", 5),
                                    (8, "LLF", "spin", 5), (8, "HLLC", "tiny", 1)):
        if n == 8 and args.full_only:
            continue
        stem = f"{n}_{flux}_{initial}"
        runs = [read_case(folder, stem, steps, initial) for folder in (args.old, args.new)]
        if n == 8 and runs[0] != runs[1]:
            raise ValueError(f"Compact projection mismatch in {stem}")
        for idx, (rows, traces) in enumerate(runs):
            for key, row in rows.items():
                output.append(dict(M=n, flux=flux, initial=initial, method=("old", "new")[idx],
                                   **row, **summarize(traces[key], runs[1 - idx][1][key])))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=output[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)


if __name__ == "__main__":
    main()
