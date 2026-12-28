"""Validate CPU benchmark runs and write per-cell medians to stdout."""

import csv
import math
import statistics
import sys

WIDTHS = (1, 3, 7, 16, 32, 37, 64, 100)
OPERATIONS = (
    "pack_f32", "pack_f64", "unpack_f32", "unpack_f64",
    "mul_f64", "div_f64", "mul_f32", "div_f32", "mul_i32", "div_i32",
    "add_block", "sub_block", "mul_block", "div_block",
)
HEADER = ["width", "operation", "float_ns", "double_ns", "bfp_ns", "integer_ns", "hybrid_ns"]
HYBRID_HEADER = [*HEADER[:4], "baseline_ns", "hybrid_ns"]
ASM_HEADER = [*HEADER[:4], "intrinsics_ns", "assembly_ns"]
ASM_COMPARE_HEADER = [*HEADER[:2], "intrinsics_ns", "assembly_ns", "optimized_ns"]
CASES = [(str(width), op) for width in WIDTHS for op in OPERATIONS]


def read_run(path, header=HEADER):
    rows = {}
    with open(path, newline="") as stream:
        reader = csv.reader(stream)
        if next(reader, None) != header:
            raise ValueError(f"{path} has an unexpected header")
        for width, op, *fields in reader:
            key = (width, op)
            if key in rows:
                raise ValueError(f"{path} repeats {key}")
            values = tuple(map(float, fields))
            if len(values) != len(header) - 2 or not all(math.isfinite(x) and x > 0 for x in values):
                raise ValueError(f"{path} has invalid timings for {key}")
            rows[key] = values
    if rows.keys() != set(CASES):
        raise ValueError(f"{path} requires all 112 width/operation pairs")
    return rows


def main(paths):
    header = HEADER
    if paths[:1] == ["--hybrid"]:
        header, paths = HYBRID_HEADER, paths[1:]
    elif paths[:1] == ["--asm"]:
        header, paths = ASM_HEADER, paths[1:]
    elif paths[:1] == ["--asm-compare"]:
        header, paths = ASM_COMPARE_HEADER, paths[1:]
        if len(paths) != 3:
            raise SystemExit("--asm-compare requires three rotated runs")
    if not paths:
        raise SystemExit("usage: python3 bench/median.py [--hybrid|--asm|--asm-compare] cpu1.csv [cpu2.csv ...]")
    runs = [read_run(path, header) for path in paths]
    result = csv.writer(sys.stdout, lineterminator="\n")
    result.writerow(header)
    for key in CASES:
        columns = zip(*(run[key] for run in runs))
        result.writerow([*key, *(f"{statistics.median(col):.8f}" for col in columns)])


if __name__ == "__main__":
    main(sys.argv[1:])
