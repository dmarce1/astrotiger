"""Interleave variants, balancing position and predecessor."""
import csv
from pathlib import Path
import subprocess
import sys


variants = ("base", "powers", "stop", "both")
order = ((0, 1, 3, 2), (1, 2, 0, 3), (2, 3, 1, 0), (3, 0, 2, 1))
cases = [(n, stage) for stage in ("initial", "corrected", "closure", "weak") for n in (3, 4)]


def run(name, n, stage, repeats):
    result = subprocess.check_output([Path(name) / "probe", str(n), stage, str(repeats)])
    count, seconds = result.split()
    return int(count), float(seconds)


def measure(rounds, target):
    if rounds <= 0 or rounds % 4 or target <= 0:
        raise ValueError("positive multiple of 4 rounds and positive duration required")
    repeats = {}
    for n, stage in cases:
        batch = 100 if stage == "initial" else 4
        for name in variants:
            run(name, n, stage, 1)
        _, elapsed = run("base", n, stage, batch)
        repeats[n, stage] = max(1, round(batch * target / elapsed))
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("round", "rank", "stage", "position", "variant", "calls", "seconds"))
    for r in range(rounds):
        for n, stage in cases[::1 if r % 2 == 0 else -1]:
            for position, idx in enumerate(order[(r + cases.index((n, stage))) % 4]):
                name = variants[idx]
                count, seconds = run(name, n, stage, repeats[n, stage])
                out.writerow((r + 1, n, stage, position + 1, name, count, f"{seconds:.9f}"))
        sys.stdout.flush()


if __name__ == "__main__":
    measure(int(sys.argv[1]), float(sys.argv[2]))
