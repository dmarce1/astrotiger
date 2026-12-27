"""Rotate matched production Gaussian runs. The old full pulse is profiled separately."""
import argparse
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from run import invoke


def measure(baseline, optimized, rounds):
    cases = [("baseline", baseline, 4, .01), ("current", optimized, 3, .01),
             ("current", optimized, 4, .01), ("current", optimized, 3, .2),
             ("current", optimized, 4, .2)]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("round", "build", "model", "time", "steps", "seconds"))
    for run in range(rounds):
        k = run % len(cases)
        for label, binary, rank, t in cases[k:] + cases[:k]:
            steps, seconds = invoke(binary, ("gaussian_pulse", 256, t), rank, 1)
            if steps != (22 if t == .01 else 427):
                raise ValueError(f"Unexpected step count {steps}")
            writer.writerow((run + 1, label, rank, t, steps, seconds))
            sys.stdout.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("optimized", type=Path)
    parser.add_argument("--rounds", type=int, default=5)
    args = parser.parse_args()
    measure(args.baseline.resolve(strict=True), args.optimized.resolve(strict=True), args.rounds)
