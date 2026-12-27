"""Profile and time the same single-grid AstroTiger drivers. Run from the results directory."""
import argparse
import csv
import math
from pathlib import Path
import re
import subprocess

# (catalog name, mesh width, final time). Use a smaller cube to bound the
# full-sphere Newton cost. Additional widths are for refinement only.
CASES = [
    ("streaming_front", 128, .2),
    ("streaming_wave", 64, .2),
    ("single_shadow", 48, 1.2),
    ("double_shadow", 48, 1.2),
    ("crossing_beams", 32, 6.),
    ("line_source", 16, 1.),
    ("marshak", 256, 1.),
    ("radiation", 64, .05),
    ("gaussian_diffusion", 16, .2),
    ("gaussian_pulse", 256, .2),
]
EXTRA = [
    ("streaming_front", 64, .2), ("streaming_wave", 32, .2),
    ("crossing_beams", 64, 6.), ("single_shadow", 96, 1.2),
    ("double_shadow", 96, 1.2), ("line_source", 32, 1.),
    ("gaussian_diffusion", 32, .2),
]


def label(case):
    name, n, t = case
    return f"{name}_{n}_{t:g}"


def invoke(driver, case, rank, repeats):
    name, n, t = case
    path = Path("profiles", label(case))
    path.mkdir(parents=True, exist_ok=True)
    p = subprocess.run([driver, name, str(rank), str(n), str(t), str(repeats)],
                       cwd=path, text=True, capture_output=True)
    if p.returncode:
        raise RuntimeError(f"{case} M{rank} exited {p.returncode}: {p.stderr} {p.stdout[-240:]}")
    steps = re.findall(r"\bsteps=(\d+)", p.stdout)
    if len(steps) != max(1, repeats) or len(set(steps)) != 1:
        raise ValueError(f"Inconsistent step counts for {case} M{rank}: {p.stdout[:200]}")
    if not repeats:
        (path / f"m{rank}.log").write_text(p.stdout)
        return
    seconds = float(p.stdout.split("seconds=")[-1])
    if not 0 < seconds < math.inf:
        raise ValueError("Invalid duration")
    return int(steps[0]), seconds


def profiles(driver, cases):
    for case in cases:
        for rank in range(1, 5):
            print(label(case), rank, flush=True)
            invoke(driver, case, rank, 0)


def timings(driver, cases, rounds):
    # Cyclic order balances position over every four rounds. Calibrate once,
    # then keep repetitions fixed for every measured batch of that model.
    with Path("samples.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("case", "width", "time", "model", "round", "batch", "steps", "seconds"))
        for case in cases:
            print("Timing", label(case), flush=True)
            batch = {}
            for rank in range(1, 5):
                _, s = invoke(driver, case, rank, 1)
                batch[rank] = min(512, math.ceil(.025 / s))
            for run in range(rounds):
                for j in range(4):
                    rank = 1 + (run + j) % 4
                    steps, seconds = invoke(driver, case, rank, batch[rank])
                    writer.writerow((*case, rank, run + 1, batch[rank], steps, seconds))
                    stream.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("mode", choices=["profiles", "extra", "pulse", "timings"])
    parser.add_argument("--rounds", type=int, default=4)
    parser.add_argument("--pulse-time", type=float, default=.2)
    args = parser.parse_args()
    executable = args.driver.resolve(strict=True)
    cases = [(name, n, args.pulse_time if name == "gaussian_pulse" else t) for name, n, t in CASES]
    if args.mode == "timings":
        timings(executable, cases, args.rounds)
    elif args.mode == "pulse":
        profiles(executable, [cases[-1]])
    else:
        profiles(executable, EXTRA if args.mode == "extra" else CASES)
