"""Compare two Gaussian pulse builds. Run profiles and timings in separate jobs."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from run import invoke


TIMES = (".01", ".2")
FIELDS = ("E", "F", "Pxx", "Qxxx", "Rxxxx")


def profiles(roots, limit):
    for root in roots:
        for end in TIMES:
            folder = root / end
            folder.mkdir(exist_ok=True)
            for rank in range(1, limit + 1):
                subprocess.run([root / "gray_study", "gaussian_pulse", str(rank), "256",
                                end, "0"], cwd=folder, check=True)


def accuracy(roots, limit):
    import numpy as np
    import gaussian

    def read(root, end, rank):
        file = root / end / f"gaussian_pulse_m{rank}.csv"
        data = np.genfromtxt(file, names=True, delimiter=",")
        np.testing.assert_array_equal(data["x"], (np.arange(256) + .5) / 256)
        x = np.column_stack([data[field] for field in FIELDS[:rank + 1]])
        if not (np.isfinite(x).all() and (np.abs(x[:, 1:]) <= x[:, :1]).all()):
            raise ValueError(f"Invalid moment in {file}")
        np.testing.assert_allclose(x[:, 0].mean(), 1.e-4 + np.sqrt(2 * np.pi) * .05,
                                   rtol=0, atol=1.e-13)
        np.testing.assert_allclose(x, x[::-1] * (-1)**np.arange(rank + 1), rtol=0, atol=1.e-12)
        return x

    rows = csv.writer(sys.stdout, lineterminator="\n")
    rows.writerow(("time", "model", "old_E", "old_F", "new_E", "new_F",
                   "max_moment_change", "reference_change_E", "reference_change_F"))
    for end in TIMES:
        t = float(end)
        exact = gaussian.slab(64, 512, t)
        refined = gaussian.slab(128, 1024, t)
        norm = np.abs(exact - [1.e-4, 0]).sum(axis=0)
        change = np.abs(refined - exact).sum(axis=0) / norm
        for rank in range(1, limit + 1):
            a, b = [read(root, end, rank) for root in roots]
            old, new = [np.abs(x[:, :2] - exact).sum(axis=0) / norm for x in (a, b)]
            rows.writerow((t, rank, *old, *new, np.abs(a - b).max(), *change))
            np.testing.assert_allclose(a, b, rtol=0, atol=1.e-12)
            np.testing.assert_allclose(old, new, rtol=0, atol=1.e-12)


def timings(roots, rounds, limit, baseline_from):
    # Rotate the positions to spread slow host drift over all cases.
    old, new = [root / "gray_study" for root in roots]
    cases = []
    for rank in range(1, limit + 1):
        if rank in (baseline_from, baseline_from + 1):
            cases.append((old, rank))
        cases.append((new, rank))
    rows = csv.writer(sys.stdout, lineterminator="\n")
    rows.writerow(("round", "build", "model", "time", "steps", "seconds"))
    for end in TIMES:
        t = float(end)
        for r in range(rounds):
            k = r % len(cases)
            for binary, rank in cases[k:] + cases[:k]:
                steps, seconds = invoke(binary, ("gaussian_pulse", 256, t), rank, 1)
                if steps != (22 if t == .01 else 427):
                    raise ValueError(f"Inconsistent step count {steps} for M{rank}")
                rows.writerow((r + 1, "baseline" if binary == old else "current",
                               rank, t, steps, seconds))
                sys.stdout.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["profiles", "accuracy", "timings"])
    parser.add_argument("baseline", type=Path)
    parser.add_argument("current", type=Path)
    parser.add_argument("--rounds", type=int, default=6)
    parser.add_argument("--through", type=int, choices=(2, 3, 4), default=4,
                        help="highest moment order to compare")
    parser.add_argument("--baseline-from", type=int, choices=(2, 3), default=2,
                        help="time both builds for this order and the next one")
    args = parser.parse_args()
    roots = (args.baseline.resolve(strict=True), args.current.resolve(strict=True))
    if roots[0] == roots[1]:
        parser.error("The two builds must be in separate directories")
    if args.mode == "profiles":
        profiles(roots, args.through)
    elif args.mode == "accuracy":
        accuracy(roots, args.through)
    else:
        timings(roots, args.rounds, args.through, args.baseline_from)
