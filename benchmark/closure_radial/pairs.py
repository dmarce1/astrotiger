"""Run the two already checked executables on one reserved CPU."""
import csv
import math
import subprocess
import sys
import time

cases = ("retry", "skew", "regular", "radial", "dipole")
versions = ("base", "trial")


def sample(version, case, repeat):
    text = subprocess.check_output(
        [f"./{version}.probe", case, str(repeat)], text=True, timeout=6)
    count, ns, warm, checksum = text.strip().split(",")
    if int(count) <= 0 or int(ns) <= 0:
        raise ValueError(text)
    return int(count), int(ns), warm, checksum


def main():
    start = time.monotonic()
    rounds = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    target = float(sys.argv[2]) if len(sys.argv) > 2 else .065
    if not (rounds > 0 and target > 0):
        raise ValueError("Positive rounds and batch duration required")
    repeats = {}
    reference = {}
    for case in cases:
        for version in versions:
            _, ns, warm, _ = sample(version, case, 1)
            if reference.setdefault(case, warm) != warm:
                raise ValueError(f"Warmup mismatch in {case}")
            repeats[version, case] = max(1, round(target * 1.e9 / ns))
        if case not in ("retry", "skew"):
            count = min(repeats[v, case] for v in versions)
            for v in versions:
                repeats[v, case] = count

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("pair", "case", "version", "position", "count", "ns", "warm", "sum"))
    for pair in range(rounds):
        for j in range(len(cases)):
            case = cases[(j + pair) % len(cases)]
            order = versions if (pair + cases.index(case)) % 2 == 0 else versions[::-1]
            for position, version in enumerate(order):
                repeat = repeats[version, case]
                result = sample(version, case, repeat)
                _, _, warm, total = result
                if (warm != reference[case] or not math.isfinite(float.fromhex(total))
                        or total != reference.setdefault((case, repeat), total)):
                    raise ValueError(f"Checksum mismatch in {case}")
                writer.writerow((pair, case, version, position, *result))
        sys.stdout.flush()
    print(f"Completed {rounds} pairs per case in {time.monotonic()-start:.3f} s",
          file=sys.stderr)


if __name__ == "__main__":
    main()
