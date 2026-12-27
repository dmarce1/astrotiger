"""Screen FMM settings, refine fast qualifying choices, then time frozen cases."""

import argparse
import csv
import itertools
import math
from pathlib import Path
import statistics
import subprocess
import sys

FIELDS = ("boundary n method order degree separation2 leaf smooth round batch setup_ms "
          "solve_ms force_ms peak_kib phi_l2 g_l2 checksum").split()
PARAMS = ("method", "order", "degree", "separation2", "leaf", "smooth")
WIDTHS = (8, 16, 32, 64)
# Neither 7 nor 15 is a sum of three squares. The neighboring cuts are identical.
CUTS = (4, 5, 6, 8, 9, 10, 11, 12, 13, 14, 16)
DEGREES = (6, 8, 10, 12, 14)
LEAVES = (4, 8)


def methods(boundary):
    return ("mg",) if boundary == "periodic" else ("mg", "james")


def references(boundary):
    return [(m, order, 0, 0, 0, 0) for order in (2, 4) for m in methods(boundary)]


def request(row):
    return (row["method"], *(int(row[k]) for k in PARAMS[1:]))


def sweep(binary, boundary, n, candidates, rounds):
    stdin = "".join(" ".join(map(str, case)) + "\n" for case in candidates)
    run = subprocess.run([binary, boundary, str(n), str(rounds)], input=stdin,
                         text=True, check=True, stdout=subprocess.PIPE)
    rows = list(csv.DictReader(run.stdout.splitlines(), fieldnames=FIELDS))
    if len(rows) != len(candidates) * max(1, rounds):
        raise ValueError("Missing samples")
    for i, row in enumerate(rows):
        r, position = divmod(i, len(candidates))
        if (int(row["round"]) != r or int(row["n"]) != n or row["boundary"] != boundary
                or request(row) != candidates[(position + r) % len(candidates)]):
            raise ValueError("Unexpected case or rotation")
        for key in ("solve_ms", "force_ms", "phi_l2", "g_l2", "checksum"):
            if not (0 < float(row[key]) < math.inf):
                raise ValueError(f"Invalid {key}")
        yield row


def qualifies(row, limits):
    return all(float(row[key]) <= float(limit[key])
               for key in ("phi_l2", "g_l2") for limit in limits)


def ranked(data, limits):
    times = {}
    for row in data:
        if row["method"] == "fmm" and qualifies(row, limits):
            times.setdefault(request(row), []).append(
                float(row["solve_ms"]) + float(row["force_ms"]))
    return sorted(times, key=lambda k: statistics.median(times[k]))


def caps(screen, boundary, order):
    result = [r for r in screen if r["method"] in methods(boundary) and int(r["order"]) == order]
    if sorted(r["method"] for r in result) != sorted(methods(boundary)):
        raise ValueError("Missing multigrid reference")
    return result


def shortlist(screen, boundary, count):
    selected = []
    for order in (2, 4):
        ranked_cases = ranked(screen, caps(screen, boundary, order))
        if not ranked_cases:
            raise ValueError(f"No matching settings for {boundary} order {order}")
        selected.extend(ranked_cases[:count])
    return list(dict.fromkeys(selected))


def pick(screen, refined, boundary):
    winners = []
    for order in (2, 4):
        limits = caps(screen, boundary, order)
        best = ranked(refined, limits)[0]
        winners.append((f"fmm{order}", *best[1:]))
    return winners


def group(rows, boundary, n):
    return [r for r in rows if r["boundary"] == boundary and int(r["n"]) == n]


def read(path):
    with Path(path).open() as source:
        return list(csv.DictReader(source))


def write(rows, output):
    for row in rows:
        output.writerow(row)
    sys.stdout.flush()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("screen", "refine", "time"))
    parser.add_argument("binary")
    parser.add_argument("boundary", choices=("periodic", "isolated", "both"))
    parser.add_argument("--widths", nargs="+", type=int, default=WIDTHS)
    parser.add_argument("--screen", nargs="+", default=[])
    parser.add_argument("--refined", nargs="+", default=[])
    parser.add_argument("--top", type=int, default=3)
    parser.add_argument("--rounds", type=int, default=3)
    args = parser.parse_args()
    if args.top < 1 or args.rounds < 1:
        parser.error("top and rounds must be positive")
    boundaries = ("periodic", "isolated") if args.boundary == "both" else (args.boundary,)
    output = csv.DictWriter(sys.stdout, fieldnames=FIELDS, lineterminator="\n")
    output.writeheader()
    screen = [r for path in args.screen for r in read(path)]
    refined = [r for path in args.refined for r in read(path)]
    for n in args.widths:
        for boundary in boundaries:
            reference = references(boundary)
            if args.mode == "screen":
                settings = [("fmm", 4, p, s, b, 1) for p, s, b in
                            itertools.product(DEGREES, CUTS, LEAVES)]
                cases = reference + [("fmm_base", 4, 12, 9, 4, 0)] + settings
                for case in cases:
                    write(sweep(args.binary, boundary, n, [case], 0), output)
            else:
                trials = group(screen, boundary, n)
                if args.mode == "refine":
                    cases = shortlist(trials, boundary, args.top)
                else:
                    winners = pick(trials, group(refined, boundary, n), boundary)
                    # Unchanged four-point derivative and a smooth control at
                    # the original expansion, opening distance and leaf width.
                    cases = reference + winners + [("fmm_base", 4, 12, 9, 4, 0),
                                                   ("fmm_smooth", 4, 12, 9, 4, 1)]
                write(sweep(args.binary, boundary, n, cases, args.rounds), output)
            print(f"{args.mode} {boundary} {n} complete", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
