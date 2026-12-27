"""Check the full sweep and frozen trials, then summarize timings as CSV."""

import argparse
import csv
import itertools
import math
import statistics
import sys
from pathlib import Path

import sweep


def check(rows, cases, rounds, screen=None):
    if len(rows) != len(cases) * rounds:
        raise ValueError(f"Expected {len(cases)} cases x {rounds} rounds")
    for i, row in enumerate(rows):
        r, pos = divmod(i, len(cases))
        case = cases[(pos + r) % len(cases)]
        if sweep.request(row) != case or int(row["round"]) != r:
            raise ValueError(f"Unexpected trial {row}")
        for k in ("setup_ms", "solve_ms", "force_ms", "phi_l2", "g_l2", "checksum"):
            if not 0 < float(row[k]) < math.inf:
                raise ValueError(f"Invalid {k} in {row}")
        if screen is None:
            if int(row["peak_kib"]) <= 0:
                raise ValueError("Missing process high-water mark")
        else:
            original = screen[screen_key(case)]
            for k in ("phi_l2", "g_l2", "checksum"):
                if not math.isclose(float(row[k]), float(original[k]), rel_tol=1e-10, abs_tol=1e-14):
                    raise ValueError(f"Inconsistent {k} in {row}")


def screen_key(case):
    if case[0] in ("fmm2", "fmm4", "fmm_smooth"):
        return ("fmm", *case[1:])
    return case


def summarize(boundary, n, trials, refined, timed, top):
    controls = sweep.references(boundary)
    base = ("fmm_base", 4, 12, 9, 4, 0)
    smooth = ("fmm_smooth", 4, 12, 9, 4, 1)
    cases = [("fmm", 4, *params, 1) for params in
             itertools.product(sweep.DEGREES, sweep.CUTS, sweep.LEAVES)]
    check(trials, controls + [base] + cases, 1)
    screen = {sweep.request(r): r for r in trials}
    finalists = sweep.shortlist(trials, boundary, top)
    check(refined, finalists, len(refined) // len(finalists), screen)
    winners = sweep.pick(trials, refined, boundary)
    frozen = controls + winners + [base, smooth]
    rounds = len(timed) // len(frozen)
    check(timed, frozen, rounds, screen)
    samples = {k: [r for r in timed if sweep.request(r) == k] for k in frozen}
    totals = {k: [float(r["solve_ms"]) + float(r["force_ms"]) for r in rows]
              for k, rows in samples.items()}
    for case, rows in samples.items():
        original = screen[screen_key(case)]
        row = {k: rows[0][k] for k in ("boundary", "n", *sweep.PARAMS)}
        row.update(rounds=rounds, batch=original["batch"], setup_ms=original["setup_ms"],
                   peak_kib=original["peak_kib"], phi_l2=rows[0]["phi_l2"], g_l2=rows[0]["g_l2"])
        for k in ("solve_ms", "force_ms"):
            row[k] = statistics.median(float(r[k]) for r in rows)
        times = totals[case]
        row.update(total_ms=statistics.median(times), min_ms=min(times), max_ms=max(times),
                   qualified="", over_mg="", over_james="", smooth_over_tuned="")
        if case in winners:
            order = int(case[0][-1])
            limits = sweep.caps(trials, boundary, order)
            row["qualified"] = len(sweep.ranked(trials, limits))
            for control in controls:
                if control[1] == order:
                    if not sweep.qualifies(rows[0], [samples[control][0]]):
                        raise ValueError(f"Missed error target at {boundary} {n}: {case}")
                    row["over_" + control[0]] = statistics.median(
                        a / b for a, b in zip(times, totals[control]))
            row["smooth_over_tuned"] = statistics.median(
                a / b for a, b in zip(totals[smooth], times))
        yield {k: f"{v:.9g}" if isinstance(v, float) else v for k, v in row.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--top", type=int, default=3)
    parser.add_argument("--widths", type=int, nargs="+", default=sweep.WIDTHS)
    args = parser.parse_args()
    data = [sweep.read(args.directory / f"{key}.csv") for key in ("screen", "refined", "timed")]
    if any(int(row["n"]) not in args.widths or row["boundary"] not in ("periodic", "isolated")
           for table in data for row in table):
        raise ValueError("Unexpected grid or boundary")
    output = None
    for n in args.widths:
        for boundary in ("periodic", "isolated"):
            tables = [sweep.group(rows, boundary, n) for rows in data]
            for row in summarize(boundary, n, *tables, args.top):
                if output is None:
                    output = csv.DictWriter(sys.stdout, list(row), lineterminator="\n")
                    output.writeheader()
                output.writerow(row)


if __name__ == "__main__":
    main()
