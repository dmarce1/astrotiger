"""Frozen-grid MG2 and MG4 comparison. Keep accuracy screening separate from quiet timing."""

import argparse
import csv
import math
from pathlib import Path
from statistics import median
import subprocess
import sys

HEADER = ("boundary n method order degree separation2 leaf smooth round batch setup_ms solve_ms "
          "force_ms peak_kib phi_l2 g_l2 checksum").split()
GRIDS = (8, 16, 32, 64)
BOUNDARIES = ("periodic", "isolated")
# Reuse the settings from the full prior sweep. Probe only the new M2L cuts.
SETTINGS = {4: {
    "periodic": [(6, 13, 8), (6, 11, 8), (8, 8, 4), (12, 9, 4)],
    "isolated": [(6, 4, 8), (6, 4, 4), (10, 4, 8), (14, 5, 8)],
}, 2: {
    "periodic": [(6, 13, 8), (6, 4, 4), (6, 4, 4), (10, 4, 4)],
    "isolated": [(6, 4, 8), (6, 4, 4), (6, 4, 4), (6, 5, 4)],
}}
# Nested thresholds in order of increasing retained arithmetic. Select the
# first meeting BOTH error limits, with fixed order as the last fallback.
CUTS = {4: {
    ("periodic", 32): [(11,), (16,), (25,), (36,)],
    ("periodic", 64): [(11, 18, 29), (11, 18), (13, 20), (16, 25), (16,)],
    ("isolated", 32): [(6, 10), (8, 13), (9, 16), (10,)],
    ("isolated", 64): [(7, 10, 17, 26), (8, 13, 21), (9, 16, 25), (11, 18), (13,)],
}, 2: {("periodic", 64): [(6, 10), (8, 13), (9, 16), (10,)]}}


def options(target, bc, n, cuts=None):
    p, s, b = SETTINGS[target][bc][GRIDS.index(n)]
    if cuts:
        return 'fmm_cut', 4, p, s, b, 1, *cuts, *([0] * (4 - len(cuts)))
    return 'fmm_fixed', 4, p, s, b, 1


def references(target, bc):
    yield 'mg', target, 0, 0, 0, 0
    if bc == 'periodic':
        yield f'fft{target}', target, 0, 0, 0, 0
        yield 'fft', 4, 0, 0, 0, 0
    else:
        yield 'james', target, 0, 0, 0, 0


def label(spec):
    return spec[0] + ''.join(f'_{v}' for v in spec[6:] if v)


def invoke(exe, bc, n, rounds, specs):
    data = ''.join(' '.join(map(str, s)) + '\n' for s in specs)
    result = subprocess.run([exe, bc, str(n), str(rounds)], input=data,
                            text=True, check=True, stdout=subprocess.PIPE)
    rows = list(csv.DictReader(result.stdout.splitlines(), fieldnames=HEADER))
    check_order(rows, bc, n, max(rounds, 1), specs)
    return rows


def errors(row):
    return float(row['phi_l2']), float(row['g_l2'])


def check_order(rows, bc, n, rounds, specs):
    if len(rows) != rounds * len(specs):
        raise ValueError('Incomplete trial block')
    for i, row in enumerate(rows):
        r, pos = divmod(i, len(specs))
        spec = specs[(pos + r) % len(specs)]
        if (row['boundary'] != bc or int(row['n']) != n or row['method'] != label(spec)
                or int(row['round']) != r or list(map(int, (row[k] for k in HEADER[3:8]))) != list(spec[1:6])):
            raise ValueError(f'Unexpected trial {row}')


def qualified(row, block):
    refs = [r for r in block if r['method'] in ('mg', 'james')]
    return all(a <= b for r in refs for a, b in zip(errors(row), errors(r)))


def check_probe(rows):
    # Independent pre-optimization control. That study zeroed high
    # derivatives while still executing all degree-12 products.
    path = Path(__file__).resolve().parents[1] / 'tuned/profile/strict/orders.csv'
    with path.open() as stream:
        probes = {tuple(int(r[k]) for k in ('cut10', 'cut8', 'cut6') if r[k] != '99'): r
                  for r in csv.DictReader(stream)}
    for row in rows:
        if row['method'].startswith('fmm_'):
            cuts = tuple(map(int, row['method'].split('_')[2:]))
            ref = probes[cuts]
            if not all(math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-14)
                       for a, b in zip(errors(row), errors(ref))):
                raise ValueError(f'Unexpected translation error for {cuts}')


def screen(exe, target, bc, n):
    methods = [*references(target, bc), options(target, bc, n)]
    methods += [options(target, bc, n, c) for c in CUTS[target].get((bc, n), [])]
    rows = [invoke(exe, bc, n, -1, [m])[0] for m in methods]
    for row in rows:
        # Only the quiet window supplies elapsed times.
        for key in ('setup_ms', 'solve_ms', 'force_ms'):
            row[key] = ''
    return rows


def freeze(target, bc, n, rows):
    fixed = options(target, bc, n)
    specs = [*references(target, bc), fixed]
    trials = [options(target, bc, n, c) for c in CUTS[target].get((bc, n), [])]
    check_order(rows, bc, n, 1, specs + trials)
    if (target, bc, n) == (4, "periodic", 64):
        check_probe(rows)
    by_name = {r['method']: r for r in rows}
    if not qualified(by_name['fmm_fixed'], rows):
        raise ValueError(f'Fixed order failed at {bc} {n}')
    if bc == 'periodic' and not qualified(by_name['fft'], rows):
        raise ValueError(f'Spectral control failed at {n}')
    for trial in trials:
        if qualified(by_name[label(trial)], rows):
            specs.append(trial)
            break
    return specs


def group(path, target, bc, n):
    with path.open() as f:
        return [r for r in csv.DictReader(f) if int(r['target']) == target and r['boundary'] == bc and int(r['n']) == n]


def total(row):
    return float(row['solve_ms']) + float(row['force_ms'])


def report(rows, screen_rows, specs, bc, n, rounds):
    check_order(rows, bc, n, rounds, specs)
    groups = {label(spec): [r for r in rows if r['method'] == label(spec)] for spec in specs}
    for method, trials in groups.items():
        reference = next(r for r in screen_rows if r['method'] == method)
        for row in trials:
            if (any(row[k] != reference[k] for k in ('checksum', 'phi_l2', 'g_l2', 'batch'))
                    or not all(0 < float(row[k]) < float('inf') for k in ('solve_ms', 'force_ms'))):
                raise ValueError(f'Replay mismatch for {bc} {n} {method}')
        first = trials[0]
        times = [total(r) for r in trials]
        ratios = []
        for baseline in ('mg', 'james', 'fmm_fixed'):
            ratios.append(median(t / total(r) for t, r in zip(times, groups[baseline]))
                          if baseline in groups else '')
        yield [screen_rows[0]['target'], bc, n, method, first['degree'], first['separation2'], first['leaf'],
               reference['peak_kib'], *errors(first), int(qualified(first, rows)), rounds,
               median(float(r['solve_ms']) for r in trials),
               median(float(r['force_ms']) for r in trials),
               median(times), min(times), max(times), *ratios]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase', choices=('screen', 'time', 'report'))
    parser.add_argument('directory', type=Path)
    parser.add_argument('--exe', type=Path, default=Path('build/gravity_compare/tune'))
    parser.add_argument('--rounds', type=int, default=6)
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error('rounds must be positive')
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['target', *HEADER] if args.phase != 'report' else
                    ('target boundary n method degree separation2 leaf peak_kib phi_l2 g_l2 qualified rounds '
                     'solve_ms force_ms total_ms min_ms max_ms over_mg over_james over_fixed').split())
    for target in (4, 2):
        for n in GRIDS:
            for bc in BOUNDARIES:
                if args.phase == 'screen':
                    rows = screen(args.exe.resolve(), target, bc, n)
                    freeze(target, bc, n, rows)
                    writer.writerows([target, *(r[k] for k in HEADER)] for r in rows)
                else:
                    base = group(args.directory / 'screen.csv', target, bc, n)
                    specs = freeze(target, bc, n, base)
                    if args.phase == 'time':
                        trials = invoke(args.exe.resolve(), bc, n, args.rounds, specs)
                        writer.writerows([target, *(r[k] for k in HEADER)] for r in trials)
                    else:
                        trials = group(args.directory / 'timed.csv', target, bc, n)
                        writer.writerows(report(trials, base, specs, bc, n, args.rounds))
                sys.stdout.flush()


if __name__ == '__main__':
    main()
