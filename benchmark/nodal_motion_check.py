"""Check every saved state, preserve failures and compute paired convergence fits."""

import csv
import math
import sys
from pathlib import Path
from statistics import linear_regression

from nodal_motion_runs import cases, tag
from nodal_surface_check import verify


def histories(folder, jobs):
    jobs = list(jobs)
    labels = folder.with_suffix('.txt').read_text().splitlines()
    # A host time limit can stop the whole runner between status writes.
    # Require an explicit list so a missing output cannot pass unnoticed.
    timed = folder.with_suffix('.timeouts')
    if timed.exists():
        labels.extend(name + ' timeout' for name in timed.read_text().splitlines())
    status = dict(line.split() for line in labels)
    assert len(labels) == len(status) == len(jobs)
    assert set(status) == {tag(c) for c in jobs} == {p.stem for p in folder.glob('*.csv')}
    rows, starts = [], {}
    for case in jobs:
        name = tag(case)
        solver, n, steps, speed, initial = case
        with (folder / (name + '.csv')).open() as f:
            history = list(csv.DictReader(f))
        verify(history, [solver, n, 'full', steps, speed, .6, initial])
        expected = [0, steps // 2, steps]
        assert history and [int(r['step']) for r in history] == expected[:len(history)], name
        first = {k: v for k, v in history[0].items() if k not in ('solver', 'steps', 'dt')}
        assert starts.setdefault((n, speed, initial), first) == first
        for field in ('redistributions', 'redistributed'):
            values = [float(r[field]) for r in history]
            assert values[0] == 0 and values == sorted(values)
        if 'speed_limited' in first:
            for field in ('speed_limited', 'returned_energy', 'max_limited_specific',
                          'neighbor_transfers'):
                values = [float(r[field]) for r in history]
                assert values[0] == 0 and values == sorted(values), (name, field)
                if not speed:
                    assert values[-1] == 0, (name, field)
            for r in history:
                assert int(r['neighbor_transfers']) <= int(r['redistributions']), name
                assert int(r['speed_limited']) <= 64 * n**3 * int(r['stages']), name
        last = history[-1]
        lines = (folder / (name + '.log')).read_text().splitlines()
        failure = ''
        if status[name] == 'ok':
            assert len(history) == len(expected) and len(lines) == int(last['splits']), name
            if not speed:
                assert float(last['drift_l1']) < 1.e-12 and int(last['redistributions']) == 0
        elif status[name] == 'timeout':
            assert len(history) < len(expected), name
            failure = 'host time limit'
        else:
            assert status[name] == 'rejected' and len(history) < len(expected) and lines, name
            failure = lines.pop()
            assert not failure.startswith('subdividing')
        assert all(s.startswith('subdividing step at depth ') for s in lines)
        mid = history[1] if len(history) > 1 else {}
        rows.append(dict(status=status[name], failure=failure, logged_splits=len(lines),
                         midpoint_change_l1=mid.get('change_l1', ''),
                         midpoint_shell_change=mid.get('shell_change', ''),
                         midpoint_fallbacks=mid.get('fallbacks', ''),
                         midpoint_splits=mid.get('splits', ''),
                         initial_rho_l1=history[0]['rho_l1'], initial_shell_l1=history[0]['shell_l1'],
                         **last))

    return rows


def summarize(folder, output, steady=None):
    rows = histories(folder, cases())
    if steady is not None:
        jobs = [(flux, 32, 16, 0., 'discrete') for flux in ('HLLC', 'LLF')]
        rows.extend(histories(steady, jobs))
    with open(output, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    return rows


def fits(rows, midpoint=False):
    data = {(r['initial'], r['solver'], int(r['M'])): r for r in rows
            if (r['midpoint_change_l1'] if midpoint else r['status'] == 'ok')
            and r['variant'] == 'full' and float(r['speed']) == .12
            and 2 * int(r['steps']) == int(r['M'])}
    for initial in ('discrete', 'continuum'):
        solvers = ('HLLC', 'LLF')
        for top in (24, 32):
            ns = [n for n in (8, 12, 16, 20, 24, 32)
                  if n <= top and all((initial, s, n) in data for s in solvers)]
            if len(ns) < 2 or ns[-1] != top:
                continue
            print(initial, ns)
            fields = ('midpoint_shell_change', 'midpoint_change_l1') if midpoint else (
                'shell_change', 'change_l1', 'rho_l1', 'exterior_mass')
            for field in fields:
                for s in solvers:
                    x = [math.log(10 / n) for n in ns]
                    y = [math.log(float(data[initial, s, n][field])) for n in ns]
                    print(field, s, round(linear_regression(x, y).slope, 4))


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Run with assertions enabled.')
    if len(sys.argv) not in (3, 4):
        sys.exit('Usage: nodal_motion_check.py full output.csv [steady32_folder]')
    rows = summarize(Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]) if len(sys.argv) == 4 else None)
    fits(rows, midpoint=True)
    fits(rows)
    if any(r['status'] != 'ok' for r in rows):
        sys.exit('At least one case did not complete. See the summary.')
