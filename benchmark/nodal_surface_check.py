"""Verify the raw diagnostic histories and keep failed runs in the summary."""

import csv
import math
import sys
from collections import Counter
from pathlib import Path

from nodal_surface_runs import cases, tag


def verify(history, args):
    solver, side, variant, steps, speed, end, initial = args
    previous = {}
    for row in history:
        assert None not in row and None not in row.values()
        assert (row['solver'], row['variant'], row['initial']) == (solver, variant, initial)
        x = {k: float(v) for k, v in row.items() if k not in ('solver', 'variant', 'initial')}
        assert all(map(math.isfinite, x.values())), args
        assert (x['M'], x['steps'], x['speed'], x['end']) == (int(side), int(steps), float(speed), float(end))
        assert math.isclose(x['dt'] * x['steps'], x['end'])
        assert math.isclose(x['step'] * x['dt'], x['t']) and math.isclose(x['h'] * x['M'], 10)
        assert x['stages'] == 10 * (x['step'] + x['splits'])
        assert x['fallbacks'] <= x['stages'] and x['shortfalls'] <= x['splits']
        assert x['min_heat'] > 0 and 0 < x['wet'] <= 64 * x['M']**3
        for name in ('mass', 'energy', 'P', 'L'):
            assert 0 <= x[name + '_error'] <= x['peak_' + name] < 1.e-12
        for name in x:
            if name.startswith('peak_') or name in ('stages', 'fallbacks', 'splits', 'shortfalls'):
                assert x[name] >= previous.get(name, 0)
        assert math.isclose(x['core_l1'] + x['shell_l1'] + x['far_l1'], x['rho_l1'], abs_tol=1.e-16)
        assert math.isclose(x['near_exterior'] + x['far_l1'], x['exterior_mass'], abs_tol=1.e-16)
        assert x['rho_l1'] + 1.e-14 >= x['quadrature_floor']
        assert x['shell_change'] <= x['change_l1'] and x['tracer_shell'] <= x['tracer_l1']
        assert x['reference_l1'] < 1.e-8
        if x['step'] == 0:
            assert x['change_l1'] == x['drift_l1'] == 0
        if initial == 'continuum':
            assert math.isclose(x['change_l1'], x['rho_l1'], abs_tol=1.e-15)
        previous = x


def summarize(folder, output):
    names = [tag(args) for args in cases()]
    stages = (folder / 'main.txt').read_text().splitlines()
    status = dict(line.split() for line in stages)
    assert len(names) == len(stages) == len(status) == len(set(names))
    assert set(status) == set(names) == {p.stem for p in folder.glob('*.csv')}
    rows, initial, reasons = [], {}, Counter()
    for args in cases():
        name = tag(args)
        with (folder / (name + '.csv')).open() as source:
            history = list(csv.DictReader(source))
        verify(history, args)
        n = int(args[3])
        expected = [0] + ([n // 2] if n % 2 == 0 else []) + [n]
        assert [int(r['step']) for r in history] == expected[:len(history)], name
        key = args[1], args[-1]
        first = {k: v for k, v in history[0].items() if k not in ('solver', 'variant', 'steps', 'dt')}
        assert initial.setdefault(key, first) == first, name
        log = folder / (name + '.log')
        lines = log.read_text().splitlines() if log.exists() else []
        last = history[-1]
        if status[name] == 'ok':
            assert len(history) == len(expected) and len(lines) == int(last['splits']), name
            reason = ''
        else:
            assert status[name] == 'rejected' and len(history) < len(expected) and lines, name
            reason = lines.pop()
            assert not reason.startswith('subdividing')
        for line in lines:
            assert line.startswith('subdividing step at depth ')
            reasons[line.split(' after ')[1]] += 1
        # Preserve the last *saved* sample in failed cases, never extrapolate.
        rows.append(dict(status=status[name], failure=reason, logged_splits=len(lines),
                         initial_rho_l1=history[0]['rho_l1'], initial_shell_l1=history[0]['shell_l1'],
                         **last))
    rows.sort(key=lambda r: (r['initial'], r['variant'], int(r['M']), int(r['steps']), r['solver']))
    with open(output, 'w', newline='') as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(Counter(status.values()), 'logged subdivisions', reasons)


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Verification requires Python assertions. Run without -O.')
    summarize(Path(sys.argv[1] if len(sys.argv) > 1 else 'measured'),
              sys.argv[2] if len(sys.argv) > 2 else 'nodal_surface_accuracy_mrcharlie.csv')
