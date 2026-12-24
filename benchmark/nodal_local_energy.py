"""Exercise the local energy limiter on the translating and stationary rotating star."""

import csv
import os
import sys
from pathlib import Path

from nodal_motion_check import histories
from nodal_motion_runs import run


def cases():
    for speed, initial in ((.12, 'discrete'), (.12, 'continuum'), (0., 'discrete')):
        for solver in ('HLLC', 'LLF'):
            yield solver, 32, 16, speed, initial


def check(folder, output):
    rows = histories(folder, cases())
    with open(output, 'w', newline='') as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        assert r['status'] == 'ok' and int(r['stages']) == 160
        assert not any(int(r[k]) for k in ('splits', 'fallbacks', 'shortfalls'))
        assert abs(float(r['com_error'])) < 1.e-12
        assert float(r['max_reserve_courant']) < .900000000001
        assert float(r['max_reserve_specific']) <= .878906250001
        assert 0 <= float(r['face_energy']) <= float(r['returned_energy']) * (1 + 1.e-12)
        assert 0 <= float(r['residual_heat']) <= float(r['returned_energy']) * (1 + 1.e-12)
        assert float(r['rounding_energy']) < 1.e-14
        if not float(r['speed']):
            assert all(float(r[k]) == 0 for k in ('face_returns', 'face_energy', 'rounding_energy',
                       'saturated', 'residual_heat', 'max_reserve_courant', 'max_reserve_specific'))
        else:
            assert int(r['face_returns']) > 0 and float(r['face_energy']) > 0
        print(r['solver'], r['initial'], r['speed'], r['shell_change'], r['peak_energy'])


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Run with assertions enabled.')
    if len(sys.argv) == 4 and sys.argv[1] == 'check':
        check(Path(sys.argv[2]), sys.argv[3])
    elif len(sys.argv) >= 4 and sys.argv[1] == 'run':
        cpus = list(map(int, sys.argv[4:])) or [min(os.sched_getaffinity(0))]
        sys.exit(bool(run(sys.argv[2], sys.argv[3], cpus, cases())))
    else:
        sys.exit('Use run FOLDER EXE [CPUS...] or check FOLDER SUMMARY.csv')
