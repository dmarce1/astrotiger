#!/usr/bin/env python3
"""Validate a completed volume study, calculate rates and export scalar errors."""
import argparse
import csv
import json
import math
from pathlib import Path
import re

import numpy as np

from volume_convergence import plans
from volume_radiation_reference import reference


def scalar(log, key):
    values = re.findall(rf'(?:^|\s){key}=(\S+)', log)
    if not values:
        raise ValueError(f'Missing {key} in {log[-500:]}')
    return float(values[-1])


def measure(directory, name, width, end, metric):
    record = json.loads((directory / 'success.json').read_text())
    flags = dict(flag.split('=', 1) for flag in record['flags'] if '=' in flag)
    if int(flags['--grid.cellsPerAxis']) != width or float(flags.get('--run.finalTime', 0)) != end:
        raise ValueError(f'Inconsistent record {directory}')
    log = (directory / 'run.log').read_text()
    if end and not math.isclose(scalar(log, 'final_time'), end, rel_tol=1.e-9):
        raise ValueError(f'Unexpected reported time {directory}')
    if name in ('sod_3d', 'sedov_3d'):
        from volume_shocks import reference as shock
        error = shock(name, width, end, directory)
    elif '_3d_m' in name:
        ratio = scalar(log, 'c_over_chat')
        if not scalar(log, 'energy_residual') < 1.e-8 or scalar(log, 'steps') < 1:
            raise ValueError(f'Invalid energy budget or step count {directory}')
        path = directory / (name + '.csv')
        with path.open() as stream:
            columns = stream.readline().strip().split(',')
            table = np.loadtxt(stream, dtype=[(k, float) for k in columns], delimiter=',')
        ncell = math.prod(int(scalar(log, a)) for a in ('nx', 'ny', 'nz'))
        if table.size != ncell or not np.isfinite(table.view(float)).all() or table['E'].min() < 0:
            raise ValueError(f'Invalid volume {directory}')
        base, rank = name.rsplit('_3d_m', 1)
        metrics = reference(base, int(rank), width, end, table, ratio=ratio)
        error = metrics[metric]
    else:
        error = scalar(log, metric)
    if not math.isfinite(error) or error < 0:
        raise ValueError(f'Invalid {metric} at {directory}')
    return error, record['sha256']


def evaluate(root, select):
    for family, name, widths, t, metric, ref in plans():
        if not re.search(select, name):
            continue
        prev = None
        for width in widths:
            directory = root / name / str(width)
            error, sha = measure(directory, name, width, t, metric)
            rate = ''
            if prev and min(error, prev[1]) > 0:
                rate = f'{math.log(prev[1]/error)/math.log(width/prev[0]):.8g}'
            yield (family, name, width, t, metric, ref, f'{error:.12g}', rate, sha)
            prev = width, error


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--select', default='.')
    args = parser.parse_args()
    rows = list(evaluate(args.root, args.select))
    with args.output.open('w', newline='') as stream:
        table = csv.writer(stream, lineterminator='\n')
        table.writerow(['family', 'problem', 'width', 'time', 'metric', 'reference',
                        'error', 'rate', 'executable_sha256'])
        table.writerows(rows)
    print(f'{len(rows)} measured errors written to {args.output}')
