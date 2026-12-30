#!/usr/bin/env python3
"""Paired kernel medians. Two untimed warm-up calls precede the measurements."""
import pathlib
import statistics as stats
import subprocess
import sys

root = pathlib.Path(sys.argv[1]).resolve()
cycles = int(sys.argv[2])
for spec in sys.argv[3:]:
    name, count = spec.split('=')
    baseline = None

    def sample(side):
        global baseline
        ns, result = subprocess.check_output([root / side / name, count], text=True).split()
        if baseline is None:
            baseline = result
        if result != baseline:
            raise RuntimeError(f'{name} checksum changed from {baseline} to {result}')
        return int(ns) / int(count)

    sample('before')
    sample('after')
    times = []
    for index in range(cycles):
        order = ('before', 'after') if index % 2 == 0 else ('after', 'before')
        t = {side: sample(side) for side in order}
        a, b = t['before'], t['after']
        times.append((a, b, 100 * (b / a - 1)))
        print(name, count, index, order[0], a, b, baseline, flush=True)
    change = [pair[2] for pair in times]
    print('median', name, *map(stats.median, zip(*times)), 'faster', sum(d < 0 for d in change),
          'of', cycles, flush=True)
