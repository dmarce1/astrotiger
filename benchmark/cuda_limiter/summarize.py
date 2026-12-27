"""Summarize complete alternating-order timing pairs in the working directory."""
import csv
import math
from collections import defaultdict
from statistics import median
from pathlib import Path
import sys


def read(file, native):
    times = defaultdict(list)
    host = defaultdict(list)
    transfers = {}
    with open(file) as records:
        for r in csv.DictReader(records):
            key = ((r['dimension'], r['limiter']) if native else
                   ('3' if r['variant'].startswith('3D') else '2', r['kernel']))
            key += (int(r['cells']),)
            t = float(r['gpu_us'])
            if not math.isfinite(t) or t <= 0:
                raise ValueError(file)
            times[key].append(t)
            if not native:
                host[key].append(float(r['cpu_us']))
                counters = tuple(r[name] for name in
                                 ['uploads', 'downloads', 'h2d_bytes', 'd2h_bytes', 'max_scaled_error'])
                if transfers.setdefault(key, counters) != counters:
                    raise ValueError((file, key))
    if len(times) != (15 if native else 30):
        raise ValueError(f"Incomplete run in {file}")
    if any(len(group) not in ((11,) if native else (5, 9)) for group in times.values()):
        raise ValueError(f"Missing samples in {file}")
    return times, host, transfers


out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['scope', 'dim', 'case', 'cells', 'pair', 'first', 'serial_us', 'warp_us',
              'ratio', 'serial_cpu_us', 'warp_cpu_us', 'uploads', 'downloads',
              'h2d_bytes', 'd2h_bytes', 'max_scaled_error'])
for scope in ['native', 'wall']:
    ratios = defaultdict(list)
    pairs = len(list(Path().glob(f'{scope}.*.serial.csv')))
    if not pairs or pairs % 2:
        raise ValueError("Require complete forward and reverse passes")
    for i in range(1, pairs + 1):
        a, ca, ta = read(f'{scope}.{i}.serial.csv', scope == 'native')
        b, cb, tb = read(f'{scope}.{i}.warp.csv', scope == 'native')
        if ta != tb or a.keys() != b.keys():
            raise ValueError("Changed case, error or transfer counts")
        for k in sorted(a):
            x, y = median(a[k]), median(b[k])
            r = x / y
            ratios[k].append(r)
            cpu = [median(ca[k]), median(cb[k])] if ca else ['', '']
            out.writerow([scope, *k, i, 'serial' if i % 2 else 'warp', x, y,
                          round(r, 7), *cpu, *ta.get(k, [''] * 5)])
    for dim in ['2', '3']:
        values = [median(r) for k, r in ratios.items() if k[0] == dim]
        print(scope, dim + 'D', 'median', round(median(values), 5),
              'wins', sum(v > 1 for v in values), '/', len(values),
              'worst', round(min(values), 5), file=sys.stderr)
