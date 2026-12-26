#!/usr/bin/env python3
"""Run from an empty output directory on one pinned CPU. Usage in README.md."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import resource
import subprocess
import time

parser = argparse.ArgumentParser()
parser.add_argument('binary', type=Path)
parser.add_argument('--repeats', type=int, default=3)
parser.add_argument('--sizes', default='2:16,2:24,2:32,3:8,3:10,3:12')
args = parser.parse_args()
sizes = [tuple(map(int, x.split(':'))) for x in args.sizes.split(',')]
exe = str(args.binary.resolve(strict=True))
cpu = os.sched_getaffinity(0)
assert len(cpu) == 1, 'Use taskset -c with one CPU'
os.environ.update(APEX_DISABLE='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                  MKL_NUM_THREADS='1', HPX_NUM_THREADS='1')
keys = ('problem dimensions width order final_time solver cleaning layout patches cells '
        'finest_level layout_changes coarse_fine_faces stepping steps fine_steps cell_updates '
        'mass energy min_rho min_p divB_modal_max Bn_jump_max wave_l1 rho_l1').split()
meshes, solutions = {}, {}
core = next(iter(cpu))
sibling_list = Path(f'/sys/devices/system/cpu/cpu{core}/topology/thread_siblings_list')
siblings = set()
for piece in sibling_list.read_text().strip().split(','):
    ends = piece.split('-')
    siblings.update(range(int(ends[0]), int(ends[-1])+1))
sibling_labels = {f'cpu{i}' for i in siblings - cpu}

def sibling_ticks():
    busy, total = 0, 0
    with open('/proc/stat') as stats:
        for line in stats:
            if not line.startswith('cpu'):
                break
            tokens = line.split()
            if tokens[0] in sibling_labels:
                counts = list(map(int, tokens[1:9]))
                busy += sum(counts) - counts[3] - counts[4]
                total += sum(counts)
    return busy, total

def execute(dim, n, sub, rep, position):
    name = 'alfven_wave' if dim == 2 else 'alfven_wave_3d'
    label = f'{dim}d-{n}-r{rep}-{"sub" if sub else "sync"}'
    cmd = [exe, '--hpx:threads=1', '--hpx:use-process-mask', '--output.enabled=false',
           '--run.problem='+name, '--grid.cellsPerAxis='+str(n), '--amr.levels=1',
           '--amr.layout=patch', '--amr.regridInterval=0', '--amr.subcycle='+str(sub).lower()]
    if rep == 0:
        cmd += ['--run.finalTime=0.01']
    start = time.strftime('%Y-%m-%dT%H:%M:%S%z')
    busy0, total0 = sibling_ticks()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    tic = time.perf_counter_ns()
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT) as proc:
        try:
            output = proc.communicate(timeout=.25)[0]
        except subprocess.TimeoutExpired:
            for tid in Path(f'/proc/{proc.pid}/task').iterdir():
                try:
                    assert os.sched_getaffinity(int(tid.name)) == cpu
                except ProcessLookupError:
                    pass
            output = proc.communicate()[0]
    seconds = (time.perf_counter_ns() - tic) * 1.e-9
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    busy1, total1 = sibling_ticks()
    sibling_pct = 100 * (busy1 - busy0) / max(1, total1 - total0)
    cpu_s = after.ru_utime - before.ru_utime + after.ru_stime - before.ru_stime
    Path(label+'.log').write_bytes(output)
    if proc.returncode:
        raise RuntimeError(output.decode(errors='replace'))
    fields = dict(re.findall(r'(\w+)=([^\s]+)', output.decode()))
    row = {k: fields[k] for k in keys}
    assert row['problem'] == name and int(row['width']) == n and int(row['dimensions']) == dim
    assert (row['order'], row['solver'], row['cleaning']) == ('3', 'hlld', 'ct')
    assert row['layout'] == 'patch' and row['finest_level'] == '1' and row['layout_changes'] == '1'
    assert int(row['coarse_fine_faces']) > 0
    assert row['stepping'] == ('subcycle' if sub else 'synchronized')
    assert int(row['fine_steps']) == (1 + sub)*int(row['steps'])
    assert abs(float(row['final_time']) - (.01 if rep == 0 else 1/math.sqrt(dim))) < 1e-11
    assert abs(float(row['mass'])-1.) < 1e-10 and abs(float(row['energy'])-.66) < 1e-10
    assert 0 <= float(row['divB_modal_max']) < 1e-11 and 0 <= float(row['Bn_jump_max']) < 1e-11
    assert float(row['min_p']) > 0 and float(row['min_rho']) > 0
    assert 0 <= float(row['wave_l1']) < .01 and 0 <= float(row['rho_l1']) < .02
    mesh = tuple(row[k] for k in ('patches', 'cells', 'coarse_fine_faces'))
    assert mesh == meshes.setdefault((dim, n), mesh)
    if rep:
        assert row == solutions.setdefault((dim, n, sub), row.copy())
    row.update(start=start, repeat=rep, position=position, wall_s=f'{seconds:.9f}', cpu_s=f'{cpu_s:.6f}',
               sibling_busy_pct=f'{sibling_pct:.3f}', cpu=core)
    print(start, label, f'{seconds:.3f} wall {cpu_s:.3f} cpu {sibling_pct:.2f}% sibling', *mesh, row['fine_steps'],
          row['cell_updates'], row['wave_l1'], flush=True)
    return row

with open('runs.csv', 'x', newline='') as file:
    writer = csv.DictWriter(file, ['start', 'repeat', 'position', 'wall_s', 'cpu_s', 'cpu',
                                   'sibling_busy_pct'] + keys)
    writer.writeheader()
    for d in sorted({d for d, _ in sizes}):
        for mode in [False, True]:
            execute(d, min(n for dim, n in sizes if dim == d), mode, 0, 0)
    for rep in range(1, args.repeats + 1):
        for i, (d, n) in enumerate(sizes):
            first = bool((i + rep - 1) % 2)
            for j, mode in enumerate([first, not first], 1):
                writer.writerow(execute(d, n, mode, rep, j))
                file.flush()
