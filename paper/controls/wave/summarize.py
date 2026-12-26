#!/usr/bin/env python3
"""Read the validated individual runs and write per-mesh comparisons."""
import csv
from collections import defaultdict
from statistics import median
import sys

pairs = defaultdict(dict)
with open('runs.csv', newline='') as file:
    for r in csv.DictReader(file):
        key = int(r['dimensions']), int(r['width']), int(r['repeat'])
        assert r['stepping'] not in pairs[key]
        pairs[key][r['stepping']] = r

groups = defaultdict(list)
for (d, n, trial), modes in sorted(pairs.items()):
    a, b = modes['synchronized'], modes['subcycle']
    assert a['position'] != b['position']
    for k in ('problem','final_time','cells','patches','layout','coarse_fine_faces','order','solver','cleaning'):
        assert a[k] == b[k]
    covered, remainder = divmod(int(a['cells']) - n**d, 2**d - 1)
    assert remainder == 0 and 0 < covered < n**d
    coarse, fine = n**d - covered, covered * 2**d
    for r in (a, b):
        assert int(r['cell_updates']) == coarse*int(r['steps']) + fine*int(r['fine_steps'])
    groups[d, n].append((a, b, coarse, fine))

results = []
for (d, n), runs in groups.items():
    assert len(runs) == (int(sys.argv[1]) if len(sys.argv) > 1 else 3)
    a, b, coarse, fine = runs[0]
    sync = [float(x[0]['wall_s']) for x in runs]
    sub = [float(x[1]['wall_s']) for x in runs]
    same_trial = [s/t for s, t in zip(sync, sub)]
    utilization = [float(x[i]['cpu_s'])/float(x[i]['wall_s']) for x in runs for i in (0,1)]
    time_ratio = median(sub) / median(sync)
    updates_ratio = int(b['cell_updates'])/int(a['cell_updates'])
    result = dict(dimension=d, base_width=n, pairs=len(runs), cells=a['cells'],
                  coarse_cells=coarse, fine_cells=fine, fine_leaf_pct=100*fine/(coarse+fine),
                  refined_volume_pct=100*(1-coarse/n**d), coarse_fine_faces=a['coarse_fine_faces'],
                  sync_median_s=median(sync), sub_median_s=median(sub),
                  sync_min_s=min(sync), sync_max_s=max(sync), sub_min_s=min(sub), sub_max_s=max(sub),
                  sub_time_change_pct=100*(time_ratio-1), speedup=1/time_ratio,
                  paired_speedup_min=min(same_trial), paired_speedup_max=max(same_trial),
                  sync_cycles=a['steps'], sub_cycles=b['steps'],
                  sync_fine_steps=a['fine_steps'], sub_fine_steps=b['fine_steps'],
                  sync_updates=a['cell_updates'], sub_updates=b['cell_updates'],
                  update_reduction_pct=100*(1-updates_ratio), min_cpu_fraction=min(utilization),
                  sync_wave_l1=a['wave_l1'], sub_wave_l1=b['wave_l1'],
                  sync_rho_l1=a['rho_l1'], sub_rho_l1=b['rho_l1'],
                  max_divB=max(float(x[i]['divB_modal_max']) for x in runs for i in (0,1)),
                  max_Bn_jump=max(float(x[i]['Bn_jump_max']) for x in runs for i in (0,1)))
    print(f'{n}^{d} {median(sync):.4f} -> {median(sub):.4f} s, '
          f'{100*(time_ratio-1):+.2f}%, speedup {1/time_ratio:.4f}x '
          f'(pairs {min(same_trial):.4f} to {max(same_trial):.4f}), '
          f'{100*(1-updates_ratio):.2f}% fewer updates, '
          f'{100*fine/(coarse+fine):.2f}% fine leaves')
    results.append(result)

with open('summary.csv', 'w', newline='') as file:
    writer = csv.DictWriter(file, results[0].keys())
    writer.writeheader()
    for result in results:
        writer.writerow({k: format(v, '.10g') if isinstance(v, float) else v for k,v in result.items()})
print('Min CPU fraction', min(x['min_cpu_fraction'] for x in results))
print('Max divergence', max(x['max_divB'] for x in results))
print('Max normal jump', max(x['max_Bn_jump'] for x in results))
