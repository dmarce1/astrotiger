#!/usr/bin/env python3
"""Plot median end-to-end times with the observed range in each mode."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

with open('summary.csv', newline='') as f:
    data = list(csv.DictReader(f))

ink, light = '#182f44', '#46627a'
colors = ('#3266a0', '#138670')
fig, panels = plt.subplots(1, 2, figsize=(11, 5.5))
fig.subplots_adjust(left=.075, right=.97, bottom=.19, top=.715, wspace=.26)
fig.text(.03, .91, 'Alfvén wave   /   Wall time for one period', color=ink, fontsize=19, weight='bold')
fig.text(.03, .85, 'Fixed patch AMR with one refined level  ·  HLLD and constrained transport  ·  One HPX worker',
         color=light, fontsize=11)
fig.legend([Patch(facecolor=c) for c in colors], ['Synchronized', 'Subcycled'],
           loc='upper left', bbox_to_anchor=(.02, .835), ncol=2, frameon=False, fontsize=11, labelcolor=ink)
for axis, d in zip(panels, ('2','3')):
    rows = [r for r in data if r['dimension'] == d]
    axis.set_title(f'{d}D', fontsize=14, color=ink, weight='bold', loc='left', pad=10)
    axis.set_ylabel('Elapsed seconds', color=light)
    axis.set_xlabel('Base grid', color=light, labelpad=7)
    axis.spines[['top', 'right', 'left']].set_visible(False)
    axis.spines['bottom'].set_color('#bac9d2')
    axis.tick_params(axis='both', length=0, pad=6, colors=ink, labelsize=11)
    axis.grid(axis='y', color='#e1eaf0', lw=.9)
    axis.set_axisbelow(True)
    axis.set_xticks(range(len(rows)), [r['base_width'] + ('²' if d == '2' else '³') for r in rows])
    limit = max(float(r[k + '_max_s']) for r in rows for k in ['sync', 'sub'])
    axis.set_ylim(0, 1.19*limit)
    for j, k in enumerate(['sync','sub']):
        x = [i + (j-.5)*.4 for i in range(len(rows))]
        y = [float(r[k+'_median_s']) for r in rows]
        lo = [m-float(r[k+'_min_s']) for m,r in zip(y,rows)]
        hi = [float(r[k+'_max_s'])-m for m,r in zip(y,rows)]
        axis.bar(x, y, width=.36, color=colors[j])
        axis.errorbar(x, y, yerr=[lo,hi], fmt='none', ecolor=ink, capsize=4, lw=1.2)
        for xi, yi, top in zip(x, y, hi):
            axis.text(xi, yi+top+.028*limit, f'{yi:.2f}', color=ink, ha='center', va='bottom', fontsize=10)
fig.text(.03, .035, 'Bars show median wall time. Whiskers span all three runs. The panels use separate time scales.',
         fontsize=10, color=light)
fig.savefig('elapsed.png', dpi=160)
