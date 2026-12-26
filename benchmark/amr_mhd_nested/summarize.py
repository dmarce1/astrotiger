"""Reduce the six full-period pairs, compare only completed trajectories."""
import csv
from pathlib import Path
from math import isclose,sqrt

folder = Path('full')
rows = []
for p in sorted(folder.glob('n*-l*-r*.csv')):
    with p.open(newline='') as f:
        rows.extend(csv.DictReader(f))
assert len(rows)==12
rows.sort(key=lambda x:tuple(int(x[k]) for k in ('depth','n','sub')))
def dump(path,data):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(data)
dump(folder/'runs.csv',rows)
for key in ['sibling_percent','host_busy_percent','initial_div','initial_jump','divergence','jump','drift','min_p']:
    values=[float(r[key]) for r in rows]
    print(key,min(values),max(values))
print('minimum CPU fraction',min(float(r['cpu_s'])/float(r['wall_s']) for r in rows))
results=[]
for depth in [2,3]:
    for n in [8,10,12]:
        pair = [x for x in rows if (int(x['depth']),int(x['n']))==(depth,n)]
        a,b=pair
        assert [a['sub'],b['sub']]==['0','1'] and a['order']!=b['order']
        assert all(a[k]==b[k] for k in ['cpu','layout_hash','patches','cells','mixed','initial_div','initial_jump','solver'])
        r=dict(levels=depth,base=n,finest_width=n<<depth,leaves=int(a['cells']),subfaces=int(a['mixed']),cpu=a['cpu'])
        for label,e in zip(['sync','sub'],pair):
            assert e['status']=='complete' and isclose(float(e['time']),1/sqrt(3),abs_tol=1.e-14,rel_tol=0)
            assert float(e['wall_s'])>float(e['advance_s'])>0
            for k in ['wall_s','advance_s','wave','density','divergence','jump','drift','min_p']:
                r[label+'_'+k]=float(e[k])
            for k in ['cycles','fine_steps','updates']:
                r[label+'_'+k]=int(e[k])
        r['speedup']=r['sync_wall_s']/r['sub_wall_s']
        for k in ['wall_s','updates','wave','density']:
            r[k+'_change_pct']=100*(r['sub_'+k]/r['sync_'+k]-1)
        print('L%d n%d %.3f/%.3f %.3fx Δtime %+.2f%% Δupdates %+.2f%% wave %.8g/%.8g (%+.4f%%) density %.8g/%.8g (%+.4f%%) div %.4g/%.4g jump %.4g/%.4g'%(depth,n,
            r['sync_wall_s'],r['sub_wall_s'],r['speedup'],r['wall_s_change_pct'],r['updates_change_pct'],
            r['sync_wave'],r['sub_wave'],r['wave_change_pct'],r['sync_density'],r['sub_density'],r['density_change_pct'],
            r['sync_divergence'],r['sub_divergence'],r['sync_jump'],r['sub_jump']))
        results.append(r)
dump('comparison.csv',results)
