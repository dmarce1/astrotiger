"""Time complete standalone processes on assigned physical cores, one job per core."""
import argparse
import csv
from fractions import Fraction
import hashlib
import math
import multiprocessing as mp
import os
from pathlib import Path
import re
import resource
import subprocess
import time

parser = argparse.ArgumentParser()
parser.add_argument('--fraction', default='0.25')
parser.add_argument('--repeats',type=int,default=3)
parser.add_argument('--out',default='timed')
parser.add_argument('--include-failures',action='store_true')
args = parser.parse_args()
exe = Path('wave').resolve(strict=True)
out = Path(args.out)
out.mkdir(exist_ok=True)
spec = out/'conditions.txt'
identity = f'Executable SHA256 {hashlib.sha256(exe.read_bytes()).hexdigest()}\nPeriod fraction {args.fraction}\n'
if spec.exists():
    assert spec.read_text()==identity
else:
    spec.write_text(identity)
cores = sorted(os.sched_getaffinity(0))
fields = ('n depth sub solver patches cells mixed l0 l1 l2 l3 '
          'time cycles fine_steps updates wave density divergence jump '
          'mass energy drift min_rho min_p p_level advance_s status').split()
header = ('repeat order cpu start wall_s cpu_s sibling_percent initial_div initial_jump '
          'layout_hash').split()+fields
def load_ticks(core):
    ticks = Path(f'/sys/devices/system/cpu/cpu{core}/topology/thread_siblings_list')
    labels = set()
    for group in ticks.read_text().strip().split(','):
        ends = group.split('-')
        labels.update(f'cpu{i}' for i in range(int(ends[0]),int(ends[-1])+1) if i != core)
    busy = total = other_busy = other_total = 0
    with open('/proc/stat') as f:
        for line in f:
            if not line.startswith('cpu'): break
            items = line.split()
            if items[0] in labels or items[0] == 'cpu':
                values = [int(v) for v in items[1:9]]
                active = sum(values)-values[3]-values[4]
                if items[0]=='cpu':
                    other_total += sum(values)
                    other_busy += active
                else:
                    total += sum(values)
                    busy += active
    return busy,total,other_busy,other_total

def cpu_s():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime+usage.ru_stime

def validate(text,n,depth,sub,fraction):
    lines = text.splitlines()
    boxes = [line for line in lines if line.startswith('patch ')]
    raw = [list(map(int,line.split()[1:])) for line in boxes]
    assert len(boxes)==6*depth+1
    counts = [0]*4
    spans = []
    for level,*coords in raw:
        lo,hi = coords[:3],coords[3:]
        assert 0 <= level <= depth and all(0 <= a < b <= n<<level for a,b in zip(lo,hi))
        counts[level] += math.prod(b-a for a,b in zip(lo,hi))
        spans.append([(a<<(depth-level),b<<(depth-level)) for a,b in zip(lo,hi)])
    for i,a in enumerate(spans):
        for b in spans[:i]:
            assert any(y<=p or q<=x for (x,y),(p,q) in zip(a,b))
    for level in range(depth+1):
        covered = sum(Fraction(counts[j],(n<<j)**3) for j in range(level,depth+1))
        assert covered==Fraction(1,8**level)
    def parse(s):
        return dict(re.findall(r'(\w+)=([^\s]+)',s))
    initial = parse(next(line for line in lines if line.startswith('status=initial ')))
    final = parse(text)
    completed=final['status']=='complete'
    if not completed:
        assert args.include_failures and final['status']=='failed'
        assert 'failure No admissible patch MHD timestep' in text
        final['advance_s']=''
    assert int(final['n'])==n and int(final['depth'])==depth and int(final['sub'])==sub
    assert final['solver']=='hlld' and int(final['mixed'])==6*depth*n*n
    assert int(final['cells'])==sum(counts) and int(final['patches'])==len(boxes)
    assert [int(final[f'l{l}']) for l in range(4)]==counts
    stop = float(fraction)/math.sqrt(3)
    if completed:
        assert abs(float(final['time'])-stop)<1e-14
    else:
        assert 0<float(final['time'])<stop
    cycles = int(final['cycles'])
    assert int(final['fine_steps'])==cycles*(2**depth if sub else 1)
    assert int(final['updates'])==cycles*sum(c*(2**l if sub else 1) for l,c in enumerate(counts))
    for row in (initial,final):
        for name in ('divergence','jump','drift'): assert 0<=float(row[name])<2.e-12
        assert abs(float(row['energy'])-.66)<1e-10 and abs(float(row['mass'])-1)<1e-10
        assert min(float(row['min_p']),float(row['min_rho']))>0
    for key in ('wave','density'):
        value=float(final[key])
        assert math.isfinite(value) and value>0
        if not args.include_failures: assert value<.01
    return [initial['divergence'],initial['jump'],hashlib.sha256('\n'.join(boxes).encode()).hexdigest()]+[final[k] for k in fields]

def run(job):
    cpu,cases = job
    os.sched_setaffinity(0,{cpu})
    assert os.sched_getaffinity(0)=={cpu}
    for sub in (0,1):
        cmd=[str(exe),'8','3',str(sub),'0.003']
        text=subprocess.check_output(cmd,text=True)
        validate(text,8,3,sub,'0.003')
    for n,depth,rep in cases:
        file = out/f'n{n}-l{depth}-r{rep}.csv'
        if file.exists(): continue
        records=[]
        first=(n//2+depth+rep)%2
        for pos,sub in enumerate((first,1-first),1):
            cmd = [str(exe),str(n),str(depth),str(sub),args.fraction]
            tag=f'n{n}-l{depth}-r{rep}-s{sub}'
            start = time.strftime('%Y-%m-%dT%H:%M:%S%z')
            print(start,'start',cpu,tag,flush=True)
            b0,t0,h0,a0=load_ticks(cpu)
            c0=cpu_s()
            tic=time.monotonic_ns()
            with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT) as p:
                try:
                    raw=p.communicate(timeout=.25)[0]
                except subprocess.TimeoutExpired:
                    assert os.sched_getaffinity(p.pid)=={cpu}
                    raw=p.communicate()[0]
            wall=(time.monotonic_ns()-tic)*1e-9
            used=cpu_s()-c0
            b,t,h,a=load_ticks(cpu)
            sibling=100*(b-b0)/max(1,t-t0)
            host=100*(h-h0)/max(1,a-a0)
            (out/(tag+'.log')).write_bytes(raw)
            if p.returncode and not (p.returncode==2 and args.include_failures):
                raise RuntimeError(raw.decode())
            row = validate(raw.decode(),n,depth,sub,args.fraction)
            assert row[-1]==('complete' if not p.returncode else 'failed')
            records.append([rep,pos,cpu,start,f'{wall:.9f}',f'{used:.6f}',f'{sibling:.3f}']+row+[f'{host:.3f}'])
            print(time.strftime('%T'),cpu,tag,row[-1],f'{wall:.4f}s CPU {used:.3f}s sibling {sibling:.1f}%',flush=True)
        assert records[0][7:10]==records[1][7:10]
        with file.with_suffix('.tmp').open('w') as f:
            w=csv.writer(f)
            w.writerow(header+['host_busy_percent'])
            w.writerows(records)
        file.with_suffix('.tmp').replace(file)

if __name__=='__main__':
    work = {cpu:[] for cpu in cores}
    load = {cpu:0 for cpu in cores}
    sizes = sorted([(n,l) for n in [8,10,12] for l in [2,3]],
                   key=lambda pair:pair[0]**4 * (2.45 if pair[1]==3 else 1),reverse=True)
    for n,l in sizes:
        for rep in range(1,args.repeats+1):
            if (out/f'n{n}-l{l}-r{rep}.csv').exists(): continue
            cpu=min(load,key=load.get)
            work[cpu].append((n,l,rep))
            load[cpu]+=n**4*(2.45 if l==3 else 1)
    for offset,cpu in enumerate(cores):
        seq=work[cpu]
        if seq:
            shift=2*offset%len(seq)
            work[cpu]=seq[shift:]+seq[:shift]
    print('Distribution',work,flush=True)
    jobs = [mp.Process(target=run,args=((cpu,cases),)) for cpu,cases in work.items() if cases]
    for p in jobs: p.start()
    for p in jobs: p.join()
    assert all(p.exitcode==0 for p in jobs)
    print('All pairs complete',flush=True)

