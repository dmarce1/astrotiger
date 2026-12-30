import statistics as st
import subprocess
import sys

def run(label):
    raw = subprocess.check_output([sys.argv[1] + "/" + label], text=True)
    return {name: (float(t), check) for name,t,check in map(str.split, raw.splitlines())}

samples = {}
expected = {}
for i in range(-1, 12):
    pair = {}
    for label in (("before","after") if i%2 == 0 else ("after","before")):
        pair[label] = run(label)
        check = {name: v[1] for name,v in pair[label].items()}
        if expected and expected != check:
            raise RuntimeError((expected, check))
        expected = check
    if i >= 0:
        for name in expected:
            a,b = (pair[label][name][0] for label in ("before","after"))
            samples.setdefault(name, []).append((a,b))
            print(i, name, a, b, expected[name])
for name, rows in samples.items():
    x,y = map(st.median, zip(*rows))
    ratios = [100*(b/a-1) for a,b in rows]
    print(name, x,y, 100*(y/x-1), st.median(ratios), sum(b<a for a,b in rows), st.quantiles(ratios,n=4))
