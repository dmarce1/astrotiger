"""Signed budgets, independent controls and attribution of the MSE difference."""
import csv
import numpy as np

parts = ['plain', 'paired', 'gather_edge', 'stencil', 'phase', 'source_edge', 'solve']
with open("force.csv", "w", newline="") as norms, open("budget.csv", "w", newline="") as values:
    table = csv.writer(norms, lineterminator="\n")
    budget = csv.writer(values, lineterminator="\n")
    table.writerow(["DG_M", "degree", "quantity", "max_abs", "rms", "x_peak", "y_peak", "z_peak"])
    budget.writerow(["DG_M","x","y","z","term","degree_2","degree_3","delta","percent_local_gap","percent_MSE_change"])
    for m in (8,16,32):
        a,b = [np.load(f"budget{m}_{j}.npz") for j in (2,3)]
        x = a['X']
        for j, u in enumerate((a,b),2):
            for name in ["full","eighth","phase_mean"]+parts:
                t = u[name]
                q = np.unravel_index(abs(t).argmax(),t.shape)
                table.writerow([m,j,name,abs(t[q]),np.sqrt(np.mean(t*t)),*x[list(q)]])
        q = np.unravel_index(abs(b['full']).argmax(),b['full'].shape)
        s = b['full']+a['full']
        delta = b['full']-a['full']
        dsq = np.mean(s*delta)
        def write(name,v,w):
            pct = 100*np.mean(s*(w-v))/dsq
            budget.writerow([m,*x[list(q)],name,v[q],w[q],w[q]-v[q],
                             100*(w[q]-v[q])/delta[q],pct])
            return pct
        shares = {name:write(name,a[name],b[name]) for name in parts+['full']}
        assert abs(sum(shares[t] for t in parts)-100)<1.e-7
        for k in ("normal","highest"):
            sub = sum(write(f"phase_{k}_{i}",v,w) for i,(v,w) in enumerate(zip(a[k],b[k])))
            assert abs(sub-shares['phase'])<1.e-6
