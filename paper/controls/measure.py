"""Actual James and two infinite-lattice inverses with identical two-phase projection."""
import csv
import itertools
import subprocess
import numpy as np
from scipy.sparse import csr_matrix
from decompose import contract, analytic
from kernel import iso


def measure(m):
    h = 3 / (2*m)
    rows = subprocess.check_output(['./axes', str(m), 'tables']).splitlines()
    lgl, w = np.loadtxt(rows[:4]).T
    tb = np.loadtxt(rows[4:])
    x = ((2*np.arange(m//2)[:,None] + 1 + lgl)*h).ravel()
    rho, _, f = analytic(x)
    ref = -f*x[None,None,:]
    with open("control.csv") as source:
        controls = [row for row in csv.DictReader(source) if row["projection"] == "new" and int(row["M"]) == m]
    mg = subprocess.Popen(['./axes', str(m)], stdin=subprocess.PIPE, stdout=subprocess.PIPE)

    def solve(src, idx):
        for k, j in enumerate(idx):
            src = np.concatenate([np.flip(src,k)*(-1)**j, src],axis=k)
        mg.stdin.write(np.ascontiguousarray(src).tobytes())
        mg.stdin.flush()
        out = np.frombuffer(mg.stdout.read(8*(m**3+1)),dtype=np.float64)
        return out[:-1].reshape(m,m,m), out[-1]

    for d in (2,3):
        axes = []
        for j in range(d+1):
            # Fold negative centers into the positive octant with known parity.
            b = np.zeros((2,2*m,m))
            for _,_,e,q,k,v,s in tb[(tb[:,0]==d)&(tb[:,1]==j)]:
                e,q,k = int(e),int(q),int(k)
                b[:,4*e+q,max(k,-1-k)] += np.array([v,s])*((-1)**j if k<0 else 1.)
            axes.append([csr_matrix(t) for t in (b[0].T*np.tile(w,m//2),b[0],-b[1])])
        total = np.zeros((3,*ref.shape))
        maxres = 0.
        for abc in itertools.combinations_with_replacement(range(d+1),3):
            src = contract(*(axes[j][0] for j in abc),rho)
            v, res = solve(src,abc)
            maxres = max(maxres,res)
            fields = (v,iso(src,abc,4),iso(src,abc,8))
            done = set()
            for perm in itertools.permutations(range(3)):
                key = tuple(abc[i] for i in perm)
                if key in done:
                    continue
                done.add(key)
                a,b,c = key
                for i, u in enumerate(fields):
                    total[i] += contract(axes[a][1],axes[b][1],axes[c][2],u.transpose(perm))
        total -= ref
        james, g4, g8 = total
        row = next(row for row in controls if row["method"] == f"jet{d}")
        check = (np.max(abs(james)), np.sqrt(np.mean(james*james)))
        truth = (float(row["max_force"]), float(row["rms_force"]))
        print(m, d, "max residual", maxres, "James minus lattice", np.max(abs(james-g4)),
              "peak and RMS differences from published", np.subtract(check,truth), flush=True)
        assert maxres < 2.e-12 and np.max(abs(james-g4)) < 5.e-12
        np.testing.assert_allclose(check, truth, rtol=1.e-7, atol=5.e-14)
        np.savez(f'axes_{m}_jet{d}.npz',terms=total[:1])
        np.savez(f'axes_{m}_jet{d}_48.npz',terms=total[1:])
    mg.stdin.close()
    assert mg.wait() == 0


if __name__ == '__main__':
    for m in (8,16,32):
        measure(m)
