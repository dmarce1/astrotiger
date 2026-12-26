"""A telescoping error attribution for the two-phase Hermite James transfer."""
from itertools import combinations_with_replacement,permutations
from subprocess import check_output
import numpy as np
from scipy.sparse import csr_matrix
from kernel import iso

def contract(a,b,c,x):
    for r in (a,b,c):
        x=(r @ x.reshape(x.shape[0],-1)).reshape(r.shape[0],*x.shape[1:]).transpose(1,2,0)
    return x

def analytic(x):
    t=x*x
    r=t[:,None,None]+t[None,:,None]+t[None,None,:]
    q=np.minimum(1.,r)
    f=(1./3+q*(-4./5+q*(6./7+q*(-4./9+q/11))))/np.maximum(1.,r)**1.5
    return (1-q)**4,-r*f-(1-q)**5/10,f

def experiment(m):
    h=3/(2*m)
    # m counts DG elements per axis and gravity centers per positive half-axis.
    # Pad the source sufficiently for every virtual translation of the sphere.
    p=m if m>=32 else 2*m
    kmax=min(6,m//2)+2
    assert (p-kmax)*h>=1.
    # Extra centers for the unbounded gather on the actual measurement cube.
    R=max(p,m+kmax)
    raw=check_output(['./axes',str(m),'tables']).splitlines()
    lgl,w=np.loadtxt(raw[:4]).T
    tb=np.loadtxt(raw[4:])
    X=((2*np.arange(m//2)[:,None]+1+lgl)*h).ravel()
    ref=-analytic(X)[2]*X[None,None,:]
    # Half the extra DG cells are centered on the other origin.
    U=((np.arange(R+kmax+1)[:,None]+lgl)*h).ravel()
    U,inv=np.unique(np.abs(U),return_inverse=True)
    U=U.ravel()
    inv=inv.reshape(-1,4)
    rhob,phib,_=analytic(U)
    del _
    for d in (2,3):
        B=[]; L=[]; D=[]; T=[]
        for j in range(d+1):
            rows=tb[(tb[:,0]==d)&(tb[:,1]==j)]
            sign=(-1)**j
            b=np.zeros((2,2*m,m))
            l=np.zeros((2,2*m,R))
            dep=np.zeros((R,len(U)))
            actual=np.zeros_like(dep)
            for _,_,ie,iq,offset,v,s in rows:
                e,q,k=map(int,(ie,iq,offset))
                if e>=m//2:continue
                b[:,4*e+q,max(k,-1-k)]+=np.array([v,s])*(sign if k<0 else 1.)
                # e=0 is in the interior and uses the actual radius for this m.
                if e:continue
                for base in range(0,m,2):
                    i=base+k
                    l[:,2*base+q,max(i,-1-i)]+=np.array([v,s])*(sign if i<0 else 1.)
                for i in range(R):
                    origin=i-k
                    vindex=inv[abs(origin+1),q if origin>=-1 else 3-q]
                    dep[i,vindex]+=w[q]*v/2
                    if origin%2==0:actual[i,vindex]+=w[q]*v
            B.append((csr_matrix(b[0]),csr_matrix(-b[1])))
            L.append((csr_matrix(l[0]),csr_matrix(-l[1])))
            D.append(csr_matrix(dep))
            T.append(csr_matrix(actual))
        def gather0(op):
            a,z=(sum(op[j][t]@D[j][:op[j][t].shape[1]] for j in range(d+1)) for t in (0,1))
            return contract(a,a,z,phib)
        inner=gather0(L)
        complete=gather0(B)
        # Padded convolution with unchanged spacing, no source cut at the box.
        mean=np.zeros_like(ref)
        aligned=np.zeros_like(ref)
        bynormal=np.zeros((4,*ref.shape))
        byhighest=np.zeros((4,*ref.shape))
        for abc in combinations_with_replacement(range(d+1),3):
            def solve(op):
                src=contract(*(op[j][:p] for j in abc),rhob)
                return (p/m)**2*iso(src,abc,4)[:m,:m,:m]
            ua=solve(T)
            um=solve(D)
            done=set()
            for perm in permutations(range(3)):
                a,b,c=tuple(abc[i] for i in perm)
                if (a,b,c) in done:continue
                done.add((a,b,c))
                mats=(B[a][0],B[b][0],B[c][1])
                ga=contract(*mats,ua.transpose(perm))
                gm=contract(*mats,um.transpose(perm))
                mean+=gm
                aligned+=ga
                bynormal[c]+=ga-gm
                byhighest[max(abc)]+=ga-gm
        base=np.load(f'axes_{m}_jet{d}.npz')
        control=np.load(f'axes_{m}_jet{d}_48.npz')
        g4,g8=control['terms']
        e0=base['terms'][0]
        plain=np.load(f'plain{m}_{d}.npy')
        parts=dict(plain=plain,paired=inner-ref-plain,gather_edge=complete-inner,
                   stencil=mean-complete,phase=aligned-mean,source_edge=g4-(aligned-ref),
                   solve=e0-g4)
        assert np.max(np.abs(sum(parts.values())-e0))<1.e-14
        assert np.max(np.abs(sum(bynormal)-parts['phase']))<2.e-14
        if m==32:assert np.max(np.abs(parts['source_edge']))<5.e-12
        Q=np.unravel_index(abs(e0).argmax(),ref.shape)
        print('M',m,'jet',d,'peak',Q,X[list(Q)],'all in 1e-6')
        for name,t in dict(**parts,roundtrip=complete-ref,phase_mean=mean-ref,full=e0,eighth=g8).items():
            print(f'{name:13} {t[Q]*1e6:13.7f} {np.max(abs(t))*1e6:13.7f} {np.sqrt(np.mean(t*t))*1e6:13.7f}')
        print('normal',bynormal[(slice(None),)+Q]*1e6,'highest',byhighest[(slice(None),)+Q]*1e6)
        np.savez(f'budget{m}_{d}.npz',X=X,full=e0,eighth=g8,phase_mean=mean-ref,normal=bynormal,highest=byhighest,**parts)

if __name__=='__main__':
    for m in (8,16,32):experiment(m)
