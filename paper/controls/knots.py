"""Resolve the paired term by the derivative order of the returned z knot.
All quantities are at the tuned M=32 positive z force peak, up to symmetry.
"""
import numpy as np
import csv
from math import factorial, comb
from itertools import product
from numpy.polynomial import Polynomial as Poly
from subprocess import check_output

m=32
h=3/(2*m)
raw=check_output(['./axes',str(m),'tables']).splitlines()
lgl,w=np.loadtxt(raw[:4]).T
tb=np.loadtxt(raw[4:])
peak=(1,2,42)
t=.5+lgl[1:3]
origin=np.array([0.,0.,20.])
x=(origin+.5+t[[0,1,1]])*h
poly=Poly([-.1,1/6,-1/5,1/7,-1/18,1/110])

def basis(d,r,end,t,k):
    if t>.5:return (-1)**(r+k)*basis(d,r,1-end,1-t,k)
    H=Poly([0.,1.])**r/factorial(r)*Poly([1.,-1.])**(d+1)*Poly([comb(d+i,i) for i in range(d-r+1)])
    return (-1)**(end*(r+k))*H.deriv(k)(1-t if end else t)

def filter_rows(d):
    # The production rows for each solved channel contain at most two
    # ordinary Hermite basis orders, at the left and right knots.
    R=np.zeros((d+1,d+1,16))
    B=np.zeros((d+1,4,16))
    for j in range(d+1):
        V=np.zeros((2,4,16))
        for _,_,_,q,k,v,s in tb[(tb[:,0]==d)&(tb[:,1]==j)&(tb[:,2]==0)]:
            q,k=int(q),int(k)
            B[j,q,k+7]=v
            V[:,q,k+7]=v,s*h
        orders=list(product(range(j,-1,-2),range(7)))
        # Use both faces and the interior nodes. Each unknown return
        # filter is even about its own knot and has radius six.
        L=np.zeros((2,4,16,len(orders)))
        for q,left in enumerate((-1,0,0,1)):
            for k in (0,1):
                for end in (0,1):
                    offsets=abs(np.arange(-7,9)-left-end)
                    for i,(r,reach) in enumerate(orders):
                        L[k,q,offsets==reach,i]+=basis(d,r,end,.5+lgl[q]-left,k)
        L=L.reshape(-1,len(orders))
        coeffs,_,rank,_=np.linalg.lstsq(L,V.ravel(),rcond=None)
        assert rank==len(orders)
        print('fit',j,'condition',np.linalg.cond(L),'residual',max(abs(L@coeffs-V.ravel())))
        assert max(abs(L@coeffs-V.ravel()))<2.e-13
        for (r,reach),s in zip(orders,coeffs):
            R[r,j,7-reach]=R[r,j,7+reach]=s
    # Compose each derivative's return filter with the averaged source.
    # The origin of the depositing element is the center index minus
    # the column index. The two phases include all integer origins.
    A=np.zeros((d+1,32,4))
    for r in range(d+1):
        for j in range(d+1):
            for q in range(4):
                A[r,:31,q]+=np.convolve(R[r,j],B[j,q,::-1])*(w[q]/2)
    return A

def du(u,j):
    return np.where(u<=1,poly.deriv(j)(u),poly(1.)*np.prod(-.5-np.arange(j))*np.maximum(u,1.)**(-.5-j))

def exact_knots(d):
    """Analytic potential and all dimensionless derivatives h^j at the two bracketing knots."""
    coords=np.meshgrid(*[(v+np.array([.5,1.5]))*h for v in origin],indexing='ij',sparse=True)
    u=sum(a*a for a in coords)
    A=np.zeros(((d+1)*2,)*3)
    for powers in product(range(d+1),repeat=3):
        value=0
        for reductions in product(*(range(n//2+1) for n in powers)):
            term=du(u,sum(powers)-sum(reductions))
            for pos,n,l in zip(coords,powers,reductions):
                term=term*((2*pos)**(n-2*l)*(factorial(n)/(factorial(n-2*l)*factorial(l))))
            value=value+term
        A[tuple(slice(2*n,2*n+2) for n in powers)]=value*h**sum(powers)
    return A

def compare(d):
    A=filter_rows(d)
    # element origin relative to the left knot's center index
    delta=(np.arange(-15,17)[:,None]+1+lgl).ravel()
    axes=[(a+delta)*h for a in origin]
    H=np.array([[basis(d,r,e,z,k) for r in range(d+1) for e in (0,1)] for z,k in zip(t[[0,1,1]],(0,0,1))])
    K=np.stack([np.roll(row,e,axis=0).ravel() for row in A for e in (0,1)])
    # Restrict to the nonzero rows before forming any tensor products.
    keep=np.any(K!=0,axis=0)
    K=K[:,keep]
    u=sum(a*a for a in np.meshgrid(*(a[keep] for a in axes),indexing='ij',sparse=True))
    potential=du(u,0)
    exact=exact_knots(d)
    dx=H[0]@K
    dy=H[1]@K
    vals=K@(dy@(dx@potential.reshape(len(dx),-1)).reshape(len(dy),-1))
    goal=np.einsum('a,b,abc->c',H[0],H[1],exact)
    error=vals-goal
    force=-H[2]/h
    zterms=(force*error).reshape(-1,2)
    before=np.load('budget32_%d.npz'%d)
    np.testing.assert_allclose(x,before['X'][list(peak)],atol=1e-15)
    truth=before['paired'][peak]
    print('d',d,'x',x,'paired at peak',truth,'recovered',sum(force*error),'defect',sum(force*error)-truth)
    print('weights',-H[2], 'defects',error)
    print('force contribution in micro units',zterms*1e6,'by row',np.sum(zterms,axis=1)*1e6)
    assert abs(force@error-truth)<2e-13
    assert abs(force@goal+2*x[2]*du(x@x,1)-before['plain'][peak])<2e-13
    return force, error

with open('knots.csv','w',newline='') as out:
    writer=csv.writer(out, lineterminator="\n")
    writer.writerow(('degree','z_derivative','knot','force_weight','effective_knot_error','force_error'))
    for degree in (2,3):
        force,error=compare(degree)
        for i,(f,e) in enumerate(zip(force,error)):
            writer.writerow((degree,i//2,'right' if i%2 else 'left',f,e,f*e))
