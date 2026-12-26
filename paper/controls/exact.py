import numpy as np
from math import factorial as fact, comb
from itertools import product
from scipy.sparse import csr_matrix
from numpy.polynomial import Polynomial as Poly
from functools import lru_cache
def exact(m):
    h=3/(2*m)
    lgl=np.array([-1.,-1/np.sqrt(5.),1/np.sqrt(5.),1.])
    x=((2*np.arange(m//2)[:,None]+1+lgl)*h).ravel()
    b=np.floor(x/h-.5).astype(int)
    t=x/h-.5-b
    v=(np.arange(-1,m+1)+.5)*h
    px=np.meshgrid(v,v,v,indexing='ij',sparse=True)
    sq=sum(p*p for p in px)
    poly=Poly([-.1,1/6,-1/5,1/7,-1/18,1/110])
    def coef(k):
        return poly(1.)*np.prod(-.5-np.arange(k))
    def f(z,k):
        return np.where(z<=1.,poly.deriv(k)(z),coef(k)*np.maximum(z,1.)**(-.5-k))
    ref=-2*x[None,None,:]*f(sum(p*p for p in np.meshgrid(x,x,x,indexing='ij',sparse=True)),1)
    @lru_cache(None)
    def fk(k):return f(sq,k)
    def potential_deriv(a):
        s=0.
        for counts in product(*(range(n//2+1) for n in a)):
            term=fk(sum(a)-sum(counts))
            for p,k,l in zip(px,a,counts):
                term=term*((2*p)**(k-2*l)*(fact(k)/(fact(k-2*l)*fact(l))))
            s=s+term
        return s
    for d in [2,3]:
        def matrix(j,k):
            H=Poly([0.,1.])**j/fact(j)*Poly([1.,-1.])**(d+1)*Poly([comb(d+i,i) for i in range(d-j+1)])
            deriv=H.deriv(k)
            B=np.zeros((len(x),len(v)))
            B[np.arange(len(x)),b+1]=deriv(t)
            B[np.arange(len(x)),b+2]=(-1)**(k+j)*deriv(1-t)
            return csr_matrix(B*h**(j-k))
        B=[[matrix(j,k) for j in range(d+1)] for k in range(2)]
        pred=np.zeros_like(ref)
        for abc in product(range(d+1),repeat=3):
            y=potential_deriv(abc)
            for k,j in enumerate(abc):
                q=B[int(k==2)][j]
                y=(q@y.reshape(y.shape[0],-1)).reshape(q.shape[0],*y.shape[1:]).transpose(1,2,0)
            pred-=y
        err=(pred-ref)*1e6
        np.save(f'plain{m}_{d}.npy',pred-ref)
        i=np.unravel_index(abs(err).argmax(),err.shape)
        print(m,d,'max plain exact Hermite x1e6',err[i],x[list(i)])
for m in (8,16,32):exact(m)
