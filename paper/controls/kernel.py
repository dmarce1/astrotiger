import numpy as np
import scipy.fft as ft
import math,functools
@functools.lru_cache(4)
def kernel(n,order):
    def heat(u):
        M=max(2*n+10,math.ceil(20*u)+30)
        t=np.sin(.5*np.pi*(np.arange(M+1)/M))**2
        sym=t*4*(1+t/3) if order==4 else t*4*(1+t*(1/3+t*(8/45+t*(4/35))))
        return ft.dct(np.exp(-u*u*sym),type=1)[:n+1]/(2*M)
    nodes,weights=np.polynomial.legendre.leggauss(18)
    A=np.zeros((n+1,)*3)
    def add(u,weight):
        k=heat(u)
        A[:]+=weight*k[:,None,None]*k[None,:,None]*k[None,None,:]
    for v,w in zip(.5*(nodes+1),weights):
        add(v,w*v)
        for power in range(round(math.log2(n))):
            a=2**power
            u=a*(1+v)
            add(u,w*a*u)
        add(n/v,w*n*n/v**3)
    return -(3/n)**2*ft.dctn(A,type=1)
def iso(source,abc,order):
    m=source.shape[0]
    n=2*m
    q=np.pad(source,[(0,m)]*3)
    flags=[max(0,a)%2 for a in abc]
    for i,j in enumerate(flags):
        q=(ft.dst if j else ft.dct)(q,type=2,axis=i,overwrite_x=True)
    q*=kernel(n,order)[tuple(slice(j,j+n) for j in flags)]
    for i,j in enumerate(flags):
        q=(ft.idst if j else ft.idct)(q,type=2,axis=i,overwrite_x=True)
    return q[:m,:m,:m].copy()
