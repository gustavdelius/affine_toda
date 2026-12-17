"""Physical vector data for stage 92. No book or referee code is imported."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'first'))
from braid import Braid
from gamma_check import scalar, coeff, P
from scattering import kron, I
import numpy as np
import mpmath as mp
from scipy import sparse as sp
from numpy.linalg import norm,svd
from functools import cache
from itertools import product
from collections import defaultdict

def require(label,ok,*data):
    print('PASS' if ok else 'FAIL',label,*data)
    if not ok:raise AssertionError(label)

def regular(y,t,T,n,degree):
    # Chapter 22 seed divided by its value at 0. Reflect the very first
    # Gamma(-y+t) against the sine BEFORE evaluation at t=T-2 or T-1.
    lg=mp.loggamma
    terms=[(b+u,v,f) for b in (-y,1+y)
           for u,v,f in ((0,t,1),(T,t,-1),(T,-t,1),(2*T,-t,-1))]
    z=lg(1+y)-lg(1+y-t)
    for j in range(n):
        for off,v,f in (terms[1:] if j==0 else terms):
            h=2*T*j+off
            if h==0:h=1
            z+=f*(lg(h+v)-lg(h))
    # The first two asymptotic divergences cancel within each end.
    assert sum(f*v for b,v,f in terms)==0
    for k in range(1,degree+1):
        C=sum(f*(mp.bernpoly(k+1,b+v)-mp.bernpoly(k+1,b)) for b,v,f in terms)
        if k==1: assert abs(C)<mp.mpf('1e-42')
        else: z+=coeff(k,n,T)*C
    return mp.exp(z)

class Data:
    def __init__(self,w):
        self.w=w
        self.T=6*w+mp.mpf('1.5')
        self.b=3*w+mp.mpf('.5')
        self.c=w+mp.mpf('.5')
        self.A=(w,self.b,2*self.T/3,self.T)
        self.B=Braid(float(w))
        self.B.interpolate()
    @cache
    def F(self,t,n=10,degree=23):
        return -mp.fprod(regular(y,t,self.T,n,degree) for y in self.A)
    def crossing(self,u):
        return mp.fprod(mp.sinpi(u+self.T-y)/mp.sinpi(-u-y) for y in self.A)
    def K(self,t):
        d=(self.T-1)/2
        return mp.fprod(P(y-d,t,self.T) for y in self.A)
    def R(self,t):
        return sp.csr_matrix(self.B.R(complex(t)))
    def Vscaled(self,h):
        # h R(T-integer+h), with removable value supplied analytically at h=0.
        b=self.B
        x0=b.roots[-1]
        dx=np.expm1(2j*np.pi*h)
        x=x0*(1+dx)
        d=(dx/h if h else 2j*np.pi)*x0*np.prod(x-b.roots[:-1])
        return sp.csr_matrix(b.full(b.numer(x))/d)

def couplings():
    return (mp.sqrt(7),+mp.e)
def samples():
    return (mp.mpc('.191','-.234'),mp.mpc('-.322','.177'),mp.mpc(0,'-.143'))

def blocks(W):
    rows=defaultdict(list)
    for i,w in enumerate(W):
        for j,z in enumerate(W):
            rows[tuple(w+z)].append(i*len(W)+j)
    return {k:np.array(v) for k,v in rows.items()}

def relative(A,B):
    return sp.linalg.norm(A-B)/sp.linalg.norm(B)

def sparse_blocks(J,W):
    # Isometries in the auxiliary Euclidean norm, never a physical metric.
    dims=[]
    cols=[]
    for k,ids in blocks(W).items():
        u,s,_=svd(J[ids][:,ids].toarray(),full_matrices=False)
        for j in range(np.count_nonzero(s>1e-8)):
            dims.append(k)
            cols.append(sp.csc_matrix((u[:,j],(ids,np.zeros(len(ids),int))),shape=(J.shape[0],1)))
    return sp.hstack(cols,format='csr'),np.array(dims)

def copair(G,W,gap,dual=False):
    # Solve on weight 0. Outgoing cup uses (-d,+d), incoming functional (+d,-d).
    n=len(W)
    ids=blocks(W)[(0,0,0,0)]
    rows=[]
    eye=sp.eye(n)
    for i,(E,F,K) in enumerate(G):
        x=np.exp((1 if dual else -1)*1j*np.pi*gap) if not i else 1
        for A in (x*kron(E,eye)+kron(K,E)/x,kron(F,K.conj())/x+x*kron(eye,F)):
            L=(A.T if dual else A).tocsc()[:,ids].tocsr()
            L.eliminate_zeros()
            rows.append(L[np.diff(L.indptr)>0])
    M=sp.vstack(rows).toarray()
    s,v=svd(M,full_matrices=False)[1:]
    require('unique '+('incoming cap' if dual else 'outgoing cup'),s[-1]<1e-8 and s[-2]>1e-5,s[-2:])
    v0=np.zeros(n*n,complex)
    v0[ids]=v[-1].conj()
    h=svd(v0.reshape(n,n),compute_uv=False)
    require('nondegenerate bilinear form',h[-1]>1e-7,h[-1]/h[0])
    return v0
