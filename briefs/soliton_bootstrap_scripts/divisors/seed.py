"""Independent 27 x 27 fusion test. Run with OPENBLAS_NUM_THREADS=1.
Use explicit short-root strings and propagate intertwiners on paired cyclic vectors.
"""
import numpy as np
from itertools import product
from scipy.linalg import qr
from scipy.special import loggamma
from scipy.sparse import csr_matrix
from collections import defaultdict
n=27
I=np.eye(n)
e=np.eye(4,dtype=int)
roots=np.array([-2*e[0],2*(e[1]-e[2]),2*(e[2]-e[3]),2*e[3],e[0]-e[1]-e[2]-e[3]])
W=np.array([*2*e,*(-2*e),*product([-1,1],repeat=4),*[np.zeros(4,dtype=int)]*3])
z=[0,3,4]
idx={tuple(v):i for i,v in enumerate(W[:24])}
spaces=defaultdict(list)
for k,weight in enumerate((W[:,None,:]+W[None,:,:]).reshape(n*n,4)):
    spaces[tuple(weight)].append(k)
spaces={k:np.array(v) for k,v in spaces.items()}
top=tuple(2*W[0])
def check(label,error,tol=1.e-8):
    print('PASS' if error<tol else 'FAIL', label, '%.3g'%error)
    assert error<tol
def generators(q):
    g=[]
    for i,r in enumerate(roots):
        K=np.diag(q**(W@r//2))
        ef=[]
        for v in (r,-r):
            M=np.zeros((n,n),complex)
            for col,m in enumerate(W[:24]):
                if tuple(m+v) in idx: M[idx[tuple(m+v)],col]=1
            if i in z:
                M[24+z.index(i),idx[tuple(-v)]]=1
                for j,k in enumerate(z):
                    M[idx[tuple(v)],24+j]=q+1/q if i==k else float(r@roots[k]<0)
            ef.append(M)
        g.append((*ef,K))
    err=[]
    for i,(E,F,K) in enumerate(g):
        qi=q**(roots[i]@roots[i]//4)
        for j,(U,V,L) in enumerate(g):
            err.append(np.max(abs(E@V-V@E-((K-K.conj())/(qi-1/qi) if i==j else 0))))
            if i==j: continue
            d=1-2*(roots[i]@roots[j])//(roots[i]@roots[i])
            for M,N in [(E,U),(F,V)]:
                C=N
                for l in range(d):
                    C=M@C-qi**(d-1-2*l)*C@M
                err.append(np.max(abs(C)))
    check('commutators and Serre', max(err))
    return g
class Intertwiner:
    def __init__(self,w):
        self.q=q=-np.exp(-1j*np.pi*w)
        self.w=w
        self.T=T=6*w+1.5
        self.A=np.array([w,3*w+.5,2*T/3,T])
        self.g=generators(q)
        self.arrows=defaultdict(list)
        for i,(E,F,K) in enumerate(self.g):
            for root,left,right,powx in [(roots[i],np.kron(E,I),np.kron(K,E),int(i==0)),
                                        (-roots[i],np.kron(F,K.conj()),np.kron(I,F),-int(i==0))]:
                for a,src in spaces.items():
                    b=tuple(np.array(a)+root)
                    if b not in spaces: continue
                    ix=np.ix_(spaces[b],src)
                    L,R=left[ix],right[ix]
                    if np.any(L) or np.any(R): self.arrows[a].append((b,L,R,powx))
    def direct(self,x):
        # At each weight k hold a basis of vectors and their known images.
        bases={top:(np.ones((1,1)),np.ones((1,1)))}
        wave=bases.copy()
        while wave:
            reach=defaultdict(list)
            for a,(U,V) in wave.items():
                for b,L,R,p in self.arrows[a]:
                    if b in bases and bases[b][0].shape[1]==len(spaces[b]): continue
                    reach[b].append(((L*x**p+R)@U,(L+R*x**p)@V))
            wave={}
            for b,parts in reach.items():
                X,Y=(np.hstack(part) for part in zip(*parts))
                if b in bases:
                    U,V=bases[b]
                    coeff=U.conj().T@X
                    X-=U@coeff
                    Y-=V@coeff
                Q,B,j=qr(X,pivoting=True,mode='economic')
                k=np.sum(abs(np.diag(B))>1.e-8)
                if k==0: continue
                P=Q[:,:k]
                Z=Y[:,j[:k]]@np.linalg.inv(B[:k,:k])
                wave[b]=(P,Z)
                bases[b]=(np.hstack((U,P)),np.hstack((V,Z))) if b in bases else (P,Z)
        assert sum(v[0].shape[1] for v in bases.values())==n*n
        return {a:V@U.conj().T for a,(U,V) in bases.items()}
    def interpolate(self):
        # Degree <=4 after clearing the four proposed poles. Check all
        # generators at extra points independently of the cyclic construction.
        self.poles=np.exp(2j*np.pi*self.A)
        self.points=np.exp(2j*np.pi*(np.arange(5)+.171)/5)
        self.samples=[self.direct(x) for x in self.points]
        for x in [0.71+.14j,-.31+1.15j,1]:
            M=self.R(x)
            err=0
            for a,ar in self.arrows.items():
                for b,L,D,p in ar:
                    err=max(err,np.max(abs(M[b]@(L*x**p+D)-(L+x**p*D)@M[a])))
            check('intertwining at '+str(x),err,2e-7)
    def R(self,x,residue=False):
        c=[]
        for u in self.points:
            c.append(np.prod(u-self.poles)*np.sum((x/u)**np.arange(5))/5)
        if not residue: c/=np.prod(x-self.poles)
        return {a:sum(t*M[a] for t,M in zip(c,self.samples)) for a in spaces}
def scalar(obj,t):
    # F(0)=-1 because the k=1 term includes the inverse of h_0.
    # accelerate the tail by binomial averaging successive partial products
    # in log form (Euler summation over individual kT terms).
    from math import comb
    a,T=obj.A,obj.T
    def G(y):
        z=np.where(y==0,1.,y)
        return loggamma(z+t+0j)-loggamma(z-t+0j)+np.where(y==0,1j*np.pi,0.)
    k=np.arange(1,61)
    y=k[:,None]*T
    sums=np.cumsum((-1.)**k*np.sum(G(y-a)+G(y+1+a),axis=1))
    return np.exp(np.sum(G(1+a))+sum(comb(40,i)*sums[19+i] for i in range(41))/2**40)
