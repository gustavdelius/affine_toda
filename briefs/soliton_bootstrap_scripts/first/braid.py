"""Build the 27 and its braid by cyclic generation in small weight spaces."""
from itertools import product
from collections import defaultdict
import numpy as np
from scipy import sparse
from numpy.linalg import norm,svd
from tree import check

def generators(q):
    # Coordinates doubled, Euclidean dot product times two in actual units.
    a=np.array([[-2,0,0,0],[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]])
    W=np.array([*(2*np.eye(4,dtype=int)),*(-2*np.eye(4,dtype=int)),
                *product([1,-1],repeat=4), *([[0]*4]*3)])
    rootindex={tuple(x):j for j,x in enumerate(W[:24])}
    z={0:24,3:25,4:26}
    gram=a@a.T//2
    d=gram.diagonal()//2
    def mat(i,sign):
        g=np.zeros((27,27),complex)
        for j,v in enumerate(W[:24]):
            u=v+sign*a[i]
            if tuple(u) in rootindex:
                g[rootindex[tuple(u)],j]=1
            elif not u.any():
                g[z[i],j]=1
        if i in z:
            for k,j in z.items():
                g[rootindex[tuple(sign*a[i])],j]=q+1/q if i==k else -gram[i,k]
        return g
    E=[mat(i,1) for i in range(5)]
    F=[mat(i,-1) for i in range(5)]
    K=[np.diag(q**(W@r//2)) for r in a]
    err=0
    for i,j in product(range(5),repeat=2):
        qi=q**d[i]
        comm=E[i]@F[j]-F[j]@E[i]
        if i==j:
            comm-=(K[i]-K[i].conj())/(qi-1/qi)
        err=max(err,norm(comm))
        for G,sg in [(E,1),(F,-1)]:
            err=max(err,norm(K[i]@G[j]-q**(sg*gram[i,j])*G[j]@K[i]))
            if i!=j:
                g,b=G[i],G[j]
                m=1-gram[i,j]//d[i]
                for r in range(m):
                    b=g@b-qi**(m-1-2*r)*b@g
                err=max(err,norm(b))
    print("Chevalley residual",err)
    check("27 defining relations",err<1e-12)
    return W,E,F,K

class Braid:
    def __init__(self,w):
        self.w=w
        self.T=6*w+1.5
        self.ends=[w,3*w+.5,4*w+1,self.T]
        self.q=-np.exp(-1j*np.pi*w)
        W,E,F,K=generators(self.q)
        self.W=W
        self.E,self.F,self.K=E,F,K
        ww=(W[:,None,:]+W[None,:,:]).reshape(-1,4)
        self.idx=defaultdict(list)
        for i,v in enumerate(ww):
            self.idx[tuple(v)].append(i)
        self.idx={k:np.array(v) for k,v in self.idx.items()}
        self.high=tuple(2*W[0])
        self.edges=defaultdict(list)
        unit=sparse.eye(27)
        kron=lambda a,b:sparse.kron(sparse.csr_matrix(a),b,format="csr")
        for j in range(5):
            for eps,A,B in [(1,kron(E[j],unit),kron(K[j],E[j])),
                            (-1,kron(F[j],K[j].conj()),kron(unit,F[j]))]:
                adj={(tuple(ww[r]),tuple(ww[c])) for r,c in zip(*(A+B).nonzero())}
                for k,l in adj:
                    ind=np.ix_(self.idx[k],self.idx[l])
                    self.edges[k].append((l,A[ind].toarray(),B[ind].toarray(),eps if j==0 else 0))
        self.roots=np.exp(2j*np.pi*np.array(self.ends))

    def system(self,x):
        return {k:[(l,x**e*a+b,a+x**e*b) for l,a,b,e in es] for k,es in self.edges.items()}

    def solve(self,x):
        system=self.system(x)
        # Extend R from the highest tensor, maintaining orthonormal domain
        # columns and their known images. Every rectangular SVD has <=33 rows.
        base={self.high:(np.ones((1,1),complex),)*2}
        while True:
            new={}
            for k,idx in self.idx.items():
                n=len(idx)
                u,v=base.get(k,(np.zeros((n,0),complex),)*2)
                if u.shape[1]==n: continue
                src=[(A@base[l][0],B@base[l][1]) for l,A,B in system[k] if l in base]
                if not src: continue
                X,Y=map(np.hstack,zip(*src))
                b=u.conj().T@X
                L,s,R=svd(X-u@b,full_matrices=False)
                r=np.count_nonzero(s>1e-9)
                if r:
                    vals=(Y-v@b)@R[:r].conj().T/s[:r]
                    new[k]=(np.hstack([u,L[:,:r]]),np.hstack([v,vals]))
            if not new: break
            base.update(new)
        assert sum(u.shape[1] for u,v in base.values())==729
        return {k:v@u.conj().T for k,(u,v) in base.items()}

    def den(self,x):
        return np.prod(x-self.roots)
    def interpolate(self):
        # Degree <=4 at the listed simple denominator. Test outside samples.
        xs=np.exp(2j*np.pi*(np.arange(5)+.237)/5)*.68
        samples=[self.solve(x) for x in xs]
        Vinv=np.linalg.inv(np.vander(xs,5,increasing=True))
        self.poly={k:np.einsum('ij,jab->iab',Vinv,np.array([R[k]*self.den(x)
                       for R,x in zip(samples,xs)])) for k in self.idx}
        errors=[]
        for x in [.127+.59j,1.23-.58j,1,*self.roots]:
            N=self.numer(x)
            for k,es in self.system(x).items():
                for l,A,B in es:
                    errors.append(norm(N[k]@A-B@N[l])/(1+norm(N[k])+norm(N[l])))
        print("max polynomial intertwining error",max(errors))
        check("intertwining including at poles",max(errors)<3e-9)
        for a,x,r in zip(self.ends,self.roots,[378,79,27,1]):
            N=self.numer(x)
            s=np.sort(np.hstack([svd(M,compute_uv=False) for M in N.values()]))[::-1]
            print("t",a,"expected rank",r,"boundary singular values / top",s[r-1:r+1]/s[0])
            check(f"rank {r} from polynomial",s[r-1]>1e-6*s[0] and s[r]<1e-8*s[0])
    def numer(self,x):
        return {k:np.einsum('i,ijk->jk',x**np.arange(5),q) for k,q in self.poly.items()}
    def full(self,blocks):
        out=np.zeros((729,729),complex)
        for k,g in self.idx.items(): out[np.ix_(g,g)]=blocks[k]
        return out
    def R(self,t):
        x=np.exp(2j*np.pi*t)
        return self.full(self.numer(x))/self.den(x)

if __name__=='__main__':
    b=Braid(np.sqrt(7))
    b.interpolate()
