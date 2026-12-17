"""Tensor-level fusion from the 27 braid. Direct Gamma factors, no mesh inputs."""
import numpy as np
from numpy.linalg import norm,svd
from scipy import sparse as sp
import mpmath as mp
from braid import Braid
from tree import check
from gamma_check import scalar
from cds import entry
from functools import cache

def kron(A,B):
    return sp.kron(sp.csr_matrix(A),sp.csr_matrix(B),format="csr")
def phase(t):
    return np.exp(2j*np.pi*t)
I=sp.eye(27,format='csr')

def image(b,j):
    # Orthogonal bases of the images, retaining the weight decomposition.
    cols=[]
    labels=[]
    for k,M in b.numer(b.roots[j]).items():
        u,s,v=svd(M)
        for v in u[:,s>1e-9].T:
            x=np.zeros(729,complex)
            x[b.idx[k]]=v
            cols.append(x)
            labels.append(k)
    return np.array(cols).T,np.array(labels)

def induced(b,J,gap):
    # In the outgoing checked image the lower parameter occurs first.
    out=[]
    err=0
    for i,(e,f,k) in enumerate(zip(b.E,b.F,b.K)):
        x=phase(gap/2) if i==0 else 1
        for d,Y in [(int(i==0),kron(e,I)/x+x*kron(k,e)),
                    (-int(i==0),x*kron(f,k.conj())+kron(I,f)/x)]:
            v=Y@J
            g=J.conj().T@v
            err=max(err,norm(v-J@g))
            g[abs(g)<1e-12]=0
            out.append((i,d,g))
    print("image invariance",err)
    check("outgoing affine submodule",err<1e-9)
    return out

def null_vector(rows,lab):
    # Discard empty rows after restriction to the allowed weights.
    A=sp.vstack(rows,format="csr")
    A=A[np.flatnonzero(np.diff(A.indptr))].toarray()
    _,s,vh=svd(A,full_matrices=False)
    print(lab,"two smallest singular values",s[-2:])
    check(lab,s[-2]>1e-4 and s[-1]<2e-9)
    return vh[-1].conj()

def self_embedding(b):
    J,W=image(b,2)
    assert J.shape[1]==27
    support=np.flatnonzero(np.all(W[:,None,:]==b.W[None,:,:],axis=2))
    rows=[]
    for (i,d,G),H in zip(induced(b,J,2*b.T/3),[u for pair in zip(b.E,b.F) for u in pair]):
        rows.append((kron(G,I)-kron(I,H.T))[:,support])
    A=np.zeros((27,27),complex)
    A.flat[support]=null_vector(rows,"V -> V V at self-fusion")
    return J@A

def singlet_U(b,J,W):
    n=len(W)
    assert n==79
    gap=b.T-.5
    supp=np.flatnonzero(np.all(W[:,None,:]+W[None,:,:]==0,axis=2))
    rows=[]
    for i,d,G in induced(b,J,b.ends[1]):
        r=np.array([[-2,0,0,0],[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]])[i]
        K=sp.diags(b.q**(W@r//2))
        x=phase(d*gap/2)
        if len(rows)%2==0:
            D=kron(G,sp.eye(n))/x+x*kron(K,G)
        else:
            D=kron(G,K.conj())/x+x*kron(sp.eye(n),G)
        rows.append(D[:,supp])
    v=np.zeros(n*n,complex)
    v[supp]=null_vector(rows,"U U invariant at T-1/2")
    check("U singlet pairing nondegenerate",svd(v.reshape(n,n),compute_uv=False)[-1]>1e-6)
    return v

class Direct:
    def __init__(self,W):
        self.b=Braid(float(W))
        self.b.interpolate()
        self.W=W
        self.T=6*W+mp.mpf('1.5')
        self.ends=[W,3*W+mp.mpf('.5'),2*self.T/3,self.T]
        self.U,wu=image(self.b,1)
        self.cupU=singlet_U(self.b,self.U,wu)
        self.cupV=image(self.b,3)[0].ravel()
        self.selfJ=self_embedding(self.b)

    @cache
    def F(self,t):
        return complex(scalar(self.ends,t,self.T))
    def S(self,t):
        return sp.csr_matrix(self.b.R(complex(t))*self.F(t))
    def through(self,J,t,d):
        # V(-d) V(+d) spectator, two checked adjacent braids.
        v=kron(I,self.S(t+d))@kron(J,I)
        return kron(self.S(t-d),I)@v
    def self_test(self,t):
        left=self.through(self.selfJ,t,self.T/3)
        right=kron(I,self.selfJ)@self.S(t)
        err=sp.linalg.norm(left-right)/sp.linalg.norm(right)
        print("self-fusion full map relative residual",err)
        check("j=0 self-fusion including sign",err<2e-8)
    def S_UV(self,t):
        out=self.through(self.U,t,self.ends[1]/2)
        embed=kron(I,self.U)
        result=embed.conj().T@out
        err=sp.linalg.norm(embed@result-out)/sp.linalg.norm(out)
        assert err<2e-8,err
        return result.tocsr()
    def K(self,t,u):
        cup,n,func,step=(self.cupU,79,self.S_UV,mp.mpf('.5')) if u else (self.cupV,27,self.S,1)
        d=(self.T-step)/2
        V=kron(cup[:,None],I)
        out=kron(sp.eye(n),func(t+d))@V
        out=kron(func(t-d),sp.eye(n))@out
        target=kron(I,cup[:,None])
        val=(target.conj().T@out).diagonal().mean()
        err=sp.linalg.norm(out-val*target)/sp.linalg.norm(out)
        print("singlet transport",n,"relative residual",err)
        check("transport through every vector spectator state",err<3e-8)
        return val
    def target(self,i,t):
        H=2*self.T/(self.W+mp.mpf('.5'))
        B=(H-12)/3
        def block(x):
            z=t/self.T
            return mp.sin(mp.pi*(z+x/H)/2)/mp.sin(mp.pi*(z-x/H)/2)
        def curly(x):
            return block(x-1)*block(x+1)/(block(x-1+B)*block(x+1-B))
        return complex(mp.fprod(curly(x)*curly(H-x) for k,l in entry(i,2) for x in [k*H/6+l]))
    def run(self,t):
        self.self_test(t)
        d=(self.T-1)/2
        for i in [2,1]:
            val=self.K(t+d,i==1)*self.K(t-d,i==1)
            target=self.target(i,t)
            rel=abs(val/target-1)
            print("B_{} B_27".format(79 if i==1 else 27),val,"CDS",target,"relative error",rel)
            check(f"matrix fusion S_{i}2 vs CDS",rel<5e-8)

if __name__=='__main__':
    for W,t in [(mp.sqrt(7),mp.mpc('.191','-.234')),(+mp.e,mp.mpc('-.322','.177'))]:
        print('omega',mp.nstr(W,15),'t',t)
        Direct(W).run(t)
