"""15 Dec 2026 GPT-6 original computation. Generator/QR part adapted from my independent 71_gate_sign computation."""
import numpy as np
from itertools import product
from collections import defaultdict
from scipy.linalg import qr
from math import sqrt,floor,pi
def model(name,w):
    q=-np.exp(-1j*pi*w)
    if name=='G':
        r=np.array([(-2,-1),(1,0),(0,1)])
        W=np.array([(2,1),(1,1),(1,0)])
        W=np.vstack([W,-W])
        dot=np.array([[2,-3],[-3,6]])
        p=w+1/3
    else:
        I=np.eye(4,dtype=int)
        r=np.array([-2*I[0] if name=='F' else -2*(I[0]+I[1]),2*(I[1]-I[2]),2*(I[2]-I[3]),2*I[3],I[0]-I[1]-I[2]-I[3]])
        W=np.array([*2*I,*(-2*I),*product([-1,1],repeat=4)])
        dot=I/2
        p=2*w+.5 if name=='F' else 3*w+1
    gram=r@dot@r.T
    Z=np.where(gram.diagonal()==2)[0]
    ind={tuple(v):k for k,v in enumerate(W)}
    N=len(W)
    W=np.vstack([W,np.zeros((len(Z),W.shape[1]),int)])
    n=len(W)
    H=np.zeros((n,n))
    for j,v in enumerate(W[:N]):H[ind[tuple(-v)],j]=1
    H[N:,N:]=(gram[np.ix_(Z,Z)]<0)+2*q.real*np.eye(len(Z))
    I=np.eye(n)
    actions=[]
    for i,x in enumerate(r):
        K=np.diag(q**(W@dot@x))
        for direction in (1,-1):
            e=np.zeros((n,n))
            y=x*direction
            for j,v in enumerate(W[:N]):
                if tuple(v+y) in ind:e[ind[tuple(v+y)],j]=1
            if i in Z:
                ix=N+list(Z).index(i)
                e[ix,ind[tuple(-y)]]=1
                e[ind[tuple(y)],N:]=H[ix,N:]
            assert np.max(abs(e.T@H-H@e))<1e-10
            l,d=(np.kron(e,I),np.kron(K,e)) if direction==1 else (np.kron(e,K.conj()),np.kron(I,e))
            actions.append((y,l,d,direction if i==0 else 0))
    spaces=defaultdict(list)
    for j,x in enumerate((W[:,None,:]+W[None,:,:]).reshape(n*n,-1)):spaces[tuple(x)].append(j)
    top=tuple(W[0]);root=tuple(2*W[0]);zero=tuple(0*W[0])
    moves=defaultdict(list)
    for a in spaces:
        for y,l,d,powx in actions:
            b=tuple(y+np.array(a))
            if b not in spaces:continue
            mask=np.ix_(spaces[b],spaces[a])
            moves[a].append((b,l[mask],d[mask],powx))
    def solve(x):
        data={root:(np.ones((1,1)),np.ones((1,1)))}
        front=data.copy()
        while front:
            pools=defaultdict(list)
            for a,(U,V) in front.items():
                for b,l,d,px in moves[a]:
                    if b in data and data[b][0].shape[1]==len(spaces[b]):continue
                    pools[b].append(((l*x**px+d)@U,(l+d*x**px)@V))
            front={}
            for b,pairs in pools.items():
                U,V=(np.hstack(z) for z in zip(*pairs))
                if b in data:
                    M,N=data[b];z=M.conj().T@U
                    U-=M@z;V-=N@z
                Q,R,ix=qr(U,mode='economic',pivoting=True)
                k=sum(abs(np.diag(R))>1.e-8)
                if not k:continue
                A=Q[:,:k];B=V[:,ix[:k]]@np.linalg.inv(R[:k,:k])
                front[b]=(A,B)
                data[b]=(np.hstack([M,A]),np.hstack([N,B])) if b in data else (A,B)
        assert sum(A.shape[1] for A,B in data.values())==n*n
        return {a:B@A.conj().T for a,(A,B) in data.items()}
    poles=np.exp(2j*pi*np.array([w,w+p,2*p,3*p]))
    samples=np.exp(2j*pi*(np.arange(5)+.31)/5)
    P=[solve(x) for x in samples]
    def get(x,res=False):
        norm=np.prod(x-poles) if not res else 2j*pi*x*np.prod(x-poles[[0,1,3]])
        coeff=[np.prod(s-poles)*np.sum((x/s)**np.arange(5))/(5*norm) for s in samples]
        return {a:sum(c*M[a] for M,c in zip(P,coeff)) for a in spaces}
    x=.81-.58j
    def braid(u):
        yy=get(np.exp(2j*pi*u))
        op=np.zeros((n*n,n*n),complex)
        for a,v in yy.items():
            op[np.ix_(spaces[a],spaces[a])]=v
        return op
    return H,actions,braid

from shifts import Phi,shift,p0,T,mp,L,A,G,Gs,ref,center,V
from scipy.special import loggamma
def partial(u,N=512):
    # Half weight at last even layer of logarithms. Reduce to |Re t| <=1/2 first.
    j=int(mp.nint(u.real))
    t=complex(u-j)
    y=np.array([float(p0)-1/3,2*float(p0)-1/3,2*float(p0),float(T)])
    def h(r):return loggamma(r+t)-loggamma(r-t)
    m=np.arange(1,N+1)
    r=m[:,None]*float(T)-y[None,:]
    r[0,-1]=1 # H_0=-H_1. Restore minus below.
    alt=(-1.)**m;alt[-1]/=2
    lf=h(1+y).sum()+alt@((h(r)+h(m[:,None]*float(T)+1+y[None,:])).sum(axis=1))
    return -np.exp(lf)*complex(shift(u-j,j))
def scal(u,N=512):
    return partial(u,2*N)**2/partial(u,N)
def err(A,B):
    return np.linalg.norm(A-B)/max(1,np.linalg.norm(A),np.linalg.norm(B))
def check():
    H,acts,R=model('G',sqrt(2))
    eta=np.kron(H,H);I=np.eye(64)
    Hpair=np.kron(np.array([[0,1],[1,0]]),H)
    vals=np.linalg.eigvalsh(Hpair)
    assert (sum(vals>0),sum(vals<0))==(8,8)
    print('PASS double form inertia 8,8')
    # A direct conjugate pair tests the split operator on every coproduct arrow.
    y=complex(mp.expj(-2*mp.pi*center(G)))
    worst=0
    for _,l,d,m in acts:
        u=l*y**m+d;v=l*y.conjugate()**m+d
        worst=max(worst,err(v.conj().T@eta,eta@u))
    assert worst<1.e-11
    print('PASS affine actions',worst,'phase',y)
    t=mp.mpc(0,'-.234')
    dr=0
    for label,Y in [('V',V),('A',A),('G',G),('G*',Gs),('M6',L[6])]:
        def S(x,y,N=512):
            u=t-center(x)+center(y)
            return complex(Phi(x,y,u))*scal(u,N)*R(complex(u))
        B=S(G,Y);Bstar=S(Gs,ref(Y))
        eg=err(Bstar.conj().T@eta@B,eta)
        ei=err(B.conj().T@eta@B,eta)
        dr=max(dr,err(S(G,Y,2048),B))
        assert eg<1.e-7,(label,eg)
        print('PASS braid',label,'paired %.2g unpaired %.5g'%(eg,ei))
    print('gamma cutoff drift',dr)
    assert dr<.002
    # Crossing stars versus bilinear duality. Self-channel annihilator of V(T + t1) and V(t2).
    for label,dt in [('self',0.),('mirror',-2*float(center(G)))]:
        phase=np.exp(2j*pi*(float(T)+dt))
        stack=[]
        # Angle T on first leg gives evaluation map rather than coevaluation.
        for _,l,d,k in acts:
            stack.append((l*phase**k+d).T)
        s=np.linalg.svd(np.vstack(stack),compute_uv=False)
        print('annihilator',label,s[-2:])
        assert (s[-1]<1.e-10)==(label=='self')
if __name__=='__main__':check()
