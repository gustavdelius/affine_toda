"""Physical projection test on 29^3 and 27^3. Start from the generators.
The top summand of the two high legs is the kernel of their internal leading map.
Use weight sectors for all restrictions. Displacements in t, not theta."""
from pathlib import Path
from collections import defaultdict
import sys
import numpy as np
import scipy.sparse as sp
from scipy.linalg import svd,svdvals,norm
base=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(base/'ground'))
from rule import Model

def require(b,*v):
    print('PASS' if b else 'FAIL',*v,flush=True)
    assert b
def grade(A,B):
    return (A[:,None]+B).reshape(-1)
def sectors(W):
    g=defaultdict(list)
    for k,v in enumerate(W):g[v].append(k)
    return {k:np.array(v) for k,v in g.items()}

def case(f,k):
    R=Model(f)
    if f=='G':
        from triality import build
        w=np.sqrt([17,23][k])
        data,J,full=build(w,True)
        H=data[0]
        W0=H[1]*100+H[2]
        W=np.rint((abs(J)**2).T@grade(W0,W0)).astype(int)
        op=lambda t,h:full(t+h,'A')
        i=1
        gaps=[(2,0),(2,2),(4,2)]
        t=[w,w+1/3,2*w+1/3]
        ker,loss,rank=329,2,7287
    else:
        sys.path.insert(0,str(base/'second'))
        from common import Data,mp
        mp.mp.dps=50
        w=[mp.sqrt(7),+mp.e][k]
        D=Data(w)
        W=D.B.W@np.array([1,31,31**2,31**3])
        def op(t,h):return D.R(t+h).toarray()*complex(D.F(t+h))
        i=0
        gaps=[(2,0),(6,4),(8,4)]
        t=[w,3*w+1,4*w+1]
        ker,loss,rank=351,1,9477
    p=[R.order(i,i,d,l) for d,l in gaps]
    print(f,'w',float(w),'orders internal,near,far',p,flush=True)
    n=len(W);W2=grade(W,W)
    mask=W2[:,None]!=W2
    radius=.006
    def fit(r,degree):
        # Coefficients in h/radius, rescaled locally to avoid ill-conditioning.
        coeff=[np.zeros((n*n,n*n),complex) for _ in range(degree+2)]
        angles=np.exp(2j*np.pi*(np.arange(14)+.127)/14)
        for z in angles:
            h=z*radius
            A=op(t[r],h)*(h**p[r]/len(angles))
            for k in range(-1,degree+1):coeff[k+1]+=A*z**(-k)
        ref=norm(coeff[1])
        neg=norm(coeff[0])/ref
        leak=max(norm(a[mask])/ref for a in coeff[1:])
        require(max(neg,leak)<2e-7,'local order and weight',r,'extra',neg,'leak',leak)
        for a in coeff[1:]:a[mask]=0
        return ref,[sp.csr_matrix(a/ref) for a in coeff[1:]]
    _,(A,)=fit(0,0)
    rows=[];cols=[];vals=[];WK=[]
    gap=1.;tail=0.
    for g,ix in sectors(W2).items():
        U,s,V=svd(A[ix][:,ix].toarray())
        r=np.sum(s>2.e-9)
        if r:gap=min(gap,s[r-1])
        if r<len(ix):tail=max(tail,s[r])
        Z=V[r:].conj().T
        rows.extend(np.repeat(ix,len(ix)-r))
        cols.extend(np.tile(len(WK)+np.arange(len(ix)-r),len(ix)))
        vals.extend(Z.ravel())
        WK.extend([g]*(len(ix)-r))
    require(len(WK)==ker and gap>tail*1e5,'internal kernel',len(WK),gap,tail)
    WK=np.array(WK)
    K=sp.csr_matrix((vals,(rows,cols)),shape=(n*n,ker))
    sb,B=fit(1,loss)
    sc,C=fit(2,loss)
    I=sp.eye(n)
    left=lambda a:sp.kron(a,I,format='csr')
    right=lambda a:sp.kron(I,a,format='csr')
    Q=left(K)
    T=right(K)
    B=[right(a) for a in B]
    C=[left(a) for a in C]
    sec=sectors(grade(W2,W))
    inp=sectors(grade(WK,W));out=sectors(grade(W,WK))
    power=p[1]+p[2]-loss
    print('sectors',len(sec),'max',max(map(len,sec.values())),flush=True)
    zeros=np.zeros(loss);before=0.;after=0.;fiterr=0.;sig=[]
    def norm2(v):return norm(v.data)**2 if sp.issparse(v) else norm(v)**2
    for g,ix in sec.items():
        In=Q[ix][:,inp.get(g,[])]
        Out=T[ix][:,out.get(g,[])]
        b=[m[ix][:,ix] for m in B];c=[m[ix][:,ix] for m in C]
        before+=norm2(c[0]@b[0])
        if not In.shape[1]:continue
        y=[a@In for a in b]
        for j in range(loss+1):
            raw=sum(c[k]@y[j-k] for k in range(j+1))
            if j<loss:zeros[j]+=norm2(raw)
        z=Out.conj().T@raw
        after+=norm2(z)
        fiterr+=norm2(raw-Out@z)
        sig.extend(svdvals(z.toarray()))
    sig=np.sort(sig)[::-1]
    drop=sig[rank] if rank<len(sig) else 0.
    keep=sig[rank-1]
    print('pre-projection, survivor',np.sqrt(before),np.sqrt(after),
          'forbidden / survivor',np.sqrt(zeros/after),'leak',np.sqrt(fiterr/after),
          'rank gap relative',keep/sig[0],drop/sig[0],flush=True)
    require(before>1e-15 and max(np.sqrt(zeros/after))<2.e-5 and fiterr/after<2.e-9,
            'vanishing and output restriction',loss)
    got=sum(sig>sig[0]*1.e-7)
    require(got==rank and keep>500*drop,'projected order',power,'rank',got)
    # Scaling using the full analytic amplitudes, separate from circle samples.
    rng=np.random.default_rng(3101)
    x=Q@(rng.standard_normal((ker*n,3))+1j*rng.standard_normal((ker*n,3)))
    target=sum(C[j]@(B[loss-j]@x) for j in range(loss+1))
    def scaled(h):
        y=op(t[1],h)@x.reshape(n,n*n,-1)
        v=(op(t[2],h)@y.reshape(n*n,-1)).reshape(n**3,-1)
        return v*h**power*radius**loss/(sb*sc)
    diffs=[]
    for h in [.001,.0001]:
        z,z0=scaled(h),scaled(-h)
        diffs.append(norm((z+z0)/2-target)/norm(target))
    require(diffs[1]<.002 and diffs[0]<.08,'two-sided scaling',diffs)
if __name__=='__main__':
    for task in sys.argv[1:] or ['G0','G1','F0','F1']:case(task[0],int(task[1]))
