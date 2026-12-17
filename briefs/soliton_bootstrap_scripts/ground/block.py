"""Test a fifth-order block scattering in G with two presentations of the 512.
The physical lift of AA is specified explicitly. No particle assignment."""
from functools import reduce
from scipy import sparse as sp
from scipy.linalg import norm,svd,svdvals
import numpy as np
from triality import build
from affine import identify,reps,transport
from rule import Model
import sys

def require(name,b,*v):
    print("PASS" if b else "FAIL",name,*v,flush=True)
    assert b

def spmat(X):
    return sp.csr_matrix(np.where(abs(X)>1e-11,X,0))

def kron(*arr):
    return reduce(lambda x,y:sp.kron(x,y,format='csr'),arr)

def run(w):
    R=Model('G')
    v=[((0,s),0) for s in range(3)]
    out=R.word(v+[((1,0),3)])
    require("reflections on two blocks",out==(((1,0),1),)*2,out)
    dims=29**2
    # Route I. Choose the sheet order returned by the AA gap two image.
    a=w/2
    pred=R.affine(1,1,2,2)
    sheets=[l if l<=3 else l-6 for _,d,l in pred]
    direct=[(0,3,2-l) for l in sheets]
    fused=[(1,4,2),(1,2,0)]
    def order(y):
        i,d,l=y
        return R.order(i,1,d,l)
    require('two orders',sum(map(order,direct))==sum(map(order,fused))==5,
            list(map(order,direct)),list(map(order,fused)))
    data,J,matrix=build(w,True)
    mod,joint=reps(w,data,J)
    def scaled(y,h):
        i,d,l=y
        return h**order(y)*matrix(d*a+l/6+h,R.names[i])
    def leading(y):
        z=sum(scaled(y,h) for h in .003*np.exp(2j*np.pi*(np.arange(10)+.19)/10))/10
        return z/norm(z),norm(z)
    # Measured embedding at AA gap 2a+1/3. Translate whole frame by -a.
    lead,_=leading((1,2,2))
    Z=identify(w,data,J,lead,'A','A',2*a+1/3,pred)
    H=data[0]
    WV=H[1]*100+H[2]
    Wpair=(WV[:,None]+WV).ravel()
    WA=(abs(J)**2).T@Wpair
    assert max(abs(WA-WA.round()))<1.e-7
    WA=WA.round().astype(int)
    def sums(*args):return reduce(lambda x,y:(x[:,None]+y).ravel(),args)
    wi=sums(WA,WV,WV,WV)
    wo=sums(WV,WV,WV,WA)
    wc=sums(WA,WA)
    # Two adjacent leg blocks. Force weight conservation before embedding
    # and bound the discarded entries of the actual Laurent coefficients.
    def local(y):
        i,d,l=y
        W=WA if i else WV
        Q,s=leading(y)
        mask=sums(W,WA)[:,None]!=sums(WA,W)
        err=norm(Q[mask])
        require('off weight',err<1e-7,y,err)
        Q[mask]=0
        return sp.csr_matrix(Q),s
    M,N,P=map(local,direct)
    I=sp.eye(8);I2=sp.eye(64)
    op=kron(I2,P[0])@(kron(I,N[0],I)@kron(M[0],I2))
    s1=M[1]*N[1]*P[1]
    require('nonzero product',sp.linalg.norm(op)>1e-8,op.shape,op.nnz,sp.linalg.norm(op))
    rs=[];cs=[];xs=[];count=0
    small=1.;big=0.
    for x in np.unique(wo):
        rows=np.flatnonzero(wo==x)
        cols=np.flatnonzero(wi==x)
        r=np.sum(wc==x)
        X=op[rows][:,cols].toarray()
        if not r:
            big=max(big,norm(X));continue
        U,s,_=svd(X,full_matrices=False)
        small=min(small,s[r-1]);big=max(big,s[r] if r<len(s) else 0.)
        rs.extend(np.repeat(rows,r));cs.extend(np.tile(np.arange(count,count+r),len(rows)))
        xs.extend(U[:,:r].ravel());count+=r
    require('rank and every weight',count==dims and small>1e-10 and big<small*1.e-5,
            count,'min kept',small,'max omitted',big)
    image=sp.csr_matrix((xs,(rs,cs)),shape=(len(wo),dims))
    # Transport all six E,F generators onto this 841-dimensional image.
    legs=[mod('V',l/6) for l in sheets]+[mod('A',3*a+1/3)]
    actual=[]
    for k in range(7):
        term=sum(kron(*(spmat(np.linalg.inv(L[k][1]) if r<j else L[k][0] if r==j else L[k][1])
                        for r,L in enumerate(legs))) for j in range(4))
        D=term@image
        compressed=image.conj().T@D
        err=sp.linalg.norm(D-image@compressed)/sp.linalg.norm(D)
        assert err<1.e-6,err
        actual.append(compressed)
    ideal=joint(mod('A',a),mod('A',a))
    transport([spmat(q) for q,k in ideal[:-1]],actual[:-1],ideal[-1][0],
              actual[-1].toarray(),np.eye(dims),'block',out)
    # Route II. Work in the raw space of three As and compare on input
    # columns spanning a random sample, before projecting either output.
    X1,sx=local(fused[0]);X2,sy=local(fused[1])
    rng=np.random.default_rng(2026)
    q=rng.normal(size=(len(wi),12))+1j*rng.normal(size=(len(wi),12))
    q/=norm(q)
    def act(A,B,x):
        z=A@x.reshape(841,-1)
        return (B@z.reshape(29,841,-1)).reshape(29**3,-1)
    def directact(U,V,W,x):
        z=(U@x.reshape(232,-1)).reshape(8,232,-1)
        z=(V@z).reshape(64,232,-1)
        return (W@z).reshape(8**3*29,-1)
    def embed(X):return (Z@X.reshape(512,-1)).reshape(29**3,-1)
    u=(Z@q.reshape(29,512,-1)).reshape(29**3,-1)
    L=embed(op@q)*s1
    B=act(X1.toarray(),X2.toarray(),u)*sx*sy
    lam=np.vdot(L,B)/np.vdot(L,L)
    fit=norm(B-lam*L)/norm(B)
    require('two presentations proportional',fit<1e-6 and abs(lam)>1e-12,'ratio',lam,'relative',fit)
    # The AA lift differs by A(-a) - A(-a-1/3). The gap to the high leg
    # increases by 1/3 in the latter. This is the first singlet ratio at a+h.
    def probe(h):
        T=6*a+1
        u=np.sin(np.pi*(a+h)/T)
        roots=np.array([-a+1/3,a+1/3,a+2/3,3*a+2/3])
        v=np.sin(np.pi*roots/T)
        return np.prod((u+v)/(u-v))
    rel=norm(B-L*probe(0))/norm(B)
    require('first singlet normalization at the pole',rel<1e-7,probe(0),rel)
    h=.027+.036j
    D=embed(directact(*(scaled(c,h) for c in direct),q))
    Y=act(*(scaled(c,h) for c in fused),u)
    rel=norm(Y-probe(h)*D)/norm(Y)
    require('absolute comparison at complex displacement',rel<1e-7,probe(h),rel)
    for route,y in [('direct',L),('fused',B)]:
        err=[]
        for h in [1.e-4,1.e-5,-1.e-5]:
            if route=='direct':z=embed(directact(*(scaled(c,h) for c in direct),q))
            else:z=act(*(scaled(c,h) for c in fused),u)
            err.append(z-y)
        e0,e1,e2=[norm(z)/norm(y) for z in (err[0],err[1],(err[1]+err[2])/2)]
        require(route+' signed fifth order',8<e0/e1<12 and e2<2.e-6,e0,e1,e2)
if __name__=='__main__':
    for i in sys.argv[1:] or ['17','23']:run(np.sqrt(int(i)))
