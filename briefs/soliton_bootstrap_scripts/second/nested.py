"""Analytic four-parent contraction. No formation of the 378^2 or 3732^2 square."""
from fuse import *
from scipy.sparse.linalg import norm as snorm

def rep(D):
    return [(sp.csr_matrix(e),sp.csr_matrix(f),sp.csr_matrix(k))
            for e,f,k in zip(D.B.E,D.B.F,D.B.K)]

def induced_rep(G,J,p):
    n=G[0][0].shape[0]
    eye=sp.eye(n)
    err=0
    out=[]
    for i,(E,F,K) in enumerate(G):
        x=np.exp(-1j*np.pi*float(p)) if not i else 1
        row=[]
        for op in [x*kron(E,eye)+kron(K,E)/x,kron(F,K.conj())/x+x*kron(eye,F),kron(K,K)]:
            v=op@J
            a=J.conj().T@v
            err=max(err,relative(J@a,v))
            row.append(a.tocsr())
        out.append(row)
    require('affine embedding '+str(J.shape[1]),err<2e-7,err)
    return out

def singlet_test(G,W,cup,cap,t):
    n=len(W)
    err=0
    for i,(E,F,K) in enumerate(G):
        x=np.exp(-2j*np.pi*float(t)) if not i else 1
        err=max(err,relative(x*E@cup,-K@cup@E.T),
                relative(F@cup@K.conj()/x,-cup@F.T),
                relative(E.T@cap/x,-K.T@cap@E),
                relative(x*F.T@cap@K.conj(),-cap@F),
                relative(K@cup@K.T,cup),relative(K.T@cap@K,cap))
    require('both residue intertwiners '+str(n),err<1e-6,err)
    ids=defaultdict(list)
    for i,w in enumerate(W):ids[tuple(w)].append(i)
    for C in [cup,cap]:
        sig=np.hstack([svd(C[u][:,ids[tuple(-np.array(w))]].toarray(),compute_uv=False) for w,u in ids.items()])
        require('nondegenerate '+str(n)+' pairing',len(sig)==n and sig.min()/sig.max()>1e-9,sig.min()/sig.max())
    A=cup@cap
    err=relative(A,sp.eye(n)*A.diagonal().mean())
    require('cup-cap snake '+str(n),err<1e-4,err)

def swap(n):
    return np.arange(n*n).reshape(n,n).T.ravel()

def shuffle(H,n):
    v=H.tocoo()
    return sp.csr_matrix((v.data,((v.row//n)*n+v.col//n,(v.row%n)*n+v.col%n)),shape=H.shape)

def combine(C,M,H,H1,K,J):
    # C=cup, M=cap with their product the actual leading coefficient.
    n=C.shape[0]
    A=kron(M.T,sp.eye(n))@J
    B=kron(M,sp.eye(n))@J[swap(n)]
    R=shuffle(H,n)
    L=shuffle(H1,n)
    # The first two terms in the simple coefficient vanish separately.
    lerr=snorm(A.T@R)/snorm(A.T@L)
    rerr=snorm(R@B)/snorm(L@B)
    require('two single-cap annihilations for '+str(J.shape[1]),max(lerr,rerr)<2e-7,lerr,rerr)
    Q=A.T@L@B
    X=kron(C,sp.eye(n))
    Y=(X@shuffle(K.T,n)@X)[:,swap(n)]
    Z=J.conj().T@Y@J.conj()
    err=relative(J@Z@J.T,Y)
    require('nonzero simple coefficient, outgoing pair in image',
            err<2e-7 and snorm(Z)*snorm(Q)>0,err,'residue norm before scalar',snorm(Z)*snorm(Q))
    return Z.tocsr(),Q.tocsr()

def split(D):
    B=D.B
    ids=B.idx[(0,0,0,0)]
    A=D.Vscaled(0)
    u,s,v=svd(A[ids][:,ids].toarray())
    mats=[]
    for a in [u[:,0],v[0]*s[0]]:
        mats.append(sp.csr_matrix((a,(ids//27,ids%27)),shape=(27,27)))
    c,m=mats
    assert relative(A,outer(c,m))<1e-9
    return c,m

def outer(C,M):
    return C.reshape((-1,1)).tocsr()@M.reshape((1,-1)).tocsr()

def level(D,kind,check_direct=False):
    J,W,p,gap=daughter(D,kind)
    G=induced_rep(rep(D),J,p)
    H,H1=Rjet(D,D.T+p)
    K,_=Rjet(D,D.T-p)
    C,M=combine(*split(D),H,H1,K,J)
    singlet_test(G,W,C,M,gap)
    if check_direct:
        A,B=jets(D,p,J)
        L,leak=right(J,A,B,27)
        err=relative(outer(C,M),L)
        require('four-leg formula vs full 79 square',max(err,leak)<2e-8,err,leak)
    return J,W,p,G,C,M

def uvjet(D,J,t):
    d=D.b/2
    L,L1=Rjet(D,t-d)
    H,H1=Rjet(D,t+d)
    X,e=left(J,L,H)
    X1=left(J,L1,H,audit=False)[0]+left(J,L,H1,audit=False)[0]
    assert e<1e-8
    return X,X1

def quartet(D,J,t,deriv):
    A,A1=uvjet(D,J,t+D.b/2)
    B,B1=uvjet(D,J,t-D.b/2)
    X,err=right(J,A,B,27)
    assert err<2e-7,err
    if not deriv:return X
    return X,right(J,A1,B,27)[0]+right(J,A,B1,27)[0]

def build_z(D,J,W):
    # UU at c: only the t+b constituent hits a denominator, at 2T/3.
    b=D.B
    x=b.roots[2]
    hi=sp.csr_matrix(b.full(b.numer(x)))
    mid=D.R(D.c)
    A,e=left(J,mid,hi)
    B,f=left(J,D.R(D.c-D.b),mid)
    R,g=right(J,A,B,27)
    assert max(e,f,g)<1e-7
    cols=[];labels=[];row=[];col=[];ret=[];discard=[]
    for k,ids in blocks(W).items():
        U,s,_=svd(R[ids][:,ids].toarray())
        r=np.count_nonzero(s>1e-8)
        ret.extend(s[:r]);discard.extend(s[r:])
        if r:
            row.extend(np.repeat(ids,r));col.extend(np.tile(np.arange(r)+len(labels),len(ids)))
            labels.extend([k]*r)
            cols.extend(U[:,:r].ravel())
    ratio=min(ret)/max(ret)
    tail=max(discard)/max(ret)
    require('residue UU at c rank 3732',len(labels)==3732 and ratio>1e-7 and tail<1e-8,
            'relative gap',ratio,tail)
    return sp.csr_matrix((cols,(row,col)),shape=(len(W)**2,len(labels))),np.array(labels)

def large(D,U):
    J,W,p,G,C,M=U
    E,weights=build_z(D,J,W)
    F=induced_rep(G,E,D.c)
    H,H1=quartet(D,J,D.T+D.c,True)
    K=quartet(D,J,D.T-D.c,False)
    Z,Q=combine(C,M,H,H1,K,E)
    singlet_test(F,weights,Z,Q,D.T-1)
    return E,weights,D.c,F,Z,Q

if __name__=='__main__':
    for w in reversed(couplings()):
        print('omega',mp.nstr(w,16))
        D=Data(w)
        U=level(D,'U',True)
        Y=level(D,'Y')
        Z=large(D,U)
