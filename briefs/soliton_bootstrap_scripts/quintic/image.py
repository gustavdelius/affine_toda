"""Quintic at 2T/3. Identify the middle affine module and certify the ranks."""
from local_maps import *
u=(2,2,0,0)
z=(4,2,2,0)
def group(W):
    D=defaultdict(list)
    for i,v in enumerate(W):D[tuple(v)].append(i)
    return {k:np.array(v) for k,v in D.items()}
def iso(G,W,P,L,sign=1):
    # Solve P_i B = B G_i with weight restrictions. Fix highest state.
    n=len(W)
    keep=np.flatnonzero((L[:,None,:]==W[None,:,:]).all(axis=-1))
    eye=sp.eye(n)
    rows=[]
    for i,(g,p) in enumerate(zip(G,P)):
        for a,b0 in zip(g[:2],p[:2]):
            row=(kron(b0,eye)-(sign if i==0 else 1)*kron(eye,a.T))[:,keep]
            rows.append(row[np.diff(row.indptr)>0])
    s,v=svd(sp.vstack(rows).toarray(),full_matrices=False)[1:]
    B=np.zeros((n,n),complex)
    B.flat[keep]=v[-1].conj()
    B/=B[group(L)[u][0],group(W)[u][0]]
    require('unique affine identification of 79, sign '+str(sign),
            s[-1]<2e-8 and s[-2]>1e-3 and np.linalg.cond(B)<1e4,s[-2:],np.linalg.cond(B))
    return sp.csr_matrix(B)
def actions(G,gap):
    eye=sp.eye(79)
    for i,(a,f,k) in enumerate(G):
        x=np.exp(-1j*np.pi*float(gap)) if i==0 else 1
        yield x*kron(a,eye)+kron(k,a)/x
        yield kron(f,k.conj())/x+x*kron(eye,f)
def orbit(ops,W,highest,label):
    # Propagate orthonormal weight bases under all ten Chevalley matrices.
    # New fronts are orthogonalized twice to prevent contamination.
    idx=group(W)
    assert len(idx[highest])==1
    edges=defaultdict(list)
    for A in ops:
        C=A.tocoo()
        shifts=np.unique(W[C.row]-W[C.col],axis=0)
        assert len(shifts)==1
        for wt,ids in idx.items():
            dst=tuple(wt+shifts[0])
            if dst in idx:
                M=A[idx[dst]][:,ids].toarray()
                if norm(M)>1e-9:edges[wt].append((dst,M))
    basis={highest:np.ones((1,1),complex)}
    front=basis.copy()
    worst=1.
    while front:
        cand=defaultdict(list)
        for v,U in front.items():
            for h,M in edges[v]:
                if h not in basis or basis[h].shape[1]<len(idx[h]):cand[h].append(M@U)
        front={}
        for h,P in cand.items():
            X=np.hstack(P)
            Q=basis.get(h,np.empty((len(idx[h]),0)))
            for _ in range(2):X-=Q@(Q.conj().T@X)
            L,s,_=svd(X,full_matrices=False)
            r=np.count_nonzero(s>1e-7)
            if r:
                worst=min(worst,s[r-1])
                front[h]=L[:,:r]
                basis[h]=np.hstack([Q,L[:,:r]])
    rank=sum(U.shape[1] for U in basis.values())
    require(label,rank==len(W),rank,'weakest added direction',worst)
def unit(n,i,j):
    return sp.csr_matrix(([1.],([i],[j])),shape=(n,n))
def resolve(D,J,W,G,E,Z,A):
    L,Q,weights=rankmap(A,W)
    assert len(weights)==79
    P=induced_rep(G,L,2*D.T/3)
    B=iso(G,W,P,weights)
    L=(L@B).tocsr()
    Q=(L.conj().T@A)
    inv=np.linalg.inv(B.toarray())
    Q=sp.csr_matrix(inv@inv.conj().T)@Q
    err=max(max(relative(X@L,L@Y),relative(Q@Yin,Y@Q))
            for X,Yin,Y in zip(actions(G,2*D.T/3),actions(G,-2*D.T/3),
                                [m for row in G for m in row[:2]]))
    require('both self triangle maps',max(err,relative(L@Q,A))<2e-7,err)
    return L,Q.tocsr()
def image(D,J,W,G,E,Z,H,A,K):
    L,Q=resolve(D,J,W,G,E,Z,A)
    # R^t = (E^t x E^t) H^t_23 (Q^t x Q^t)
    def rt(B):
        X=cross23(Q.T@B@Q,H.T,79)
        return E.T@X@E
    i=group(W)[u][0]
    top=unit(79,i,i)
    j=group(Z)[z][0]
    v=E[:,j].reshape((79,79)).tocsr()
    out=rt(v.conj())
    ratio=snorm(rt(top))/snorm(out)
    require('top covector killed, Z dual nonzero',ratio<1e-7,ratio,snorm(out))
    left=cross23(L@v@L.T,K,79)
    M=E.conj().T@left@E.conj()
    e=relative(E@M@E.T,left)
    require('left survives on Z top and lands inside both images',snorm(M)>0 and e<1e-7,e,snorm(M))
    print("horizontal top contraction (G I)",out.multiply(M).sum())
    i,k=np.unravel_index(abs(out).argmax(),out.shape)
    # A weight z seed. The intermediate E-sector has multiplicity one here.
    X=cross23(E[:,i]@E[:,k].T,H,79)
    mid=Q@X@Q.T
    raw=cross23(A@X@A.T,K,79)
    pred=left*out[i,k]
    err=relative(raw,pred)
    require('quintic full column vs affine factorisation',max(err,relative(mid,v*out[i,k]))<2e-7,
            (i,k),err,'physical norm',snorm(raw))
    a,l=np.unravel_index(abs(M).argmax(),M.shape)
    print('example t coefficient', (a,l,i,k),M[a,l]*out[i,k])
    # Algebraic dual of the quotient, inside the dual of U(-c/2) x U(c/2).
    # Restrict transpose operators to ker E^t, checking invariance separately.
    ib=blocks(W);iz=group(Z)
    rr=[];cc=[];vv=[];labels=[]
    for key,rows in ib.items():
        B0=E[rows][:,iz.get(key,[])].toarray()
        N=svd(B0,full_matrices=True)[0][:,B0.shape[1]:].conj()
        n=N.shape[1]
        rr.extend(np.repeat(rows,n));cc.extend(np.tile(len(labels)+np.arange(n),len(rows)))
        vv.extend(N.ravel());labels.extend([key]*n)
    N=sp.csr_matrix((vv,(rr,cc)),shape=(79**2,len(labels)))
    F=induced_rep(G,E,D.c)
    ops=[X for row in F for X in row[:2]]
    orbit(ops,Z,z,'cyclic Z')
    orbit([X.T.tocsr() for X in ops],Z,z,'cyclic dual Z')
    acts=[]
    leaks=[]
    for op in actions(G,D.c):
        X=op.T@N
        Y=N.conj().T@X
        leaks.append(relative(N@Y,X))
        acts.append(Y.tocsr())
    require('annihilator invariant',max(leaks)<2e-7,max(leaks))
    orbit(acts,np.array(labels),tuple(2*np.array(u)),'cyclic annihilator')
    return L,Q,i,k
def run(omega):
    print('w',omega)
    D=Data(omega)
    J,W,*_=daughter(D,'U')
    G=induced_rep(rep(D),J,D.b)
    E,Z=build_z(D,J,W)
    H,A,K=[coefficient(D,J,t) for t in (d+c,d,b)]
    image(D,J,W,G,E,Z,H,A,K)
if __name__=='__main__':
    for x in reversed(couplings()):run(x)
