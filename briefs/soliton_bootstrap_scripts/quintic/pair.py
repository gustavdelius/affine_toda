"""Second quintic. Identify both intermediate 378s and both VY presentations of Z."""
from other import *
def affine(G,t):
    a=np.exp(2j*np.pi*float(t))
    return [(a*e,f/a,k) if i==0 else (e,f,k) for i,(e,f,k) in enumerate(G)]
def chevs(G):
    return [op for tri in G for op in tri[:2]]
def joint(G,H):
    X=sp.eye(G[0][0].shape[0]);Y=sp.eye(H[0][0].shape[0])
    return [m for (E,F,K),(a,h,j) in zip(G,H)
            for m in (kron(E,Y)+kron(K,a),kron(F,j.conj())+kron(X,h))]
def shifts(op,W):
    j=op.tocoo()
    return W[j.row[0]]-W[j.col[0]]
def align(G,W,H,P,top):
    # Extend the highest vector under all ten affine generators. Keep the
    # source columns orthonormal, and transport the very same combinations.
    A,B=group(W),group(P)
    assert {k:len(v) for k,v in A.items()}=={k:len(v) for k,v in B.items()}
    assert len(A[top])==1
    ed=defaultdict(list)
    for g,h in zip(G,H):
        shift=shifts(g,W)
        for a,u in A.items():
            dst=tuple(a+shift)
            if dst in A:
                ed[dst].append((a,g[A[dst]][:,u].toarray(),h[B[dst]][:,B[a]].toarray()))
    base={top:(np.ones((1,1)),np.ones((1,1)))}
    while True:
        new={}
        for key,ids in A.items():
            u,v=base.get(key,(np.empty((len(ids),0)),np.empty((len(ids),0))))
            if u.shape[1]==len(ids):continue
            pairs=[(a@base[j][0],h@base[j][1]) for j,a,h in ed[key] if j in base]
            if not pairs:continue
            X,Y=map(np.hstack,zip(*pairs))
            ux=u.conj().T@X
            L,s,R=svd(X-u@ux,full_matrices=False)
            rank=np.sum(s>1e-7)
            if rank:
                V=(Y-v@ux)@R[:rank].conj().T/s[:rank]
                new[key]=(np.hstack((u,L[:,:rank])),np.hstack((v,V)))
        if not new:break
        base.update(new)
    assert sum(x.shape[1] for x,_ in base.values())==len(W)
    rows=[];cols=[];data=[];svals=[]
    for key,(u,v) in base.items():
        M=v@u.conj().T
        svals.extend(svd(M,compute_uv=False))
        rows.extend(np.repeat(B[key],len(u)))
        cols.extend(np.tile(A[key],len(u)))
        data.extend(M.ravel())
    M=sp.csr_matrix((data,(rows,cols)),shape=(len(W),len(W)))
    e=max(relative(h@M,M@g) for g,h in zip(G,H))
    require('affine alignment '+str(len(W)),e<1e-6 and min(svals)/max(svals)>1e-9,
            e,'condition',max(svals)/min(svals))
    return M
def match(A,G,W,top,H,L):
    outer=ordered(L[0],L[1])
    inner=ordered(L[1],L[0])
    r=[];c1=[];v=[];P=[]
    tol=snorm(A)*1e-10
    for key,idx in outer.items():
        u,s,_=svd(A[idx][:,inner[key]].toarray())
        n=np.sum(s>tol)
        if n:
            r.extend(np.repeat(idx,n));c1.extend(np.tile(len(P)+np.arange(n),len(idx)))
            v.extend(u[:,:n].ravel());P.extend([key]*n)
    J=sp.csr_matrix((v,(r,c1)),shape=(A.shape[0],len(P)))
    sub=[(J.conj().T@h@J).tocsr() for h in H]
    err=max(relative(J@x,h@J) for h,x in zip(H,sub))
    require('affine submodule '+str(len(P)),err<5e-7,err)
    M=align(chevs(G),W,sub,np.array(P),top)
    return (J@M).tocsr()
def pair(D,F,Y,G,Z,O):
    Y0=induced_rep(rep(D),F,D.w)
    V=rep(D)
    v=D.B.W
    gamma=w+sy.Rational(1,4)
    beta=5*w/2+sy.Rational(1,4)
    mid=[];end=[]
    for ext,t in [(False,gamma+beta),(True,3*w/2)]:
        hi,lo=t+w/2,t-w/2
        f=float(scal(D,hi)*scal(D,lo))
        H,L=vec(D,hi)[0],vec(D,lo)[0]
        A=left(F,L,H)[0]*f
        B=(kron(F,I).conj().T@kron(I,L)@(kron(H,I)@kron(I,F)))*f
        # First output is V(-w),Y(w/2) for an external Z.
        delta,eps=(w/2,w) if ext else (gamma,beta)
        for X,side in [(A,1),(B,-1)]:
            WY=[v,Y] if side==1 else [Y,v]
            reps=[affine(V,-side*val(D,eps)),affine(Y0,side*val(D,delta))]
            acts=joint(*(reps if side==1 else reps[::-1]))
            print('YV angle',t,'orientation',side)
            if ext:
                M=match(X,G,Z,z,acts,WY);end.append(M)
            else:
                src=affine(Y0,-side*.25)
                M=match(X,src,Y,(3,1,1,1),acts,WY)
                wrong=max(relative(a@M,M@g) for a,g in zip(acts,chevs(Y0)))
                require('reject midpoint for individual Y',wrong>.1,wrong)
                mid.append(X)
    return mid,end
def runpair(omega):
    print('w',omega)
    D=Data(omega)
    J,W,*_=daughter(D,'U')
    G=induced_rep(rep(D),J,D.b)
    E,Z=build_z(D,J,W)
    O=induced_rep(G,E,D.c)
    F,Y,*_=daughter(D,'Y')
    mid,end=pair(D,F,Y,O,Z,E)
    return D,J,E,F,mid,end
if __name__=='__main__':
    for x in reversed(couplings()):runpair(x)
