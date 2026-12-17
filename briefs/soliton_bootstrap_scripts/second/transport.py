"""Check the half-period matrix separately for U and Z. In a second fusion it squares to 1."""
from nested import *

def parity(G,S):
    n=S.shape[0]
    errors=[relative(S@S,sp.eye(n))]
    for i,(E,F,K) in enumerate(G):
        s=1 if i else -1
        errors.extend([relative(S@E,s*E@S),relative(S@F,s*F@S),relative(S@K,K@S)])
    require('spectral sign and involution '+str(n),max(errors)<1e-6,max(errors))

def test(w):
    print('omega',mp.nstr(w,14))
    D=Data(w)
    J,W,p,G,C,M=level(D,'U')
    gap=D.T-mp.mpf('.5')
    V=copair(G,W,float(gap)).reshape(79,79)
    # A half shift changes the relative spectral ratio by -1. Take S C = V
    # and fix the remaining scalar on the unique top line.
    S=np.linalg.solve(C.toarray().T,V.T).T
    j,=np.flatnonzero((W==[2,2,0,0]).all(axis=1))
    S/=S[j,j]
    outside=(W[:,None,:]!=W[None,:,:]).any(axis=2)
    assert norm(S[outside])/norm(S)<1e-7
    S[outside]=0
    S=sp.csr_matrix(S)
    parity(G,S)
    # Direct first UU singlet. Only the t-b crossing is singular.
    b=D.B
    L=sp.csr_matrix(b.full(b.numer(b.roots[1])))
    H=D.R(gap+D.b);R=D.R(gap)
    A,e=left(J,R,H)
    B,f=left(J,L,R)
    X,g=right(J,A,B,27)
    v=(S@C).reshape((79**2,1)).tocsr()
    v/=snorm(v)
    err=relative(v@(v.conj().T@X),X)
    require('S on first leg gives measured first UU singlet',max(err,e,f,g)<1e-7,err)
    E,weights=build_z(D,J,W)
    F=induced_rep(G,E,D.c)
    Y=kron(S,S)@E
    Z=(E.conj().T@Y).tocsr()
    require('sign preserves UU -> 3732 image',relative(E@Z,Y)<1e-7,relative(E@Z,Y))
    parity(F,Z)
if __name__=='__main__':
    for w in couplings():test(w)
