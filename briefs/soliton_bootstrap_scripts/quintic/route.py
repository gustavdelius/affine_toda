"""Compare the b coefficient through UU and mixed YV/VY on the same input."""
from pair import *
def bridge(X,H):
    # 27 middle legs. Outer spaces need not have dimension 27.
    m,n=X.shape[0]//27,27
    a=X.tocoo()
    u=sp.csr_matrix((a.data,((a.row%n)*n+a.col//m,(a.row//n)*m+a.col%m)),shape=(n*n,m*m))
    u=(H@u).tocoo()
    return sp.csr_matrix((u.data,((u.col//m)*n+u.row//n,(u.row%n)*m+u.col%m)),shape=X.shape)
def compare_routes(omega):
    D,J,E,F,mid,end=runpair(omega)
    L,M=end
    A,B=mid
    H,P,K=[coefficient(D,J,t) for t in (d,b,b-c)]
    i,k=879,96
    seed=E[:,i]@E[:,k].T
    U=cross23(seed,H,79)
    V=cross23(P@U@P.T,K,79)
    ZZ=E.conj().T@V@E.conj()
    assert relative(E@ZZ@E.T,V)<1e-7
    target=L@ZZ@M.T
    print('UU norm',snorm(ZZ),'target',snorm(target))
    def S(t):return vec(D,t)[0]*float(scal(D,t))
    # YV x VY -> VY x YV, then resolve the central YY crossing on four Vs.
    beta=5*w/2+sy.Rational(1,4)
    X=bridge(M[:,i]@L[:,k].T,S(2*beta))
    X=A@X@B.T
    C=kron(I,F);R=kron(F,I)
    X=bridge(C@X@R.T,S(b))
    W=S(T-d)
    X=kron(I,W)@X@kron(W,I).T
    X=bridge(X,S(c))
    Y=C@target@R.T
    err=relative(X,Y)
    print('ratio',Y.conj().multiply(X).sum()/snorm(Y)**2)
    require('all six-vector outputs at b including phase',err<1e-6,err,'wrong sign',relative(X,-Y))
if __name__=='__main__':
    for x in reversed(couplings()):compare_routes(x)
