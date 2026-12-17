"""Test signed local crossing and transport between the two b representatives."""
from fan import *
def test_links(omega):
    print('w',omega)
    D=Data(omega)
    J,W,*_=daughter(D,'U')
    G=induced_rep(rep(D),J,D.b)
    E,Z=build_z(D,J,W)
    S=iso(G,W,G,W,-1)
    U=kron(S,S)@E
    require('sign on both U preserves Z',relative(E@(E.conj().T@U),U)<1e-7,relative(E@(E.conj().T@U),U))
    C=sp.csr_matrix(copair(G,W,float(D.T)).reshape(79,79))
    @cache
    def X(t):return coefficient(D,J,t,False)
    n=79
    for t in (w,d,b,2*w):
        L=(X(t)@kron(IU,C)).tocoo()
        M=sp.csr_matrix((L.data,((L.row%n)*n+L.col%n,(L.row//n)*n+L.col//n)),shape=X(t).shape)
        Y=X(T-t)@kron(C.T,IU)*(-1)**angular(t)
        require('signed crossing at '+str(t),relative(M,Y)<1e-7,relative(M,Y))
    prod=1
    for t in (d,b,b,2*w):
        A=X(t+half)@kron(S,IU)
        B=kron(IU,S)@X(t)
        factor=B.conj().multiply(A).sum()/snorm(B)**2
        err=relative(A,factor*B)
        require('transport at '+str(t),err<1e-7,err,factor)
        prod*=factor
    print('ZZ leading factor t=b to t=T-b',prod)
if __name__=='__main__':
    for omega in reversed(couplings()):test_links(omega)
