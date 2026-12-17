"""Local identities for the complete ZUVUZ Coleman-Thun contraction."""
from image import *
IU=sp.eye(79,format='csr')
r=b/2-c
p=d+b/2
y=d-b/2
def mixed(D,J,t,uv):
    M,N=vec(D,t-b/2)
    H,H1=vec(D,t+b/2)
    src,dst=kron(J,I),kron(I,J)
    if not uv:src,dst=dst,src
    f=(lambda A:kron(A,I)) if uv else (lambda A:kron(I,A))
    g=(lambda A:kron(I,A)) if uv else (lambda A:kron(A,I))
    R=f(M)@(g(H)@src)
    raw=sum(info(j)[0]+int(info(j)[1]!=None) for j in (t-b/2,t+b/2))
    if t==p:
        S=f(N)@(g(H)@src)+f(M)@(g(H1)@src)
        err=snorm(R)/snorm(S)
        require('UV removable contact '+str(uv),err<1e-7,err)
        R=S
        raw-=1
    X=dst.conj().T@R
    err=relative(dst@X,R)
    require('mixed '+str(t)+' UV='+str(uv),raw==int(t in (y,y-half)) and err<2e-7,err)
    return (X*float(scal(D,t-b/2)*scal(D,t+b/2))).tocsr()

def crossing(G,W,D,H,R):
    # (R x 1)(1 x C)= -(1 x H)(C x 1), compare all 79^4 components.
    C=sp.csr_matrix(copair(G,W,float(D.T)).reshape(79,79))
    L=(R@kron(IU,C)).tocoo() # (ab;ic) -> (bc;ai)
    n=79
    X=sp.csr_matrix((L.data,((L.row%n)*n+L.col%n,(L.row//n)*n+L.col//n)),shape=H.shape)
    Y=H@kron(C.T,IU)
    require('crossed Z1 vs full H, including minus',relative(X,-Y)<2e-7,relative(X,-Y),relative(X,Y))
def test(omega):
    print('w',omega)
    D=Data(omega)
    J,W,*_=daughter(D,'U')
    G=induced_rep(rep(D),J,D.b)
    E,Z=build_z(D,J,W)
    H,A,K,N,R=[coefficient(D,J,t) for t in [d+c,d,b,c,w]]
    crossing(G,W,D,H,R)
    # The shifted simple image really is the sign translate with one evaluation shifted.
    S=iso(G,W,G,W,-1)
    # S^2=1, so use the actual inverse on the ambient pair.
    err=relative(E@(E.conj().T@(kron(S,IU)@R)),kron(S,IU)@R)
    require('UU(w) image after sign on first leg',max(err,relative(S@S,IU))<1e-7,err)
    for X,n in [(R,3732),(K,729),(H,6241)]:
        B,_,_=rankmap(X,W)
        require('local rank '+str(n),B.shape[1]==n)
    # K from the VV box at b.
    g=J.conj().T@vec(D,b)[0]*float(scal(D,b))
    X=D.R(2*D.b)*float(mp.re(D.F(2*D.b)))
    zero=D.R(0)*complex(D.F(0))
    require('VV zero rapidity -I',relative(zero,-sp.eye(729))<1e-8)
    U=left(J,vec(D,b)[0]*float(scal(D,b)),X)[0]
    V=left(J,zero,vec(D,b)[0]*float(scal(D,b)))[0]
    require('two parts of VV box',relative(V,-kron(I,g)@kron(J,I))<1e-7,
            relative(V,-kron(I,g)@kron(J,I)))
    box=right(J,U,V,27)[0]
    require('box yields entire K',relative(box,K)<1e-7,relative(box,K))
    for a in [True,False]:
        P=mixed(D,J,p,a)
        Y=mixed(D,J,y,a)
        M=mixed(D,J,r,not a)
        # Split one leg of A before crossing. Slide the outgoing
        # merger g past the residue Y and move the regular r swap inside.
        if a:
            X=kron(I,Y)@(kron(P,I)@kron(IU,J))
            err=relative(X,kron(J,IU)@A)
            L=kron(g,IU)@kron(I,Y)
            B=N@(kron(IU,g)@kron(M,I))
        else:
            X=kron(Y,I)@(kron(I,P)@kron(J,IU))
            err=relative(X,kron(IU,J)@A)
            L=kron(IU,g)@kron(Y,I)
            B=N@(kron(g,IU)@kron(I,M))
        require('split self residue '+str(a),err<1e-7,err)
        require('outgoing recoupling '+str(a),relative(L,B)<1e-7,relative(L,B))
if __name__=='__main__':
    for x in reversed(couplings()):test(x)
