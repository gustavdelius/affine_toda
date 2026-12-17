"""The shifted UV contact of the crossed fans, and local inputs at b."""
from fan import *
def ordered(W,V):
    return group((W[:,None,:]+V[None,:,:]).reshape(-1,4))
def compare(X,W,V,target,label,reference=None):
    outs=ordered(V,W);ins=ordered(W,V)
    scale0=snorm(X)
    keep=[];tail=[];loss=[]
    for k,isrc in ins.items():
        def factor(Y):
            M=Y[outs[k]][:,isrc].toarray()
            L,s,_=svd(M,full_matrices=False)
            n=np.count_nonzero(s/scale0>1e-10)
            return L[:,:n],s[:n],s[n:]
        L,a,l=factor(X)
        keep.extend(a);tail.extend(l)
        if reference is not None:
            R,_,_=factor(reference*(scale0/snorm(reference)))
            loss.append(norm(L-R@(R.conj().T@L)))
    err=max(loss,default=0.)
    require(label,len(keep)==target and err<2e-7,len(keep),'min/max',min(keep)/max(keep),
            'tail/max',max(tail,default=0.)/max(keep),'image error',err)
def run(omega):
    D=Data(omega)
    J,W,*_=daughter(D,'U')
    F,V,*_=daughter(D,'Y')
    G=induced_rep(rep(D),J,D.b)
    S=iso(G,W,G,W,-1)
    for uv in [True,False]:
        A=mixed(D,J,y,uv)
        B=mixed(D,J,y-half,uv)
        P=kron(I,S) if uv else kron(S,I)
        X=P@B
        Y=P@P@A
        compare(X,*((W,D.B.W) if uv else (D.B.W,W)),378,'direct UV shifted and ground after sign',A)
        require('invert sign',relative(Y,A)<2e-7,relative(Y,A))
    for t,n in [(3*w/2,3732),(7*w/2+half,378)]:
        # Exactly one raw VV denominator. The two incoming orientations.
        lo,hi=t-w/2,t+w/2
        assert sum(info(i)[0]+int(info(i)[1]!=None) for i in (lo,hi))==1
        L,H=vec(D,lo)[0],vec(D,hi)[0]
        A,err=left(F,L,H)
        U=kron(I,L)@(kron(H,I)@kron(I,F))
        B=kron(F,I).conj().T@U
        assert max(err,relative(kron(F,I)@B,U))<1e-7
        compare(A,V,D.B.W,n,'YV at '+str(t))
        compare(B,D.B.W,V,n,'VY at '+str(t))
    for t in [half,5*w+1,5*w+half]:
        assert info(t)==(0,None)
        A=vec(D,t)[0]
        compare(A,D.B.W,D.B.W,729,'VV regular at '+str(t))
    # At zero, take the derivative needed after cancelling h R_VV(b+h).
    H,H1=vec(D,b)
    M,M1=vec(D,sy.Integer(0))
    K,K1=vec(D,-b)
    comp=lambda X,Y:left(J,X,Y,audit=False)[0]
    A,B=comp(M,H),comp(K,M)
    R=right(J,A,B,27)[0]
    A1=comp(M1,H)+comp(M,H1)
    B1=comp(K1,M)+comp(K,M1)
    X=right(J,A1,B,27)[0]+right(J,A,B1,27)[0]
    # F(0)^2 F(b) F(-b) = 1 by unitarity.
    err=relative(X,-sp.eye(6241))
    require('UU(0)=-I, no leftover pole',max(snorm(R)/snorm(X),err)<1e-7,snorm(R)/snorm(X),err)
if __name__=='__main__':
    for x in reversed(couplings()):
        print('w',x)
        run(x)
