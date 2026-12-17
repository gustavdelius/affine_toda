"""Check both constructions directly, off all pole loci and near b."""
from route import *
def samples_zz(omega):
    D,J,E,F,mid,end=runpair(omega)
    L,M=end
    i,k=879,96
    seed=E[:,i]@E[:,k].T
    src=M[:,i]@L[:,k].T
    C=kron(I,F);R=kron(F,I)
    def uu(t):
        P=left(J,D.R(t),D.R(t+D.b))[0]
        Q=left(J,D.R(t-D.b),D.R(t))[0]
        return right(J,P,Q,27)[0]*complex(scale(D,D.b,t))
    def S(t):return D.R(t)*complex(D.F(t))
    for u in [mp.mpc('.175','.219'),mp.mpc('-.21','-.139'),D.b+mp.mpf('1e-4'),D.b-mp.mpf('1e-4')]:
        h=u-D.b
        U=uu(u)
        out=cross23(U@cross23(seed,uu(u+D.c),79)@U.T,uu(u-D.c),79)
        Z=E.conj().T@out@E.conj()
        low=S(u);high=S(u+D.w)
        A=left(F,low,high)[0]
        B=kron(F,I).conj().T@kron(I,low)@(kron(high,I)@kron(I,F))
        X=bridge(src,S(u+2*D.w))
        X=bridge(C@(A@X@B.T)@R.T,low)
        W=S(u-D.w)
        X=kron(I,W)@X@kron(W,I).T
        X=bridge(X,S(u-2*D.w))
        target=C@(L@Z@M.T)@R.T
        print('t',mp.nstr(u,10),'UU leak',relative(E@Z@E.T,out),
                'ratio',target.conj().multiply(X).sum()/snorm(target)**2,
                'plus',relative(X,target),'minus',relative(X,-target))
if __name__=='__main__':
    for x in reversed(couplings()):samples_zz(x)
