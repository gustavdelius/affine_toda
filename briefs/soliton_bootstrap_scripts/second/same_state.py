"""V1 x V1 at t=1, resolved on all four 27 legs before taking the Laurent coefficient."""
from large import cross23
from nested import *
from vector import target22
from orders import count
from blocks import seed, T as strip

def run(w):
    print('omega',mp.nstr(w,14))
    D=Data(w)
    p=D.T-1
    n=27
    # First line from the action, second line from the vector-braid numerator.
    C1=sp.csr_matrix(copair(rep(D),D.B.W,float(p)).reshape(n,n))
    C2,M=split(D)
    X=outer(C1,C1)
    H,H1=Rjet(D)
    R,R1=Rjet(D,mp.mpf(1))
    K,K1=Rjet(D,2-D.T)
    require('R(1) regularity in angular units',relative(R,sp.eye(729))<1e-9,relative(R,sp.eye(729)))
    # The outer pair left by the annihilating middle cap.
    B=C1@M@C1
    q=(C2.conj().multiply(B)).sum()
    require('annihilating middle pair leaves nonzero V2 line',abs(q)>1e-8 and relative(B,q*C2)<1e-9,
            'overlap modulus',abs(q),'relative residual',relative(B,q*C2))
    x=cross23(X,H,n)
    y=cross23(X,H1,n)
    a=R@x@R.T
    a1=R@y@R.T+R1@x@R.T+R@x@R1.T
    leading=cross23(a,K,n)
    finite=cross23(a,K1,n)+cross23(a1,K,n)
    # The singular normalized term vanishes, since the last braid kills the
    # outgoing crossing cup at the opposite parameter.
    leak=snorm(leading)/snorm(finite)
    require('apparent double pole cancels',leak<1e-8,leak)
    targs=[strip,1,1,2-strip]
    counts=[sum(count(t,y) for y in seed) for t in targs]
    assert counts==[-1,1,1,0],counts
    def ff(h):
        return h*D.F(D.T+h)*D.F(1+h)**2*D.F(2-D.T+h)
    h=mp.mpf('1e-15')
    mult=(ff(h)+ff(-h))/2
    cds=h*(target22(D,1+h)-target22(D,1-h))/2
    err=relative(finite*complex(mult),X*complex(cds))
    require('V1 x V1 Laurent coefficient versus CDS, entire output',err<1e-7,
            'relative',err,'-i Res_theta',mp.nstr(cds*mp.pi/D.T,14))
    for mag in ['1e-4','1e-5']:
        both=[]
        for a in [-1,1]:
            h=a*mp.mpf(mag)
            R=D.R(1+h)
            Z=cross23(X,D.Vscaled(float(h)),n)
            Z=cross23(R@Z@R.T,D.R(2-D.T+h),n)
            both.append(Z*complex(ff(h)/h))
        ref=X*complex(cds)
        errors=[relative(v,ref) for v in both]
        print('V1 x V1 h',mag,'errors -/+, even mean',*errors,relative(sum(both)*.5,ref))
        if mag=='1e-4':before=errors
    require('V1 x V1 simple scaling before projecting',max(errors)<1e-3 and all(8<a/b<12 for a,b in zip(before,errors)))
if __name__=='__main__':
    for w in couplings():run(w)
