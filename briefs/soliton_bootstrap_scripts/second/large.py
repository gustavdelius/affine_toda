"""Two-sided scaling and unprojected 27 spectator on the Y and Z second singlets."""
from nested import *
from time import perf_counter
from blocks import from_fusions, probe, w as omega, T as strip, period

def test_scalar(D,i,t):
    # Independent prediction from the endpoint cluster, including its sign.
    y=probe(i,from_fusions()[i,2])
    def value(a):
        return mp.mpf(str(a.coeff(omega)))*D.w+mp.mpf(str(a.subs(omega,0)))
    step=mp.mpf(str(period[i]))
    return mp.fprod(mp.sinpi((t+e*step/2+value(u))/(2*D.T))/
                     mp.sinpi((t+e*step/2-value(u))/(2*D.T))
                     for u in y for e in [-1,1])

def cross23(X,H,n):
    # Matrix coordinates (ij,kl) -> (jk,il). Avoid forming I x H x I.
    x=X.tocoo()
    Y=sp.csr_matrix((x.data,((x.row%n)*n+x.col//n,(x.row//n)*n+x.col%n)),shape=X.shape)
    z=(H@Y).tocoo()
    return sp.csr_matrix((z.data,((z.col//n)*n+z.row//n,(z.row%n)*n+z.col%n)),shape=X.shape)

def near(D,U,data,kind):
    E,W,p,G,C,Q=data
    n=27 if kind=='Y' else 79
    J=U[0]
    gap=D.T-(2 if n==27 else 1)
    # A large column of the nontrivial incoming cap, and every output component.
    i,j=np.unravel_index(abs(Q).argmax(),Q.shape)
    seed=E[:,i]@E[:,j].T
    ref=(E@C@E.T)*Q[i,j]
    def mat(t):
        if n==27:return D.R(t)
        A=left(J,D.R(t),D.R(t+D.b),audit=False)[0]
        B=left(J,D.R(t-D.b),D.R(t),audit=False)[0]
        return right(J,A,B,27)[0]
    def center(h):
        M=D.Vscaled(float(h))
        if n==27:return M
        A=left(J,M/float(h),D.R(gap+h+D.b),audit=False)[0]
        B=left(J,D.R(gap+h-D.b),M,audit=False)[0]
        return right(J,A,B,27)[0]
    def factors(t):
        f=D.F if n==27 else lambda u:scale(D,D.b,u)
        return f(t+p)*f(t)**2*f(t-p)
    s0=factors(gap)
    print(kind,'bare scalar at second gap',mp.nstr(s0,10),'column',i,j,'physical s1',
          float(abs(s0))*snorm(C)*snorm(Q))
    errors=[]
    for mag in ('1e-4','1e-5'):
        pair=[]
        for sign in (-1,1):
            h=mp.mpf(mag)*sign
            H=mat(gap+h+p)
            K=mat(gap+h-p)
            A=center(h)
            X=cross23(seed,H,n)
            X=cross23(A@X@A.T,K,n)
            X*=complex(factors(gap+h)/s0/h)
            pair.append(X)
            errors.append(relative(X,ref))
        print(kind,'h',mag,'relative errors -/+, average',*errors[-2:],relative((pair[0]+pair[1])*.5,ref))
    require(kind+' two-sided simple scaling on residue column',
            max(errors[-2:])<.01 and all(7<errors[k]/errors[k+2]<13 for k in (0,1)))

def scatter(D,U,data,kind,t,states=range(27)):
    E,W,p,G,C,Q=data
    J=U[0]
    n=27 if kind=='Y' else 79
    i=4 if n==27 else 3
    d=(D.T-(2 if n==27 else 1))/2
    mats=[]
    factor=1
    for a in [t+d+p/2,t+d-p/2,t-d+p/2,t-d-p/2]:
        if n==27:
            R=D.R(a)
            factor*=D.F(a)
        else:
            R,leak=left(J,D.R(a-D.b/2),D.R(a+D.b/2))
            assert leak<1e-8
            factor*=D.F(a-D.b/2)*D.F(a+D.b/2)
        mats.append(R)
    target=test_scalar(D,i,t)
    # column order P_a,P_b,P_c,P_d,V. Keep spectator input fixed, sum all outputs.
    state=(E@C@E.T).tocoo()
    state.data/=norm(state.data)
    lhs=state.row*n+state.col//n
    initial=sp.csr_matrix((state.data,(state.col%n,lhs)),shape=(n,n**3))
    scale0=complex(factor/target)
    total=0.;worst=0.;start=perf_counter()
    for index in states:
        # X has rows (new spectator, crossed factor) and columns (other three).
        X=mats[0][:,index::27]@initial
        for u,R in enumerate(mats[1:],1):
            a=X.tocoo()
            q=n**(u-1)
            # Insert the crossed factor immediately before the existing suffix.
            row=((a.col//q)%n)*27+a.row//n
            col=((a.col//(q*n))*n+a.row%n)*q+a.col%q
            B=sp.csr_matrix((a.data,(row,col)),shape=(n*27,n**3))
            X=R@B
        # Compare the entire returned tensor, including all off-diagonal spectator components.
        diff=X*scale0-sp.csr_matrix((state.data,(index*n+state.row//n,(state.row%n)*n*n+state.col)),shape=X.shape)
        err=snorm(diff)
        worst=max(worst,err);total+=err**2
        if index in [0,12,26]:print(kind,'spectator',index,'error',err,'elapsed',round(perf_counter()-start,2))
    require(kind+'2 x V full output',worst<1e-6,'states',len(states),'worst',worst,'relative',np.sqrt(total/len(states)))

def suite(w,quick=False):
    print('omega',mp.nstr(w,14))
    D=Data(w)
    U=level(D,'U',True)
    for kind in ('Y','Z'):
        obj=level(D,'Y') if kind=='Y' else large(D,U)
        scatter(D,U,obj,kind,samples()[1],range(1) if quick else range(27))
        if not quick:near(D,U,obj,kind)
if __name__=='__main__':
    for w in reversed(couplings()):suite(w)
