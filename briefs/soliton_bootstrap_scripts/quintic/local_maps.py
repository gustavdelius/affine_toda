"""Stage 93. Local UU Laurent maps from the physical 27. Positive order is a pole."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'second'))
from nested import *
from large import cross23
from orders import w,b,c,T,count,integer,half
from blocks import seed
import sympy as sy
d=2*T/3
points=(d,T-d,b,T-b)
def val(D,t):
    t=sy.expand(t)
    return mp.mpf(str(t.coeff(w)))*D.w+mp.mpf(str(t.subs(w,0)))
@cache
def info(t):
    roots=[i for i,y in enumerate(seed) if integer(t-y)]
    return (sum(count(t,y) for y in seed),roots[0] if roots else None)
@cache
def scal(D,t):
    # Remove every singular Gamma explicitly, by the signed residue of Gamma at -n.
    def ratio(z,sgn):
        a=sy.expand(z+sgn*t)
        if a.is_Integer and a<=0:
            return sgn*(-1)**int(a)/mp.factorial(-int(a))
        return mp.gamma(val(D,a))

    # D_y = H_(1+y) * alternating pairs. Preserve stage 92's paired truncation.
    # Equivalently substitute the leading factors directly in regular()'s finite product.
    def end(y,n=10,degree=23):
        u=val(D,t)
        terms=[(p+off,sgn,f) for p in (-y,1+y)
               for off,sgn,f in ((0,1,1),(T,1,-1),(T,-1,1),(2*T,-1,-1))]
        r=mp.gamma(val(D,1+y))/ratio(1+y,-1)
        for j in range(n):
            for off,sgn,f in (terms[1:] if j==0 else terms):
                z=2*T*j+off
                # The pair at T-y=0 is normalized with Gamma(1 +/- t).
                # Shift both the numerator and denominator, as in regular().
                if z==0:z=sy.Integer(1)
                r*= (ratio(z,sgn)/mp.gamma(val(D,z)))**f
        a=[(val(D,z),sgn*u,f) for z,sgn,f in terms]
        lg=mp.fsum(coeff(k,n,D.T)*mp.fsum(f*(mp.bernpoly(k+1,z+v)-mp.bernpoly(k+1,z))
                     for z,v,f in a) for k in range(2,degree+1))
        return r*mp.exp(lg)
    return -mp.fprod(map(end,seed))
def vec(D,t):
    i=info(t)[1]
    if i is None:return Rjet(D,val(D,t))
    B=D.B
    x=B.roots[i]
    tau=2j*np.pi
    roots=np.delete(B.roots,i)
    den=tau*x*np.prod(x-roots)
    l=tau/2+sum(tau*x/(x-r) for r in roots)
    def poly(a):
        return sp.csr_matrix(B.full({k:np.einsum('i,iab->ab',a,v) for k,v in B.poly.items()}))
    coef=x**np.arange(5)/den
    return poly(coef),poly(coef*(tau*np.arange(5)-l))
def shape(t):
    factors=(t+b,t,t,t-b)
    f=sum(info(p)[0] for p in factors)
    r=sum(info(p)[1]!=None for p in factors)
    # cancellations required by inversion/vertex bootstrap, audited below
    g=int(t in (d,T-d))
    return f,r,g
def coefficient(D,J,t,verbose=True):
    H,H1=vec(D,t+b)
    M,M1=vec(D,t)
    K,K1=vec(D,t-b)
    A=left(J,M,H,audit=False)[0]
    B=left(J,K,M,audit=False)[0]
    R,err=right(J,A,B,27)
    f,r,g=shape(t)
    if g:
        A1=left(J,M1,H,audit=False)[0]+left(J,M,H1,audit=False)[0]
        B1=left(J,K1,M,audit=False)[0]+left(J,K,M1,audit=False)[0]
        U=right(J,A1,B,27)[0]+right(J,A,B1,27)[0]
        e=snorm(R)/snorm(U)
        require('vanishing raw coefficient at '+str(t),e<1e-8,e,'A,B norms',snorm(A),snorm(B))
        R=U
    else:assert err<5e-7,err
    s=scal(D,t+b)*scal(D,t)**2*scal(D,t-b)
    if verbose:print('UU',t,'scalar,raw,lost,order',f,r,g,f+r-g,'scalar lead',mp.nstr(s,12),'bare norm',snorm(R))
    return R*float(s)
def rankmap(R,W,show=True):
    row=[];col=[];data=[];l=[];high=[];low=[]
    tol=snorm(R)*1e-10
    for wt,i in blocks(W).items():
        u,s,_=svd(R[i][:,i].toarray())
        k=np.sum(s>tol)
        low.extend(s[k:]);high.extend(s[:k])
        if k:
            row.extend(np.repeat(i,k));col.extend(np.tile(np.arange(k)+len(l),len(i)))
            l.extend([wt]*k)
            data.extend(u[:,:k].ravel())
    J=sp.csr_matrix((data,(row,col)),shape=(len(W)**2,len(l)))
    Q=(J.conj().T@R).tocsr()
    if show:print('rank',len(l),'min/max',min(high)/max(high),'tail/max',max(low,default=0)/max(high),'fit',relative(J@Q,R))
    return J,Q,np.array(l)
def near(D,J,t,h):
    u=val(D,t)+h
    H,M,K=D.R(u+D.b),D.R(u),D.R(u-D.b)
    A=left(J,M,H,audit=False)[0]
    B=left(J,K,M,audit=False)[0]
    f,r,g=shape(t)
    return right(J,A,B,27)[0]*complex(scale(D,D.b,u)*h**(f+r-g))
def angular(t):
    p,r,g=shape(t)
    return p+r-g
def explore(omega):
    print('w',omega)
    D=Data(omega)
    J,W,*_=daughter(D,'U')
    for t in dict.fromkeys([c,w]+[u+j*c for u in points for j in [1,0,-1]]):
        A=coefficient(D,J,t)
        rankmap(A,W)
        print('test near',relative(near(D,J,t,mp.mpf('1e-6')),A))
if __name__=='__main__':explore(+mp.e)
