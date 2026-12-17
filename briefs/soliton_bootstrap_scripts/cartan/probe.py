"""Probe support and first-level orientation identity in centered singlet coordinates."""
from cartan import *
from integral import lifts
import numpy as np
def test(q,fold,w):
    A=lifts(q)
    C=1/(2*q.e) if fold else (w+1)/2
    val=lambda x:w/2*x[0]+C*x[1]
    T=val(q.T)
    phi=np.arange(1,41)*np.pi/T
    def ev(d):return sum((m*np.exp(1j*phi*val(i)) for i,m in d.items()),start=np.zeros_like(phi,dtype=complex))
    n=ev(q.N(q.V,q.V))
    nz=np.array([s%2 if q.g in 'BC' else s%6 in [1,5] for s in range(1,41)],dtype=bool)
    assert np.all(abs(n[nz])>1.e-8)
    for j in q.I:
        z=ev(q.N(q.V,j))
        assert np.max(abs((z-n*ev(A[j]))[nz]))<1e-9
        m=sum((p*np.cos(phi*(val(r)+.5)) for r,p in q.sol(q.V,j).items()),start=np.zeros_like(phi))
        m[1::2]=0  # even spins cancel between numerator and denominator
        assert np.max(abs(m+z.imag*np.sin((w/2+.5)*phi)))<1e-9
        assert np.max(abs(m[~nz]))<1e-9
    assert np.min(abs(n[nz]*np.sin((w/2+.5)*phi[nz])))>1e-10
for name in names():
    q=Diagram(name)
    for fold,w in product([False,True],[np.sqrt(17),np.sqrt(23)]):test(q,fold,w)
    print('PASS',name,'single V probe, spins 1-40 U,W at both couplings')

# t measured in units a=w/2,c=1/4 for F4, all offsets integral in these units
q=Diagram('F4');T=q.T;A=lifts(q);U=A[1]
B=(3,1)  # b/2 with b=3w+1/2
half=(0,2);unit=(0,4)
V=X(O)
def diff(s):return combine(V,neg(X(s)))
def shift(u,P):return times(X(u),P)
def opp(P):return Counter({scale(-1,x):p for x,p in P.items()})
def E(r):
    return combine(shift(sub(B,scale(r,half)),U),neg(X(scale(2,B))))
def strip(r):
    return X(*(scale(j,half) for j in range(r)))
for r in range(1,24):
    Pu=shift(sub(B,scale(r,half)),strip(r))
    Mu=shift(scale(-1,B),strip(r))
    assert E(r)==combine(V,times(diff(half),Pu,U))
    assert opp(E(r))==combine(V,neg(times(diff(half),Mu,U)))
    assert combine(E(r),neg(opp(E(r))))==times(diff(half),U,combine(Pu,Mu))

assert shift(half,E(1))==combine(V,X(scale(2,B)),neg(X(add(scale(2,B),half))))
# In centered singlet classes V_B = D_{(b+1/2)/2} U_B modulo annihilation.
# Multiply by E and check without dividing by any trig factor.
J=(3,2)
def reduce(P):
    out=Counter()
    for x,p in P.items():
        k=x[0]//T[0]
        out[sub(x,scale(k,T))]+=(-1 if k%2 else 1)*p
    return combine(out)
assert reduce(shift(half,E(1)))==reduce(shift(scale(-1,half),opp(E(1))))
assert reduce(shift((6,1),diff(unit)))==reduce(times(X((6,2)),diff(half),D(J),U))
print('PASS all signed F4 orientation decompositions r=1..23 and r=1 identity in fixed frame')
