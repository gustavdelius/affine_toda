"""Real leading signs from a direct Gamma shift product, 15 Dec 2026 GPT-6, original computation."""
from functools import lru_cache
from itertools import product
from math import sqrt,cos,sin,pi
from cmath import exp,phase
from collections import Counter,defaultdict
p=sqrt(2)+1/3
delta=pi/(3*p)
V=((0,0),)
def sh(X,s=0,k=0):return tuple((m+k,n+s) for m,n in X)
def ref(X):return tuple((-m,-n) for m,n in X[::-1])
def fuse(X,Y):return sh(X,0,1)+sh(Y,0,-1)
def mom(X):return sum(exp(1j*delta*(p*m-n)) for m,n in X)
def angle(X):
    c=sorted(p*m-n for m,n in X)
    return phase(mom(X))/delta
def gap(X,Y):return (2*p+angle(X)-angle(Y))%(6*p)
def key(X):
    c=defaultdict(complex)
    for m,n in X:c[n]+=exp(1j*pi*m/3)
    ix=[j for j,t in c.items() if abs(t)>1.e-6];a,b=min(ix),max(ix)
    def eig(z):
        k=round(2*z.imag/sqrt(3))
        return (round(z.real+k/2),k)
    return tuple(eig(c[j]) for j in range(a,b+1))
@lru_cache(None)
def D(k,n):
    k=k%6
    # Positive ord means pole.
    o=int((k,n) in ((2,1),(4,0),(3,1),(3,0)))-int((k,n) in ((5,1),(1,0),(0,1),(0,0)))
    t=p*k+n
    z=cos(delta*(t-.5));dz=-delta*sin(delta*(t-.5))
    sg=1;count=0
    for y in [p-1/3,2*p-1/3,2*p,3*p]:
        c=cos(delta*(y+.5))
        for a in [z+c,z-c]:
            if abs(a)<1.e-8:count+=1;a=dz
            assert abs(a)>1.e-8
            if a<0:sg*=-1
    assert count==abs(o)
    return o,sg
@lru_cache(None)
def rat(k,n):
    e=0;sg=1
    for i in range(1,n+1) if n>=0 else range(n+1,1):
        s,t=D(k,i);sg*=t;e+=s if n<0 else -s
    return e,sg
def test(X,Y,d=2):
    e=0;sg=1
    for a,b in X:
        for c,h in Y:
            m,i=rat(d+a-c,h-b);e+=m;sg*=i
    return e,sg
def cycles(X,Y):
    Z=fuse(X,Y);P=test(X,Y)
    if P[0]!=0:return None
    for pair in [(Z,X),(Y,Z),(ref(Y),ref(X))]:assert P==test(*pair),(X,Y,pair)
    assert test(Z,Z,0)==test(Z,Z,3)==(0,1)
    return P[1]
# Input shapes and generation shifts from the sample. Test everything on positive leaves.
def build():
    L=[V];sig=[1];look={key(V):0}
    for i,s in [(0,3),(0,2),(0,1),(1,-1),(2,3),(2,-1),(3,3),(3,2),(4,1),(6,3),(6,1),(11,3),(11,1),(12,-1),(13,3),(13,1),(16,3),(16,1),(17,3),(17,1)]:
        X=sh(L[i],s);Y=L[i];Z=fuse(X,Y)
        assert 0<gap(X,Y)<3*p and key(Z)==key(ref(Z)) and key(Z) not in look
        sg=cycles(X,Y)
        assert sg
        look[key(Z)]=len(L);L.append(Z);sig.append(sg)
    return L,sig,look
