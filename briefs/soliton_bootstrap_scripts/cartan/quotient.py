"""A three-position, one-lowering calculation, plus phase and Gamma checks."""
import sympy as s
from cartan import *
import numpy as np
from scipy.special import loggamma
p,x,y,z=s.symbols('p x y z')
def chk(a,b):
    for t in s.Matrix(a-b):
        assert s.cancel(t)==0,t
def R(t):return s.Matrix([[1-p*t,t],[t,1-t/p]])
def cable(x,y):return s.diag(R(x),1)*s.diag(1,R(y))
def B(t):return p*(1-t)/(p*p-t)
pi=s.Matrix([[0,0,0],[-p,1,0]])
po=s.Matrix([[0,0,0],[0,-p,1]])
M=po*cable(x,y)
assert s.cancel(M[1,2]-(1-y*(p+1/p-x)))==0
F=lambda b:(1-p*b)/(1-b/p)
assert s.cancel(F(p+1/p-1/y)-p*p*F(y))==0
chk(R(B(z))*R(B(1/z)),s.eye(2))
chk(R(B(1)),s.eye(2))
chk(po*cable(B(p*z),B(z/p)),(1-p*z)/(p-z)*pi)
print('PASS two adjacent normalized braids on single lowering, functional equation, quotient scalar and unitarity')

w=np.sqrt(17)
t=.113-.372j
def sine(a,t,s=1):return np.sin(np.pi*(a+t)/s)/np.sin(np.pi*(a-t)/s)
def gammaK(y,T,t,m):
    # D_y(u)/D_y(u+1) from log-Gamma, alternating endpoint of half weight
    u=t+(T-1)/2
    def ratio(b):
        return loggamma(b+u)-loggamma(b-u)-loggamma(b+u+1)+loggamma(b-u-1)
    k=np.arange(1,m+1,dtype=float)
    sign=(-1)**k;sign[-1]/=2
    return np.exp(ratio(1+y)+sum(sign*(ratio(k*T-y)+ratio(k*T+1+y))))
def test(q,fold,gg):
    C=1/(2*q.e) if fold else (w+1)/2
    val=lambda x:w/2*x[0]+C*x[1]
    T=val(q.T)
    err=0; ek=0
    for i in q.I:
        d=q.d[i]
        h=1/d if fold else 1
        P=(-np.exp(np.pi*1j*w))**d
        Z=-np.exp(2j*np.pi*t/h)
        target=(1-P*Z)/(P-Z)
        vp=np.prod([sine(w/2+r*C,t) for r in range(1-d,d,2)])
        err=max(err,abs(target-vp),abs(target-sine(val(q.ai[i]),t,h)))
        if not gg:continue
        for j in q.I:
            raw=[val(r) for r in q.sol(i,j).elements()]
            reduced=[val(r) for r in (q.Wleg(i,j) if fold else q.sol(i,j)).elements()]
            d0=(T-h)/2
            f=np.sin(np.pi*t/T)
            test=np.prod([(f+np.sin(np.pi*(r-d0)/T))/(f-np.sin(np.pi*(r-d0)/T)) for r in reduced])
            # group per new Gamma endpoint, then compare the complete product
            assert np.allclose(sorted(raw),sorted([r-h*u for r in reduced for u in range(round(1/h))]))
            g=lambda m:np.prod([gammaK(r/h,T/h,t/h,m) for r in reduced])
            # remove O(1/m) error in the logarithm
            ratio=g(512)**2/g(256)/test
            ek=max(ek,abs(ratio-1),abs(g(512)/test-1)**6)
    assert err<1e-10 and ek<2e-6,(q.name,fold,err,ek)
    return err,ek
for name in names():
    q=Diagram(name)
    gg=q.n<=4
    err,ek=np.max([test(q,fold,gg) for fold in (True,False)],axis=0)
    print('PASS',name,'both contractions max %.2g'%err,('Gamma ratio incl. signs %.2g'%ek) if gg else '')
