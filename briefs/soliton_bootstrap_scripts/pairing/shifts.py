"""Cyclic and reflected signs including the first new pole of 77. 15 Dec 2026, GPT-6, original computation."""
from common import *
from collections import defaultdict, Counter
from mpmath import mp
mp.dps=80
p0=mp.sqrt(2)+mp.mpf(1)/3
T=3*p0
delta0=mp.pi/T
def center(X):
    return mp.arg(mp.fsum(mp.expj(delta0*(m*p0-n)) for m,n in X))/delta0
@lru_cache(None)
def step(t):
    c=mp.cos(delta0*(t-mp.mpf('.5')))
    return mp.fprod((c+b)/(c-b) for b in [mp.cos(delta0*(y+mp.mpf('.5'))) for y in [p0-mp.mpf(1)/3,2*p0-mp.mpf(1)/3,2*p0,3*p0]])
@lru_cache(None)
def shift(t,h):
    if h==0:return mp.mpf(1)
    return mp.fprod([step(t+j)**(-1) for j in range(1,h+1)] if h>0 else [step(t-j) for j in range(-h)])
def Phi(X,Y,u):
    return mp.fprod(shift(u+(m-k)*p0,b-a) for m,a in X for k,b in Y)
def K(t):
    return shift(t+(T+3)/2,-3)
def BB(t):
    return shift(t+3,-3)/shift(t,-3)
def rel(x,y):
    return abs(x-y)/max(1,abs(x),abs(y))
L,sig,lookup=build()
A=L[2];H=sh(V,3);G=fuse(H,A);Gs=ref(G)
if __name__=='__main__':
    print("G delta-angle and mirror",mp.nstr(center(G),14),mp.nstr(center(Gs),14))
    assert G==((1,3),(0,2),(-2,0))
    for X,Y in [(H,A),(G,H),(A,G),(ref(A),ref(H)),(ref(H),Gs),(Gs,ref(A))]:
        assert cycles(X,Y)==1
        value=Phi(X,Y,2*p0+mp.mpf('1.e-23'))
        expected=Phi(H,A,2*p0+mp.mpf('1.e-23'))
        assert rel(value,expected)<mp.mpf('1.e-18')
        print('PASS cycle',mp.nstr(value,14))
    v=(p0-1)/2
    alpha=-2-center(G);beta=v-alpha
    assert alpha>0 and beta>0
    t=mp.mpc('.31','-.135')
    for Y in [V,A,G,Gs,L[6]]:
        n=mp.fprod(K(t-(p0+3)/2-m*p0+j) for m,j in Y)
        assert rel(Phi(G,Y,t),n*Phi(sh(V,2),Y,t))<mp.mpf('1.e-65')
        assert rel(Phi(G,Y,t),Phi(ref(Y),Gs,t))<mp.mpf('1.e-65')
        assert rel(Phi(G,Y,t),Phi(Y,G,T-t))<mp.mpf('1.e-65')
        assert rel(Phi(G,Y,t)*Phi(Y,G,-t),1)<mp.mpf('1.e-65')
    print('PASS full scalar transport, crossing, inversion and reflected germs')
    for s in [mp.mpf('1.e-12'),mp.mpf('1.e-23')]:
        k=s*K(v+s)
        ell=-s*K(T-v+s)
        a=s*BB(T+s)*K(T-v+s)
        assert rel(k,ell)<500*s and rel(k,a)<500*s
        print('PASS mixed 3-cycle',mp.nstr(k,12),mp.nstr(ell,12),mp.nstr(a,12))
    for i,j in [(9,7),(11,8)]:
        X=sh(L[j],-1);Y=L[j]
        assert key(fuse(X,Y))==key(L[i])
        assert cycles(X,Y)==sig[i]
        print('PASS alternate fixed route',i,j,sig[i])
    for xname,X in [('G',G),('G*',Gs)]:
        Y=ref(X)
        for n in range(-20,21):
            XX=sh(X,n)
            for k in [2,3]:
                gap0=k*p+angle(X)-angle(Y)-n
                if 0<gap0<3*p and test(XX,Y,k)[0]==k-2:
                    Z=fuse(XX,Y) if k==2 else sh(XX,k=3)+Y
                    sg=test(XX,Y,k)[1]*(1 if k==2 else -1)
                    if k==2:
                        assert sg==cycles(XX,Y)
                        if key(Z) in lookup: assert sg==sig[lookup[key(Z)]]
                    print('PASS reflected pair',xname,'charged' if k==2 else 'neutral','shift',n,'gap',round(gap0,9),'sign',sg,'mass',round(abs(mom(Z)),8))
