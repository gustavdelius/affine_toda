"""Spinor scattering. VJS (87), generalised using (37) with final off-diagonal
rho_n as required by (38). No repository imports. The spectral variable u is
VJS's Fourier frequency times gamma. Compare derivatives wrt t at imaginary t.
"""
import numpy as np
from scipy.special import digamma
from scipy.integrate import quad
from math import sinh, cos, pi, sqrt, e

def holes(n, w, u):
    gamma=pi/(2*(w+1))
    v=u/gamma
    K=np.zeros((n,n))
    for j in range(n):
        a=pi/4 if j==n-1 else pi/2
        K[j,j]=sinh(v*(a-gamma))/sinh(v*a)
        if j:
            K[j,j-1]=K[j-1,j]=sinh(u/2)/sinh(v*a)
    return np.linalg.inv(np.eye(n)-K)[-1,-1]-1

def lifts(n,w,u):
    # Fourier kernel obtained by reflection and the log-Gamma integral.
    from math import cosh
    T=(2*n-1)*w+n-1
    return sum(sinh(((2*j-1)*w+j-0.5-T/2)*u) for j in range(1,n+1))/(2*sinh(u/2)*cosh(T*u/2))-1

def direct(n,w,y,m):
    # Chapter 21, logarithmic derivative of c f. Offset cancels.
    T=(2*n-1)*w+n-1
    t=1j*y
    k=np.arange(m)
    def psi(z):
        return digamma(z-a)+digamma(1+z+a)
    val=0j
    for j in range(1,n+1):
        a=(2*j-1)*w+j-1
        val+=pi/np.tan(pi*(t-a))+np.sum(psi(t+2*T*k)-psi(-t+(2*k+1)*T)-psi(t+(2*k+1)*T)+psi(-t+(2*k+2)*T))
    return val

for n in [2,3,4,5,8]:
    err=max(abs(holes(n,w,u)-lifts(n,w,u)) for u in [.01,.2,.6,1.,2.,4.] for w in [sqrt(2),e/2,1/sqrt(3)])
    print('PASS' if err<1e-11 else 'FAIL',n,'kernel max error',format(err,'.3g'))
    w=sqrt(2)
    y=((2*n-1)*w+n-1)*.31/pi
    # log(F) = 2 int sinh(t*u) [inv(I-K)_nn-1] du/u
    val=quad(lambda u:2*cos(y*u)*holes(n,w,u),0.,38.,epsabs=2e-11,epsrel=1e-11)[0]
    # Extrapolate in inverse cutoff
    p=[direct(n,w,y,512*2**k) for k in range(4)]
    for j in [1,2,3]:
        p=[(2**j*b-a)/(2**j-1) for a,b in zip(p,p[1:])]
    print('PASS' if abs(val-p[0])<1e-9 else 'FAIL',n,'dlogF/dt',val,p[0], 'error',abs(val-p[0]))
