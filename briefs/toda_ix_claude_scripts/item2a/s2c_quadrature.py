"""Diagnose the two Nx=4 FAILs of s2b ((f) Gram, (i) matrix elements) as Gauss-Hermite resolution:
the Gram <C(u),C(v)> = exp(u.v) needs no kernel matrix, so refine the grid and watch the error fall."""
import numpy as np, itertools
from numpy.polynomial.hermite_e import hermegauss
Nx=4; n=Nx-1
A=2*np.eye(n)-np.eye(n,k=1)-np.eye(n,k=-1)
j=np.arange(1,Nx); th=j*np.pi/Nx; r=np.exp(-2*np.arcsinh(np.sin(th/2))); kap=1/r-r
Sn=np.sqrt(2/Nx)*np.sin(np.outer(np.arange(1,Nx),th))
Lc=np.linalg.cholesky(np.linalg.inv(A))
rng=np.random.default_rng(7)
uv=[(rng.normal(size=n)*0.8,rng.normal(size=n)*0.8) for _ in range(4)]
errs=[]
for m in (16,24,32,40):
    z,w=hermegauss(m); w=w/np.sqrt(2*np.pi)
    Z=np.array(list(itertools.product(z,repeat=n))); W=np.prod(np.array(list(itertools.product(w,repeat=n))),axis=1)
    XM=(Z@Lc.T)@Sn
    h=np.exp(-((1-r)*XM**2).sum(1)/2); hn=np.sqrt((W*h**2).sum())
    C=lambda u: h/hn*np.exp(u@u/2+1j*(XM*(np.sqrt(kap)*u)).sum(1))
    e=max(abs((W*np.conj(C(u))*C(v)).sum()-np.exp(u@v)) for u,v in uv)
    errs.append(e); print(f"m={m}: max |<C(u),C(v)> - exp(u.v)| = {e:.2e}")
print(("PASS" if errs[-1]<1e-8 and errs[-1]<errs[0] else "FAIL"),"Nx=4 Gram error falls with grid refinement (s2b (f) FAIL is quadrature resolution at m=16)")
