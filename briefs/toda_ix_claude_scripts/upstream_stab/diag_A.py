#!/usr/bin/env python3
"""Diagnose the old FAIL [A] (i) of stab_check.py.
Case A: N=1 slice, 2 interior Dirichlet sites, a=1, two species.
For N=1 the identity reads e^B Tr T = E_nu[exp(sum_l b_l e^{i q_l x_{u_l}})] exactly,
with b_l Wick activities and nu = N(0, C), C = inverse 2x2 Dirichlet Laplacian.
We compute (a) the occupation series to high truncation, (b) the Gaussian integral by
tensor Gauss-Hermite quadrature with increasing node number, (c) a 1-D Fourier/Bessel route."""
import math, itertools
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.special import gammaln
s2, s3, e = math.sqrt(2), math.sqrt(3), math.e
qs = [1.1*s2, -0.83*s3]; zw = [0.6*e, 0.35*s2]
C = np.linalg.inv(np.array([[2.,-1.],[-1.,2.]]))
labels = [(u, j) for u in range(2) for j in range(2)]
bw = np.array([zw[j]*math.exp(0.5*qs[j]**2*C[u,u]) for u, j in labels])
print("Wick activities", bw, "B =", bw.sum())
def series(K):
    tot = 0.0
    m = np.arange(K+1)
    lc = [m*math.log(b) - gammaln(m+1) for b in bw]
    for ms in itertools.product(range(K+1), repeat=4):
        Q = np.zeros(2); c = 0.0
        for (u, j), mm, l in zip(labels, ms, lc):
            Q[u] += mm*qs[j]; c += l[mm]
        tot += math.exp(c - 0.5*Q@C@Q)
    return tot
vals = {}
for K in (9, 14, 20, 26):
    vals[K] = series(K); print(f"series K={K}: {vals[K]:.12f}", flush=True)
def quad(nq):
    x1, w1 = hermegauss(nq); w1 = w1/math.sqrt(2*math.pi)
    g = np.meshgrid(x1, x1, indexing="ij"); wg = np.outer(w1, w1).ravel()
    xi = np.stack([g[0].ravel(), g[1].ravel()], 1); x = xi @ np.linalg.cholesky(C).T
    X = sum(bw[k]*np.exp(1j*qs[j]*x[:, u]) for k, (u, j) in enumerate(labels))
    return np.sum(wg*np.exp(X))
for nq in (24, 48, 96, 160, 240):
    v = quad(nq); print(f"Gauss-Hermite nq={nq}: {v.real:.12f}{v.imag:+.1e}i", flush=True)
ref = vals[26]; q24 = quad(24).real; q240 = quad(240)
print(("PASS" if abs(q240.real/ref-1) < 1e-9 and abs(q240.imag) < 1e-8 else "FAIL"),
      "converged quadrature (240^2) = converged series (K=26): identity holds for case A", f"{q240.real:.12f} vs {ref:.12f}")
print(("PASS" if abs(q24-302.337365076495) < 1e-6 else "FAIL"), "24-node quadrature reproduces the old trace side 302.337...", f"{q24:.12f}")
print(("PASS" if abs(vals[9]-347.323616288851) < 1e-6 else "FAIL"), "K=9 truncation reproduces the old series value 347.3236...", f"{vals[9]:.12f}")
print("relative errors: old trace side", q24/ref-1, " old series", vals[9]/ref-1)
