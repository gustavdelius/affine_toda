#!/usr/bin/env python3
"""Referee item2b, check 2: free multipliers in occupation coordinates.

Written from the definitions printed in 48-continuum-window.qmd, lines 589-634 and 689-694:
  theta_j = j pi/N_x, lambda_j = 4 sin^2(theta_j/2), omega_j = 2 arsinh(sin(theta_j/2)), r_j = exp(-omega_j)
  K has kernel exp(-(x-y)^2/2) on L^2(nu), nu ~ exp(-lambda x^2/2);  V_{a,0} = (Tr K^N)^(-1/N) K
  F_a = rho^N / Tr K^N,  C = d q/(1-q)^2, q = exp(-1/L),  E(n) = sum_j j n_j
  claim: exp(-k a (C + pi E/L)) <= m(k,n) <= exp(-k a E/L),  m(k,n) = F_a^(k/N) prod_j r_j^(k n_j)
"""
import numpy as np, mpmath as mp
from fractions import Fraction
rng = np.random.default_rng(20261215)
ok_all = True
def report(name, ok, extra=""):
    global ok_all; ok_all &= bool(ok)
    print(("PASS" if ok else "FAIL"), name, extra)

# --- (a) one mode: spectrum of K on L^2(nu) by Gauss-Hermite Nystrom; eigenvalues rho r^n
def one_mode(lam, nq=120):
    # nu = N(0, 1/lam); nodes for weight exp(-lam x^2/2)
    t, w = np.polynomial.hermite.hermgauss(nq)       # weight exp(-t^2)
    x = t*np.sqrt(2/lam); w = w/np.sqrt(np.pi)       # probability weights of nu
    Kmat = np.exp(-(x[:, None]-x[None, :])**2/2)
    sw = np.sqrt(w)
    ev = np.sort(np.linalg.eigvalsh(sw[:, None]*Kmat*sw[None, :]))[::-1]
    return ev
worst = 0
for lam in [0.37, 1.1, 2.6, 3.9]:
    r = float(mp.e**(-2*mp.asinh(mp.sqrt(lam)/2)))    # lambda = 4 sin^2(theta/2)
    assert abs(2+lam-(1/r+r)) < 1e-12
    ev = one_mode(lam)
    ratios = ev[1:7]/ev[:6]
    worst = max(worst, np.max(np.abs(ratios-r)))
    # rho from the completed square: K h = rho h, rho = sqrt(2 pi r)/Z, Z = sqrt(2 pi/lam)
    rho = np.sqrt(r*lam)
    worst = max(worst, abs(ev[0]-rho))
report("one-mode spectrum of K is rho*r^n with rho=sqrt(r*lambda)", worst < 1e-9, f"max dev {worst:.2e}")

# --- (b) coherent vectors in one mode: <C(u),C(v)> = e^{uv}, K C(u) = rho C(ru)
def coherent_checks(lam, u, v, nq=160):
    r = float(mp.e**(-2*mp.asinh(mp.sqrt(lam)/2))); kap = 1/r-r
    t, w = np.polynomial.hermite.hermgauss(nq)
    x = t*np.sqrt(2/lam); w = w/np.sqrt(np.pi)
    h = np.exp(-(1-r)*x**2/2); nh = np.sqrt(np.sum(w*h*h))
    Cv = lambda s: h/nh*np.exp(s*s/2+1j*np.sqrt(kap)*s*x)
    g = np.sum(w*np.conj(Cv(u))*Cv(v))
    Kmat = np.exp(-(x[:, None]-x[None, :])**2/2)
    KC = Kmat@(w*Cv(u))
    rho = np.sqrt(r*lam)
    e2 = np.sqrt(np.sum(w*np.abs(KC-rho*Cv(r*u))**2))
    return abs(g-np.exp(u*v)), e2
worst = 0
for lam, u, v in [(0.37, 0.8, -0.55), (1.1, 1.3, 0.4), (2.6, -0.7, 0.9)]:
    e1, e2 = coherent_checks(lam, u, v); worst = max(worst, e1, e2)
report("coherent vectors: Gram e^{uv} and K C(u) = rho C(ru)", worst < 1e-9, f"max dev {worst:.2e}")

# --- (c) mode bounds and F_a bounds on square meshes, L = p/q
mp.mp.dps = 40
def mesh(L, N):
    Nx = L*N; assert Nx.denominator == 1; Nx = int(Nx)
    a = mp.mpf(1)/N
    om = [2*mp.asinh(mp.sin(mp.pi*j/(2*Nx))) for j in range(1, Nx)]
    return Nx, a, om
okb = okq = okF = oklim = True; minF = mp.inf
for L in [Fraction(3, 2), Fraction(2, 3), Fraction(1, 3), Fraction(5, 1), Fraction(7, 5)]:
    Lm = mp.mpf(L.numerator)/L.denominator
    qs = mp.e**(-1/Lm)
    for mult in [0, 1, 2, 3, 7, 40, 200]:
        N = L.denominator*(mult+2) if L.numerator*(mult+2) >= 2 else None
        Nx, a, om = mesh(L, N)
        for j, w in enumerate(om, start=1):
            okb &= (j/Lm <= w/a*(1+mp.mpf(10)**-30)) and (w/a <= j*mp.pi/Lm*(1+mp.mpf(10)**-30))
            okq &= mp.e**(-N*w) <= qs**j*(1+mp.mpf(10)**-30)
        for d in [1, 2, 5]:
            # exact trace over the occupation basis: Tr K^N / rho^N = prod (1-r_j^N)^(-d)
            F = mp.fprod([(1-mp.e**(-N*w))**d for w in om])
            Cst = d*qs/(1-qs)**2
            okF &= (mp.e**(-Cst) <= F <= 1)
            minF = min(minF, F/mp.e**(-Cst))
    # omega_j/a -> j pi/L for fixed j
    Nx, a, om = mesh(L, L.denominator*4000)
    oklim &= abs(om[0]/a-mp.pi/Lm) < 1e-5 and abs(om[2]/a-3*mp.pi/Lm) < 1e-4 if len(om) > 2 else True
report("j/L <= omega_j/a <= j pi/L on all meshes", okb)
report("r_j^N <= q_*^j", okq)
report("exp(-d q/(1-q)^2) <= F_a <= 1 (F_a from the occupation product)", okF, f"min F/lower = {mp.nstr(minF, 6)}")
report("omega_j/a -> j pi/L", oklim)

# --- (d) multiplier bounds for random occupations and step numbers
okm = True; tight_lo = mp.inf; tight_hi = mp.inf
for L in [Fraction(3, 2), Fraction(2, 3), Fraction(7, 5)]:
    Lm = mp.mpf(L.numerator)/L.denominator; qs = mp.e**(-1/Lm)
    for mult in [1, 5, 60]:
        N = L.denominator*(mult+2); Nx, a, om = mesh(L, N)
        for d in [1, 3]:
            F = mp.fprod([(1-mp.e**(-N*w))**d for w in om]); Cst = d*qs/(1-qs)**2
            for trial in range(60):
                n = rng.integers(0, 4, size=(Nx-1, d))*(rng.random((Nx-1, d)) < 0.3)
                E = sum((j+1)*int(n[j].sum()) for j in range(Nx-1))
                k = int(rng.integers(0, 3*N))
                m = F**(mp.mpf(k)/N)*mp.e**(-k*sum(om[j]*int(n[j].sum()) for j in range(Nx-1)))
                lo = mp.e**(-k*a*(Cst+mp.pi*E/Lm)); hi = mp.e**(-k*a*E/Lm)
                okm &= (lo <= m*(1+mp.mpf(10)**-30)) and (m <= hi*(1+mp.mpf(10)**-30))
report("exp(-ka(C+pi E/L)) <= m_i(k,n) <= exp(-ka E/L)", okm)

# --- (e) Dirichlet Laplacian eigenvalues are lambda_j with sine vectors
Nx = 9
Lap = 2*np.eye(Nx-1)-np.eye(Nx-1, k=1)-np.eye(Nx-1, k=-1)
dev = 0
for j in range(1, Nx):
    s = np.sin(np.arange(1, Nx)*j*np.pi/Nx)
    dev = max(dev, np.max(np.abs(Lap@s-4*np.sin(j*np.pi/(2*Nx))**2*s)))
report("Dirichlet Laplacian sine eigenvectors", dev < 1e-13, f"max dev {dev:.1e}")
print("ALL PASS" if ok_all else "SOME FAIL")
