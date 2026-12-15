"""Check 4: the continuum limit of Delta_a (DeltaLimit.lean / book display), compared with an
independent closed form: the continuum Delta is the sum over time images n != 0 of the infinite
Dirichlet strip Green function G_strip(t;X,Y) = (1/4pi) log[(cosh(pi t/L)-cos(pi(X+Y)/L))/(cosh(pi t/L)-cos(pi(X-Y)/L))].
Also the shift bounds and limits (ShiftLimit.lean)."""
import numpy as np, mpmath as mp
from common import *
mp.mp.dps = 30

def cont_sum(L, s, X, Y, J=4000):
    tot = mp.mpf(0)
    for j in range(1, J+1):
        nu = j*mp.pi/L
        tot += mp.sin(nu*X)*mp.sin(nu*Y)/(L*nu)*(mp.e**(-(1-s)*nu)+mp.e**(-(1+s)*nu))/(1-mp.e**(-nu))
    return tot

def strip(L, t, X, Y):
    c = mp.cosh(mp.pi*t/L)
    return mp.log((c - mp.cos(mp.pi*(X+Y)/L))/(c - mp.cos(mp.pi*(X-Y)/L)))/(4*mp.pi)

def images(L, s, X, Y, K=200):
    return sum(strip(L, abs(s+n), X, Y) for n in range(-K, K+1) if n != 0)

# continuum sum = method of images, including X=Y and s=0, s=1/2, and irrational L
ok = True; err = 0
for L in (mp.mpf(3)/2, mp.mpf(2)/3, mp.sqrt(2)):
    for (s, X, Y) in [(mp.mpf(1)/4, L/3, 2*L/3), (0, L/2, L/2), (mp.mpf(1)/2, L/5, L/5), (mp.mpf(1)/3, L/7, 6*L/7)]:
        a1 = cont_sum(L, s, X, Y); a2 = images(L, s, X, Y)
        err = max(err, abs(a1 - a2))
report("continuum Delta (book display) = sum_{n!=0} strip Green at time |s+n| (L=3/2,2/3,sqrt2; incl. X=Y, s=0,1/2)",
       err < 1e-12, f"max err {mp.nstr(err,3)}")

# lattice -> continuum along square grids N = 2n, M = 3n (L = 3/2), and N = 3n, M = 2n (L = 2/3)
for (p, qd) in ((2, 3), (3, 2)):
    L = qd/p
    for (sf, Xf, Yf, lab) in [(0.25, 1/3, 2/3, "s=1/4,X=L/3,Y=2L/3"), (0.0, 0.5, 0.5, "diagonal s=0,X=Y=L/2"),
                              (0.5, 1/6, 1/6, "s=1/2,X=Y=L/6")]:
        target = float(cont_sum(mp.mpf(qd)/p, mp.mpf(sf), mp.mpf(Xf)*qd/p, mp.mpf(Yf)*qd/p))
        errs = []
        for n in (12, 24, 48, 96, 192):
            N, M = p*n, qd*n
            h = round(sf*N); x = round(Xf*M); y = round(Yf*M)
            errs.append(abs(Delta_book(N, M, h, x, y) - target))
        rates = [errs[i]/errs[i+1] for i in range(len(errs)-1)]
        report(f"L={qd}/{p} {lab}: Delta_a -> continuum", errs[-1] < 1e-3 and errs[-1] < errs[0],
               "errs " + " ".join(f"{e:.2e}" for e in errs) + " ratios " + " ".join(f"{r:.2f}" for r in rates))

# shift vectors p_j = b_j(x) q / sqrt(kappa_j): |p_j| <= |q|/sqrt j ; limit q sin(nu X)/sqrt(L nu)
ok = True
for N in range(1, 30):
    for M in range(2, 30):
        j, om, r, kap = modes(M)
        for x in range(1, M):
            ok &= np.all(np.abs(b(M, j, x))/np.sqrt(kap) <= 1/np.sqrt(j) + 1e-14)
report("|p_j| <= |q|/sqrt(j) (per component), M<30", bool(ok))
L = 1.5; X = 0.5
for jj in (1, 2, 5):
    nu = jj*np.pi/L
    lim = np.sin(nu*X)/np.sqrt(L*nu)
    errs = []
    for n in (10, 40, 160, 640):
        N, M = 2*n, 3*n
        x = round(X*N)
        jv, om, r, kap = modes(M)
        errs.append(abs(b(M, jj, x)/np.sqrt(kap[jj-1]) - lim))
    report(f"p_{jj} -> sin(nu X)/sqrt(L nu) (L=3/2, X=1/2)", errs[-1] < 1e-4, " ".join(f"{e:.1e}" for e in errs))
