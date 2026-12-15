#!/usr/bin/env python3
"""Referee item2b, checks 3, 4, 6, 7: small independent tests of steps in the printed proofs
(48-continuum-window.qmd lines 641-733).  Written from the printed definitions only."""
import numpy as np, mpmath as mp, itertools
from fractions import Fraction
rng = np.random.default_rng(15122026)
ok_all = True
def report(name, ok, extra=""):
    global ok_all; ok_all &= bool(ok)
    print(("PASS" if ok else "FAIL"), name, extra)
mp.mp.dps = 30

# (3a) elapsed time floor(s/a)*a >= s/2 as soon as a <= s  (book: "eventually at least s/2")
ok = True; bad_before = False
for s in [mp.sqrt(2)/3, mp.mpf(1)/7, mp.e/2]:
    for N in range(1, 4000):
        a = mp.mpf(1)/N; el = mp.floor(s/a)*a
        if a <= s: ok &= el >= s/2
        else: bad_before |= (el == 0)
report("floor(s/a)a >= s/2 for every a <= s (and it is 0 for a > s)", ok and bad_before)

# (3b) occupations with E(n) <= B: support in modes <= B, each n_j <= B, finitely many
def low(B, d):
    # enumerate n on modes 1..B+2 (x d components) with entries <= B+2; keep E <= B
    modes = [(j, c) for j in range(1, B+3) for c in range(d)]
    out = []
    def rec(idx, E, cur):
        if idx == len(modes): out.append(tuple(cur)); return
        j = modes[idx][0]
        for nj in range(0, B+3):
            if E+j*nj > B: break
            cur.append(nj); rec(idx+1, E+j*nj, cur); cur.pop()
    rec(0, 0, []); return modes, out
ok = True; counts = []
for B, d in [(3, 1), (4, 2), (6, 1)]:
    modes, occ = low(B, d); counts.append(len(occ))
    for n in occ:
        ok &= all(nj <= B for nj in n) and all(nj == 0 for (j, c), nj in zip(modes, n) if j > B)
# d = 1: number with E <= B is sum_{e<=B} p(e): 1+1+2+3 = 7 for B = 3, and 1+1+2+3+5+7+11 = 30 for B = 6
report("occupations with E<=B vanish above mode B, n_j<=B, finite", ok and counts[0] == 7 and counts[2] == 30, f"counts {counts}")

# (3c) tail bound M exp(-sB/(2L)) for outputs of floor(s/a) free steps, off the finite set
def modes_of(L, N):
    Nx = int(L*N); a = mp.mpf(1)/N
    return Nx, a, [2*mp.asinh(mp.sin(mp.pi*j/(2*Nx))) for j in range(1, Nx)]
ok = True
for L in [Fraction(3, 2), Fraction(2, 3)]:
    Lm = mp.mpf(L.numerator)/L.denominator
    for s in [mp.sqrt(2)/5, mp.mpf(3)/4]:
        for B in [2, 9]:
            for mult in [3, 20, 150]:
                N = L.denominator*(mult+2); Nx, a, om = modes_of(L, N)
                if a > s/2: continue
                k = int(mp.floor(s/a)); F = mp.fprod([(1-mp.e**(-N*w)) for w in om])
                for trial in range(200):
                    n = rng.integers(0, 3, size=Nx-1)*(rng.random(Nx-1) < 0.25)
                    E = sum((j+1)*int(n[j]) for j in range(Nx-1))
                    if E <= B: continue
                    m = F**(mp.mpf(k)/N)*mp.e**(-k*sum(om[j]*int(n[j]) for j in range(Nx-1)))
                    ok &= m <= mp.e**(-s*B/(2*Lm))
report("free multiplier after floor(s/a) steps <= exp(-sB/(2L)) when E(n)>B", ok)

# (3d) free continuity at zero on a fixed slice: ||G_i^{k_i}x - x|| -> 0 when k_i a_i -> 0, d = 1, L = 3/2
L = Fraction(3, 2); Lm = mp.mpf(3)/2
W0 = 3                                   # fixed slice: modes 1..3
occ = [n for n in itertools.product(range(5), repeat=W0)]
x = rng.normal(size=len(occ))+1j*rng.normal(size=len(occ))
# make it square-summable with a slowly decaying tail and normalise
x = x/np.array([1+sum((j+1)*nj for j, nj in enumerate(n)) for n in occ]); x = x/np.linalg.norm(x)
errs = []; bnds = []; okb = True
Cst = float(mp.e**(-1/Lm)/(1-mp.e**(-1/Lm))**2)
Eocc = np.array([sum((j+1)*nj for j, nj in enumerate(n)) for n in occ], dtype=float)
nocc = np.array(occ, dtype=float)
for mult in [2, 30, 500, 8000, 120000]:
    N = 2*(mult+2); Nx = 3*(mult+2); a = 1.0/N
    om = 2*np.arcsinh(np.sin(np.pi*np.arange(1, Nx)/(2*Nx)))
    k = int(N**0.25)                     # k a = N^(-3/4) -> 0
    logF = np.sum(np.log1p(-np.exp(-N*om)))
    mlt = np.exp(k/N*logF-k*(nocc@om[:W0]))
    errs.append(float(np.linalg.norm((mlt-1)*x)))
    bnds.append(float(np.linalg.norm((1-np.exp(-k*a*(Cst+np.pi*Eocc/float(Lm))))*x)))
    okb &= errs[-1] <= bnds[-1]*(1+1e-12)
report("||G_i^{k_i}x - x|| -> 0 on a fixed slice (k_i a_i = N_i^{-3/4}), below the dominated-convergence bound",
       okb and all(e2 < e1 for e1, e2 in zip(errs, errs[1:])) and errs[-1] < 1e-2,
       "errs " + " ".join(f"{e:.4f}" for e in errs) + " | bounds " + " ".join(f"{e:.4f}" for e in bnds))

# (4) powers of the embedded operator A = e V p with p e = 1 on the slice, e p != 1 on the common space
n_s, n_h = 4, 7
Q, _ = np.linalg.qr(rng.normal(size=(n_h, n_h))+1j*rng.normal(size=(n_h, n_h)))
e = Q[:, :n_s]; p = e.conj().T
V = rng.normal(size=(n_s, n_s))+1j*rng.normal(size=(n_s, n_s))
A = e@V@p
mpow = np.linalg.matrix_power
ok = np.allclose(p@e, np.eye(n_s))
ok &= all(np.allclose(mpow(A, k), e@mpow(V, k)@p) for k in range(1, 6))
ok &= np.allclose(mpow(A, 0), np.eye(n_h)) and not np.allclose(e@p, np.eye(n_h))
ok &= all(np.allclose(mpow(A, k), mpow(A, l)@mpow(A, k-l)) for k in range(0, 6) for l in range(0, k+1))
report("A^k = e V^k p for k>=1, A^0 = 1 != e p, and A^k = A^l A^(k-l) for 0<=l<=k incl. l=k", ok)

# (6) the explicit square meshes: N_i = q(i+2), N_x,i = p(i+2)  <->  Lean t = q(i+2)-1, w = p(i+2)-2
ok = True
for pp, qq in [(1, 1), (1, 5), (3, 2), (2, 3), (7, 5), (4, 6)]:
    for i in range(0, 50):
        t = qq*(i+2)-1; w = pp*(i+2)-2
        ok &= t >= i and w >= 0 and Fraction(w+2, t+1) == Fraction(pp, qq)
report("rational schedule: (w+2)/(t+1) = p/q exactly, w>=0, t_i>=i", ok)
# conversely (w+2)*dt(t) = L forces L = (w+2)/(t+1) in Q: no Schedule for irrational L (one-line argument, no computation)

# (7) Krein symmetry B^* = S B S gives <(B-D)x,y> = <x,S(B-D)S y>; and it is needed
n = 6
S = np.diag([1, -1, 1, 1, -1, -1]).astype(complex)
def krein_sym():
    Hm = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)); Hm = Hm+Hm.conj().T
    return S@Hm                         # (S Hm)^* = Hm S = S (S Hm) S
B, D = krein_sym(), krein_sym()
xv = rng.normal(size=n)+1j*rng.normal(size=n); yv = rng.normal(size=n)+1j*rng.normal(size=n)
ip = lambda u, v: np.vdot(u, v)
ok = np.allclose(B.conj().T, S@B@S) and np.isclose(ip((B-D)@xv, yv), ip(xv, S@(B-D)@S@yv))
report("B^*=SBS implies <(B-D)x,y> = <x,S(B-D)Sy>", ok)
# counterexample without symmetry: B_i = |e_1><e_i| -> 0 strongly, images of the unit ball in one compact set, ||B_i|| = 1
dim = 400; xfix = rng.normal(size=dim)/np.arange(1, dim+1); xfix /= np.linalg.norm(xfix)
strong = [abs(xfix[i]) for i in (10, 100, 399)]
report("collective compactness + strong convergence alone do not give norm convergence (rank-one example)",
       strong[0] > strong[2] and strong[2] < 1e-2, f"|B_i x| = {strong[0]:.1e}, {strong[1]:.1e}, {strong[2]:.1e}; ||B_i|| = 1")
print("ALL PASS" if ok_all else "SOME FAIL")
