#!/usr/bin/env python3
"""Referee item2b, checks 8-12.  Written from the printed definitions of 48-continuum-window.qmd
(lines 589-634 and 683-729), not from the book's scripts.

Occupation model: label n = (n_j)_{j>=1} (one field component, d = 1), E(n) = sum_j j n_j.
Square mesh i on the unit-circumference cylinder of length L = p/q: N = q(i+2), N_x = p(i+2), a = 1/N.
Free embedded power G_i^k (k >= 1) is diagonal with multiplier
    m_i(k,n) = F^{k/N} prod_j r_j^{k n_j}   if n is supported in modes 1..N_x-1,   0 otherwise,
with r_j = exp(-omega_j), omega_j = 2 asinh(sin(j pi/(2 N_x))), F = prod_j (1-r_j^N)  (Tr K^N = rho^N prod (1-r_j^N)^-1
from the one-mode spectrum rho r^n checked in check_multipliers.py).  G_i^0 = 1.
"""
import numpy as np, mpmath as mp
from fractions import Fraction
rng = np.random.default_rng(1512202602)
mp.mp.dps = 30
ok_all = True
def report(name, ok, extra=""):
    global ok_all; ok_all &= bool(ok)
    print(("PASS" if ok else "FAIL"), name, extra)

def partitions(E, maxpart=None):
    if maxpart is None: maxpart = E
    if E == 0: yield (); return
    for k in range(min(E, maxpart), 0, -1):
        for rest in partitions(E-k, k): yield (k,)+rest
EMAX = 30
PARTS = [pt for E in range(EMAX+1) for pt in partitions(E)]     # occupations <-> partitions (parts = mode indices)

def mesh(L, i):
    N = L.denominator*(i+2); Nx = L.numerator*(i+2)
    om = np.array([float(2*mp.asinh(mp.sin(mp.pi*j/(2*Nx)))) for j in range(1, Nx)])
    logF = float(mp.fsum([mp.log(1-mp.e**(-N*w)) for w in om]))
    return N, Nx, om, logF

def mult(N, Nx, om, logF, k, pt):
    if k == 0: return 1.0
    if any(j >= Nx for j in pt): return 0.0
    return float(np.exp(k/N*logF - k*sum(om[j-1] for j in pt)))

# ---- (8) free powers: operator-norm convergence at t > 0, only strong convergence at t = 0
for L in [Fraction(3, 2), Fraction(2, 3)]:
    Lf = L.numerator/L.denominator
    BL = float(mp.nsum(lambda j: mp.log(1-mp.e**(-j*mp.pi/Lf)), [1, mp.inf]))
    t = float(mp.e/2)
    sups = []; tail_ok = True
    for i in [2, 10, 50, 250, 1200]:
        N, Nx, om, logF = mesh(L, i)
        k = int(np.floor(t*N))+1
        tt = k/N
        lim = lambda pt: np.exp(t*BL - t*np.pi*sum(pt)/Lf)
        s = max(abs(mult(N, Nx, om, logF, k, pt)-lim(pt)) for pt in PARTS)
        tail = np.exp(-min(tt, t)*(EMAX+1)/Lf)      # both multipliers <= exp(-t' E/L) for E > EMAX
        sups.append(max(s, tail))
    report(f"L={L}: sup_n |m_i(k_i,n) - e^(t B_L - t pi E/L)| -> 0 at t=e/2 (operator norm, incl. outside-slice coords)",
           all(b < a for a, b in zip(sups, sups[1:])) and sups[-1] < 5e-3, " ".join(f"{x:.2e}" for x in sups))
    # t -> 0: k_i = floor(sqrt N_i), k a -> 0; sup_n |m_i - 1| stays 1 (one quantum in mode N_x is killed)
    s0 = []
    for i in [2, 10, 50, 250, 1200]:
        N, Nx, om, logF = mesh(L, i); k = int(np.sqrt(N))
        s0.append(max(abs(mult(N, Nx, om, logF, k, pt)-1) for pt in PARTS + [(Nx,)]))
    report(f"L={L}: at t=0 sup_n |m_i(k_i,n) - 1| = 1 for all i (no norm convergence at zero)",
           all(abs(x-1) < 1e-12 for x in s0), " ".join(f"{x:.3f}" for x in s0))

# ---- (9) strong continuity at zero with varying vectors whose limit has infinite mode support
# x = vector(u)/e^{|u|^2/2}, u_j = 0.6/j: coordinates prod u_j^{n_j}/sqrt(n_j!).  G^k vector(u) = F^{k/N} vector(r^k u|_{j<N_x}).
L = Fraction(3, 2)
def u_of(j): return mp.mpf('0.6')/j
U2 = mp.mpf('0.36')*mp.pi**2/6
nstar = (2, 2)                     # two quanta in mode 2
xstar = (u_of(2)**2/mp.sqrt(2))/mp.e**(U2/2)
errs = []; ks = []
for pos, i in enumerate([1, 4, 20, 100, 500, 2500, 12000, 60000, 150000]):
    N, Nx, om, logF = mesh(L, i)
    k = 0 if pos % 3 == 2 else int(round(N**(1/3)))
    ks.append(k)
    if k == 0:
        mvx2 = mp.mpf(0); ms = mp.mpf(1)
    else:
        s = mp.e**(mp.mpf(k)/N*logF)
        A = mp.fsum([mp.e**(-2*k*om[j-1])*u_of(j)**2 for j in range(1, Nx)])
        B = mp.fsum([mp.e**(-k*om[j-1])*u_of(j)**2 for j in range(1, Nx)])
        mvx2 = mp.e**(-U2)*(s**2*mp.e**A - 2*s*mp.e**B + mp.e**U2)      # ||G^k x - x||^2
        ms = s*mp.e**(-2*k*om[1])                                       # multiplier at n*
    delta = mp.mpf(1)/(i+1)
    vstar = (ms-1)*xstar
    tot = mvx2 + 2*delta*ms*vstar + delta**2*ms**2                      # ||G^k (x+delta e_n*) - x||^2
    errs.append(float(mp.sqrt(max(tot, 0))))
report("||G_i^{k_i} x_i - x|| -> 0 for k_i a_i -> 0 (some k_i = 0), x_i = x + e_{n*}/(i+1), x with all modes occupied",
       all(b < a for a, b in zip([e for e, k in zip(errs, ks) if k], [e for e, k in zip(errs, ks) if k][1:]))
       and errs[-1] < 3e-2 and all(abs(e-1/(i+1)) < 1e-12 for e, k, i in zip(errs, ks, [1, 4, 20, 100, 500, 2500, 12000, 60000, 150000]) if k == 0),
       "k " + str(ks) + " errs " + " ".join(f"{e:.2e}" for e in errs) + " (rate ~ sqrt(k a) from modes with k omega_j ~ 1)")

# ---- (10) parity: one-mode eigenvectors of K have parity (-1)^n; coherent vectors; truncated common-space model
lam = float(4*mp.sin(mp.sqrt(2)/3)**2)
tq, wq = np.polynomial.hermite.hermgauss(80)
xq = tq*np.sqrt(2/lam); wq = wq/np.sqrt(np.pi)
order = np.argsort(xq); xq, wq = xq[order], wq[order]
Km = np.sqrt(wq)[:, None]*np.exp(-(xq[:, None]-xq[None, :])**2/2)*np.sqrt(wq)[None, :]
ev, vec = np.linalg.eigh(Km); vec = vec[:, ::-1]
okp = all(np.allclose(vec[::-1, n], (-1)**n*vec[:, n], atol=1e-8) for n in range(8))
report("one-mode K eigenvectors phi_n satisfy phi_n(-x) = (-1)^n phi_n(x) (n<8)", okp)
def coeffs(u, labels):
    return np.array([np.prod([u[j]**n[j]/np.sqrt(float(mp.factorial(n[j]))) for j in range(len(n))]) for n in labels])
modes = 5
labels = [n for n in np.ndindex(*(4,)*modes) if sum((j+1)*n[j] for j in range(modes)) <= 9]
sgn = np.array([(-1)**sum(n) for n in labels])
u = rng.normal(size=modes)*0.5
report("vector(-u)_n = (-1)^{|n|} vector(u)_n", np.allclose(coeffs(-u, labels), sgn*coeffs(u, labels)))
# slice W = occupations supported on modes 1..W+1 (Lean: Index W R = Fin (W+1) x R)
def img(W): return np.array([[1.0 if (lab == m and all(c == 0 for c in m[W+1:])) else 0.0 for m in labels if all(c == 0 for c in m[W+1:])] for lab in labels])
ok = True
for W in [0, 1, 2, 3]:
    e = img(W); p = e.T; P = np.diag([(-1)**sum(m) for m in labels if all(c == 0 for c in m[W+1:])])
    S = np.diag(sgn)
    xs = rng.normal(size=e.shape[1]); ys = rng.normal(size=e.shape[0])
    ok &= np.allclose(p@e, np.eye(e.shape[1])) and np.isclose((e@xs)@(S@ys), xs@(P@(p@ys)))
    ok &= np.allclose(S@S, np.eye(len(labels))) and np.allclose(S, S.T)
    if W < 3:   # nesting: range(e_W) inside range(e_{W+1})
        e2 = img(W+1); Pr = e2@e2.T
        ok &= np.allclose(Pr@e, e)
    # widening u by zeros gives the same embedded vector
    uw = np.zeros(modes); uw[:W+1] = u[:W+1]
    ok &= np.allclose(coeffs(uw, labels)[[k for k, m in enumerate(labels) if any(c != 0 for c in m[W+1:])]], 0)
report("truncated common space: p e = 1, <e x,S y> = <x,P p y>, S involutive symmetric, images nested, zero-padding consistent", ok)

# ---- (11) toy selection argument (diagonal model whose full sequence does NOT converge)
M = 30; lamv = np.arange(1, M+1, dtype=float)
cfun = lambda i: 1+0.5*np.sin(i)                 # oscillating generator: no full-sequence limit
def Apow(i, k):                                  # A_i^k, a_i = 1/(i+1)
    return np.exp(-k/(i+1)*lamv*cfun(i))
sel = [i for i in range(50, 400000) if abs(np.sin(i)-0.3) < 30.0/i][:40]   # subsequence on which c_i -> 1.15
cinf = 1.15
tt = float(mp.sqrt(2))                           # irrational time
x = rng.normal(size=M)/lamv
U = np.exp(-tt*lamv*cinf)
ok = True; rows = []
for n in range(1, 13):
    pn = Fraction(int(tt*10**n)-1, 10**n)        # rational, pn < t, pn -> t
    dn = np.round(x, n+1)                          # dense-set approximant, dn -> x
    Z = np.exp(-float(pn)*lamv*cinf)*dn           # Z(p_n,d_n) = lim_i A_i^{l_i(p_n)} d_n on the selected subsequence
    for i in sel:
        a = 1/(i+1); l = int(np.floor(float(pn)/a))+1
        k = l if n % 3 == 0 else int(np.floor(tt/a))+1+(n % 3)   # include k_i - l = 0 and k_i - l >= 1
        if l <= k and abs(l*a-float(pn)) < 1/n and np.linalg.norm(Apow(i, l)*dn-Z) < 1/n:
            lhs = np.linalg.norm(Apow(i, k)*x-Z)
            Cp = 0.0                                          # ||A_i^l|| <= 1 = e^{0 l a}
            rhs = np.exp(Cp*l*a)*np.linalg.norm(Apow(i, k-l)*x-dn) + 1/n
            ok &= lhs <= rhs+1e-15
            rows.append((n, i, k-l, lhs, np.linalg.norm(Z-U*x)))
            break
    else:
        ok = False
full_seq = [np.linalg.norm(Apow(i, int(np.floor(tt*(i+1)))+1)*x - U*x) for i in range(5000, 5040)]
report("toy selection: display inequality holds at every n (incl. k_i-l = 0), Z(p_n,d_n) -> U(t)x on the subsequence",
       ok and rows[-1][4] < 1e-3, "||Z_n-U x||: " + " ".join(f"{r[4]:.1e}" for r in rows[::3]) + f"; (n,k-l): {[(r[0], r[2]) for r in rows]}")
report("toy: the full sequence has no limit (spread of ||A_i^{k_i}x - U x|| over 40 consecutive i)",
       max(full_seq)-min(full_seq) > 1e-2, f"min {min(full_seq):.2e} max {max(full_seq):.2e}")

# ---- (12) Schedule L exists iff L is a positive rational; Lean's `rational p q` meshes
ok = True
for pp, qq in [(1, 1), (1, 7), (5, 3), (4, 6), (13, 2)]:
    for i in range(200):
        t = qq*(i+2)-1; w = pp*(i+2)-2
        ok &= w >= 0 and Fraction(w+2, t+1) == Fraction(pp, qq) and w+2 >= 2
# irrational L: (w+2)/(t+1) is rational for all naturals, so (w+2)*dt(t) = sqrt 2 has no solution; spot-check closeness only
best = min(abs((w+2)/(t+1)-np.sqrt(2)) for t in range(1, 400) for w in range(0, 800))
report("Schedule(p/q) meshes valid for all tested p,q>0; no exact square mesh for L = sqrt 2 (ratio of integers)", ok and best > 0,
       f"closest (w+2)/(t+1) to sqrt2 with t<400: {best:.1e} (nonzero, as it must be)")
print("ALL PASS" if ok_all else "SOME FAIL")
