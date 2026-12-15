#!/usr/bin/env python3
"""Item 5, check 1: coherent shift recursion in a toy Fock model.

Three rules (written from the book, 48-continuum-window.qmd lines 603-614, 786-791):
  <C(u),C(v)> = exp(u.v)
  K C(u)     = rho C(r u)          (free step, D_1 = diag(r_j))
  W(p) C(v)  = exp(-v.p - |p|^2/2) C(v+p)   (charge insertion, p real)
Part A realises the rules by operators on a truncated Fock space (number basis),
so the rules themselves and the closed formula are tested against honest matrices.
Part B iterates the three rules symbolically-numerically for long random lists.
Part C tests the insertion-change formula (book lines 869-873).
"""
import numpy as np, math, itertools
from scipy.linalg import expm
rng = np.random.default_rng(20261215)
ok_all = True
def report(name, err, tol):
    global ok_all
    ok = err < tol
    ok_all &= ok
    print(f"{'PASS' if ok else 'FAIL'}  {name}  (max rel err {err:.2e}, tol {tol:.0e})")

# ---------------------------------------------------------------- Part A
nmode, cut = 2, 70
a1 = np.diag(np.sqrt(np.arange(1, cut)), 1)          # annihilation, one mode
def coh1(u):
    return np.array([u**n/math.sqrt(math.factorial(n)) for n in range(cut)])
def C(u):                                            # tensor of shape (cut,)*nmode
    out = coh1(u[0])
    for j in range(1, nmode): out = np.multiply.outer(out, coh1(u[j]))
    return out
r = np.array([np.exp(-np.sqrt(2)/2), np.exp(-np.e/2)])   # generic contractions
rho = 0.83
def apply(mats, w):                                  # apply one matrix per mode
    for j, A in enumerate(mats):
        w = np.moveaxis(np.tensordot(A, w, axes=(1, j)), 0, j)
    return w
class Op:
    def __init__(self, mats, c=1.0): self.mats, self.c = mats, c
    def __matmul__(self, w): return self.c*apply(self.mats, w)
Kop = Op([np.diag(r[j]**np.arange(cut)) for j in range(nmode)], rho)   # rho * r^N
def Wop(p):   # displacement with real parameter: exp(sum p_j (a_j^dag - a_j)), unitary
    return Op([expm(p[j]*(a1.T - a1)) for j in range(nmode)])
def ip(x, y): return float(np.sum(x*y))
u = np.array([0.31, -0.47]); v = np.array([-0.22, 0.58]); p = np.array([0.37, -0.29])
errs = []
errs.append(abs(ip(C(u),C(v)) - np.exp(u@v))/np.exp(u@v))
errs.append(np.linalg.norm(Kop@C(u) - rho*C(r*u))/np.linalg.norm(C(u)))
report("A1 Gram and free step rules hold in truncated Fock space", max(errs), 1e-10)
Wp = Wop(p)
err = np.linalg.norm(Wp@C(v) - np.exp(-v@p - p@p/2)*C(v+p))/np.linalg.norm(C(v))
report("A2 W(p)C(v) = exp(-v.p-|p|^2/2) C(v+p), W(p) unitary displacement", err, 1e-9)
lhs = ip(C(u), Wp@C(v))
rhs = np.exp(u@p - p@v - p@p/2 + u@v)
report("A3 <C(u),W(p)C(v)> = exp(u.p - p.v - |p|^2/2 + u.v)  (bra +, ket -)", abs(lhs-rhs)/rhs, 1e-9)
# adjoint route: W(p)^* = W(-p);  W(-p)C(u) = exp(+u.p-|p|^2/2) C(u-p)
lhs2 = ip(Wop(-p)@C(u), C(v))
report("A4 adjoint route <W(-p)C(u),C(v)> gives the same number", abs(lhs2-rhs)/rhs, 1e-9)

def D(h, w): return r**h*w
def closed(u, v, ins, k):
    """ins: list of (h_i, p_i) with times h_i in [0,k]; closed formula of the book."""
    A = rho**k*np.exp(u@D(k, v))
    e = sum(u@D(k-h, p) - p@D(h, v) for h, p in ins)
    q = sum(p@D(abs(h-h2), p2) for h, p in ins for h2, p2 in ins)
    return A*np.exp(e - q/2)

# operator product for an ordered list [(p, gap)] (first entry acts first on the ket)
def op_matrix_element(u, v, lst):
    w = C(v)
    for pp, gap in lst:
        w = Wop(pp)@w
        for _ in range(gap): w = Kop@w
    return ip(C(u), w)
errs = []
for trial in range(6):
    n = rng.integers(2, 6)
    lst = [(0.35*rng.standard_normal(nmode), int(rng.choice([0, 0, 1, 2]))) for _ in range(n)]
    lst[-1] = (lst[-1][0], int(rng.integers(0, 3)))
    t, ins = 0, []
    for pp, gap in lst:
        ins.append((t, pp)); t += gap
    val = op_matrix_element(u, v, lst)
    ref = closed(u, v, ins, t)
    errs.append(abs(val-ref)/abs(ref))
report("A5 operator products (zero gaps, repeated rows) = closed formula", max(errs), 1e-8)

# ---------------------------------------------------------------- Part B
nm = 3
r = np.exp(-np.array([np.sqrt(2)/3, np.e/4, np.pi/3])); rho = 0.917
def D(h, w): return r**h*w
def iterate(u, v, lst):
    """direct iteration of the three rules; returns log of the matrix element"""
    logc, w = 0.0, v.copy()
    for pp, gap in lst:
        logc += -w@pp - pp@pp/2; w = w + pp          # insertion
        logc += gap*np.log(rho); w = D(gap, w)       # free steps
    return logc + u@w
errs = []
for trial in range(200):
    n = int(rng.integers(1, 9))
    lst = [(rng.standard_normal(nm), int(rng.choice([0, 0, 0, 1, 1, 2, 3]))) for _ in range(n)]
    u = rng.standard_normal(nm); v = rng.standard_normal(nm)
    t, ins = 0, []
    for pp, gap in lst:
        ins.append((t, pp)); t += gap
    k = t
    lg = iterate(u, v, lst)
    ref = k*np.log(rho) + u@D(k, v) + sum(u@D(k-h, p) - p@D(h, v) for h, p in ins) \
        - 0.5*sum(p@D(abs(h-h2), p2) for h, p in ins for h2, p2 in ins)
    errs.append(abs(lg-ref)/(1+abs(ref)))
report("B1 200 random lists: iteration of the rules = closed formula (log)", max(errs), 1e-11)

# wrong-sign variants must fail (so the test has power)
def variant(su, sv):
    e = []
    for trial in range(20):
        lst = [(rng.standard_normal(nm), int(rng.choice([0, 1, 2]))) for _ in range(4)]
        u = rng.standard_normal(nm); v = rng.standard_normal(nm)
        t, ins = 0, []
        for pp, gap in lst:
            ins.append((t, pp)); t += gap
        k = t
        ref = k*np.log(rho) + u@D(k, v) + sum(su*u@D(k-h, p) + sv*(p@D(h, v)) for h, p in ins) \
            - 0.5*sum(p@D(abs(h-h2), p2) for h, p in ins for h2, p2 in ins)
        e.append(abs(iterate(u, v, lst)-ref))
    return max(e)
bad = min(variant(-1, -1), variant(+1, +1), variant(-1, +1))
ok = bad > 1e-2; ok_all &= ok
print(f"{'PASS' if ok else 'FAIL'}  B2 the three other sign choices for the endpoint terms are rejected (min discrepancy {bad:.2e})")

# ---------------------------------------------------------------- Part C
# insertion-change formula: half rows b with total shifts w_b at times t_b; add p to row i
errs = []
for trial in range(200):
    n = int(rng.integers(1, 8))
    lst = [(rng.standard_normal(nm)*rng.integers(0, 2), int(rng.choice([0, 0, 1, 1, 2]))) for _ in range(n)]
    u = rng.standard_normal(nm); v = rng.standard_normal(nm); p = rng.standard_normal(nm)
    times, t = [], 0
    for pp, gap in lst:
        times.append(t); t += gap
    k = t
    i = int(rng.integers(0, n)); h = times[i]
    lst2 = list(lst); lst2[i] = (lst[i][0]+p, lst[i][1])
    change = iterate(u, v, lst2) - iterate(u, v, lst)
    pred = u@D(k-h, p) - p@D(h, v) - p@p/2 - sum(p@D(abs(h-times[b]), lst[b][0]) for b in range(n))
    errs.append(abs(change-pred)/(1+abs(pred)))
report("C1 insertion change = u.D_{k-h}p - p.D_h v - |p|^2/2 - sum_b p.D_{|h-t_b|}w_b", max(errs), 1e-11)
print("ALL PASS" if ok_all else "SOME FAIL")
