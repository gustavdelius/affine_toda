#!/usr/bin/env python3
"""Item 5, check T: Taylor coefficients of a product of half-row multipliers versus the
ordered-choice sum, in a model-independent finite-dimensional toy.

f(z) = <a| P_{2k-1} ... P_1 P_0 |b>,  P_b = V^{gap_b} * exp(z X) * Vert(Q_b)  (first half row acts first)
gaps after the half rows: 1,0,1,0,...  (blank k).  X = sum_s c_s E_s with commuting diagonal
unitary 'vertices' E_s (E_s E_t = E_{s+t} realised by characters).  Claim (SlabOrders/SlabCoefficient):
  f^{(l)}(0)/(2^l l!) = (1/(2^l l!)) sum over ordered l-tuples of (half row, s) of prod c_s *
                        <a| ... with E_s multiplied into the chosen half rows ... |b>
Independent route: exact truncated power series in z (matrix coefficients), no product rule.
Also checks f(1/2) = sum_l b_l (series converges) for the doubled activity.
"""
import numpy as np, itertools, math
rng = np.random.default_rng(20261215)
D = 6                                   # 'configurations' (diagonal basis)
nS = 3                                  # species x sites
theta = rng.normal(size=(nS, D))        # vertex phases: E_s = diag(exp(i theta_s))
c = rng.uniform(0.2, 0.9, size=nS)      # nonnegative row activities
V = rng.uniform(0.0, 1.0, size=(D, D)); V = V @ V.T / D   # positive free step
a = rng.normal(size=D) + 1j*rng.normal(size=D)
b = rng.normal(size=D) + 1j*rng.normal(size=D)
X = np.diag((c[:, None]*np.exp(1j*theta)).sum(0))

def blank(k):
    return [1, 0]*k                      # gap after each half row, ket -> bra

def matel(charges, gaps):
    """<a| prod (V^g diag(exp(i sum theta))) |b> with z = 0."""
    w = b.copy()
    for ch, g in zip(charges, gaps):
        w = np.exp(1j*(ch @ theta)) * w
        w = np.linalg.matrix_power(V, g) @ w
    return np.vdot(a, w)

def series(k, order):
    """Taylor coefficients of f(z) up to 'order' by exact power-series matrix products."""
    gaps = blank(k)
    # exp(zX) coefficients: X^n/n!
    eX = [np.linalg.matrix_power(X, n)/math.factorial(n) for n in range(order+1)]
    S = [np.eye(D, dtype=complex)] + [np.zeros((D, D), complex) for _ in range(order)]
    for g in gaps:
        Vg = np.linalg.matrix_power(V, g)
        newS = [np.zeros((D, D), complex) for _ in range(order+1)]
        for n in range(order+1):
            for m in range(order+1-n):
                newS[n+m] += Vg @ eX[m] @ S[n]
        S = newS
    return [np.vdot(a, S[n] @ b) for n in range(order+1)]   # f^{(n)}(0)/n!

def ordered(k, l):
    gaps = blank(k); nb = len(gaps)
    tot = 0
    for ch in itertools.product(range(nb), range(nS), repeat=l) if False else itertools.product(itertools.product(range(nb), range(nS)), repeat=l):
        charges = [np.zeros(nS) for _ in range(nb)]
        wgt = 1.0
        for (hb, s) in ch:
            charges[hb][s] += 1; wgt *= c[s]
        tot += wgt*matel(charges, gaps)
    return tot

ok_all = True
for k in (1, 2, 3):
    ser = series(k, 3)
    for l in (0, 1, 2, 3):
        if k == 3 and l == 3:
            pass
        lhs = ser[l]/2**l                         # f^{(l)}(0)/(2^l l!)
        rhs = ordered(k, l)/(2**l*math.factorial(l))
        ok = abs(lhs-rhs) <= 1e-10*max(1, abs(lhs))
        ok_all &= ok
        print(("PASS" if ok else "FAIL"), f"toy Taylor = ordered sum/(2^l l!)  k={k} l={l}  {lhs:.10g} vs {rhs:.10g}")
# f(1/2) = sum of b_l: the doubled multiplier at z=1/2 is the physical e^{X/2}
k = 2
ser = series(k, 40)
full = matel([np.zeros(nS)]*0 + [np.zeros(nS)]*(2*k), blank(k))  # placeholder, recomputed below
# direct physical value: <a| prod V^g e^{X/2} |b>
w = b.copy()
from scipy.linalg import expm
for g in blank(k):
    w = np.linalg.matrix_power(V, g) @ (expm(X/2) @ w)
phys = np.vdot(a, w)
approx = sum(ser[n]/2**n for n in range(41))
ok = abs(phys-approx) < 1e-10*abs(phys)
print(("PASS" if ok else "FAIL"), f"f(1/2) = sum_l f^(l)(0)/(2^l l!) (physical activity), k=2: {phys:.10g} vs {approx:.10g}")
