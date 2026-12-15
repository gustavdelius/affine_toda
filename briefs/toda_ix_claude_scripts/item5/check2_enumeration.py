#!/usr/bin/env python3
"""Item 5, checks 2 (first half) and 3: time bookkeeping, multiplicities, factorial.

f(zeta) = <a| (e^{zeta X} V e^{zeta X})^k |b>.  Acting on the ket, one factor is:
right multiplier (half row), V (one free step), left multiplier (half row), then gap 0
to the next factor.  Half rows listed ket -> bra therefore have gaps 1,0,1,0,...
and times 0,1,1,2,2,...,k-1,k-1,k.

Part A: enumerate ordered choices of half rows for k=1,2,3 and l=1,2,3; tabulate the
        multiplicity of every time tuple; compare with prod_i 2 eta_k(h_i).
Part B: exact Taylor coefficients with random matrices (X diagonal = a multiplication
        operator, V a generic matrix), by polynomial arithmetic in zeta, against
        (1/l!) sum over ORDERED l-tuples of half-row choices, and against the
        regrouped sum (1/l!) sum over ordered l-tuples of TIMES with weight prod 2 eta.
Part C: the same with X = sum_sigma b_sigma W_sigma (commuting diagonal 'vertices'):
        ordered tuples of (time, sigma) with weights prod b * 2 eta, divided by l!.
"""
import numpy as np, itertools, math
from collections import Counter
from fractions import Fraction
rng = np.random.default_rng(5)
ok_all = True
def say(ok, msg):
    global ok_all
    ok_all &= bool(ok)
    print(("PASS  " if ok else "FAIL  ") + msg)

def half_row_times(k):
    gaps = [1, 0]*k                       # gap AFTER each half row, ket -> bra
    t, out = 0, []
    for g in gaps:
        out.append(t); t += g
    return out, t                         # times, total duration
def eta(k, h):
    return Fraction(1) if 0 < h < k else (Fraction(1, 2) if h in (0, k) else Fraction(0))

# ---------------- Part A
for k in (1, 2, 3):
    times, dur = half_row_times(k)
    say(dur == k and times == sorted(times) and Counter(times) == Counter({h: (1 if h in (0, k) else 2) for h in range(k+1)}),
        f"A k={k}: half-row times {times}, duration {dur}; counts 1,2,...,2,1")
    for l in (1, 2, 3):
        mult = Counter(tuple(times[b] for b in choice)
                       for choice in itertools.product(range(2*k), repeat=l))
        good = all(mult.get(ht, 0) == math.prod(2*eta(k, h) for h in ht)
                   for ht in itertools.product(range(-1, k+3), repeat=l))
        tot = sum(mult.values()) == (2*k)**l
        say(good and tot, f"A k={k} l={l}: multiplicity of each time tuple = prod 2 eta_k(h_i); total {(2*k)**l} choices")
        if k <= 2 and l <= 2:
            print("        table (times) -> #ordered choices:", dict(sorted(mult.items())))

# ---------------- Part B / C : exact Taylor coefficients by truncated power series of matrices
n = 6
def series_exp_diag(x, order):            # coefficients of e^{zeta x}, x diagonal vector
    return [np.diag(x**m/math.factorial(m)) for m in range(order+1)]
def series_mul(A, B, order):
    return [sum(A[i]@B[m-i] for i in range(m+1)) for m in range(order+1)]
def const(M, order):
    return [M] + [np.zeros_like(M)]*order
def taylor(xdiag, V, k, order):
    E = series_exp_diag(xdiag, order)
    step = series_mul(series_mul(E, const(V, order), order), E, order)
    P = const(np.eye(n, dtype=complex), order)
    for _ in range(k): P = series_mul(step, P, order)
    return P                                   # P[l] = coefficient of zeta^l of the operator

V = rng.standard_normal((n, n)) + 1j*rng.standard_normal((n, n))
nsig = 3
Wd = [np.exp(1j*rng.uniform(0, 2*np.pi, n)) for _ in range(nsig)]   # unitary diagonal vertices
bw = rng.uniform(0.3, 1.2, nsig)                                     # positive activities
xdiag = sum(b*w for b, w in zip(bw, Wd))
bra = rng.standard_normal(n) + 1j*rng.standard_normal(n)
ket = rng.standard_normal(n) + 1j*rng.standard_normal(n)

def product_for_rows(k, rowdiag):
    """rowdiag[b] = diagonal inserted at half row b (ket->bra); gaps 1,0,..."""
    w = ket.copy()
    for b in range(2*k):
        w = rowdiag[b]*w
        if b % 2 == 0: w = V@w
    return bra@w
def product_for_times(k, tdiag):
    """tdiag[h] = diagonal multiplier at time h=0..k, placed by TIME"""
    w = ket.copy()
    for h in range(k+1):
        w = tdiag[h]*w
        if h < k: w = V@w
    return bra@w

for k in (1, 2, 3):
    order = 3
    P = taylor(xdiag, V, k, order)
    times, _ = half_row_times(k)
    for l in (1, 2, 3):
        exact = bra@(P[l]@ket)                       # f^{(l)}(0)/l!
        # (i) ordered choices of half rows, X inserted n_b times at half row b
        s1 = 0
        for choice in itertools.product(range(2*k), repeat=l):
            rd = [np.ones(n, dtype=complex) for _ in range(2*k)]
            for b in choice: rd[b] = rd[b]*xdiag
            s1 += product_for_rows(k, rd)
        s1 /= math.factorial(l)
        # (ii) regrouped: ordered tuples of (time, sigma), weight prod b_sigma * 2 eta_k(h)
        s2 = 0
        for zs in itertools.product(itertools.product(range(k+1), range(nsig)), repeat=l):
            wgt = math.prod(bw[s]*float(2*eta(k, h)) for h, s in zs)
            td = [np.ones(n, dtype=complex) for _ in range(k+1)]
            for h, s in zs: td[h] = td[h]*Wd[s]
            s2 += wgt*product_for_times(k, td)
        s2 /= math.factorial(l)
        e1 = abs(s1-exact)/abs(exact); e2 = abs(s2-exact)/abs(exact)
        say(e1 < 1e-11, f"B k={k} l={l}: f^(l)(0)/l! = (1/l!) sum over ordered half-row choices  (rel err {e1:.1e})")
        say(e2 < 1e-11, f"C k={k} l={l}: = (1/l!) sum over ordered (time,species) tuples with prod b*2eta  (rel err {e2:.1e})")
        # power: unordered (sorted-by-time only) tuples, or eta without endpoint halves, must fail
        s3 = 0
        for zs in itertools.product(itertools.product(range(k+1), range(nsig)), repeat=l):
            wgt = math.prod(bw[s]*2.0 for h, s in zs)
            td = [np.ones(n, dtype=complex) for _ in range(k+1)]
            for h, s in zs: td[h] = td[h]*Wd[s]
            s3 += wgt*product_for_times(k, td)
        s3 /= math.factorial(l)
        say(abs(s3-exact)/abs(exact) > 1e-3, f"  power k={k} l={l}: dropping the endpoint halves is detected")
print("ALL PASS" if ok_all else "SOME FAIL")
