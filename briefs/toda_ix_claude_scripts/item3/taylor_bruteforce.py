"""Item 3, check 5 (abstract part).

Brute-force test of the 'ordered choices' description of the Taylor
coefficients of  f(zeta) = <y, (e^{zeta X} K e^{zeta X})^k x>,
with K an arbitrary matrix standing in for V_{a,0} and
X = sum_j b_j D_j a sum of commuting diagonal 'vertices' D_j (j = site x species).

Claim in the book (48-continuum-window.qmd, 'The positive orders as finite sums'):
  f^{(l)}(0) = sum over l ordered choices (half row, j) of
               prod b_j * <y, [slab with the chosen vertices on the chosen half rows] x>,
  with 2k half rows, in order from ket to bra, gap 1 (one K) after the first half
  of each pair and gap 0 after the second.  b_{i,l} = f^{(l)}(0) / (2^l l!).
Regrouped by time row h = 0..k: multiplicity 2*eta_k(h), eta = 1/2 at the ends, 1 inside.

Written from the definitions; does not use the book's scripts.
"""
import itertools
import math
import numpy as np

rng = np.random.default_rng(20261215)
n = 5          # dimension of the stand-in slice space
m = 3          # number of (site, species) labels
K = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
# diagonal vertices: unimodular entries, like e^{i q.x} on a grid
D = [np.exp(1j * rng.uniform(0, 2 * np.pi, size=n)) for _ in range(m)]
b = rng.uniform(0.2, 0.9, size=m)          # positive row activities
X = sum(bj * Dj for bj, Dj in zip(b, D))   # diagonal of X
x = rng.normal(size=n) + 1j * rng.normal(size=n)
y = rng.normal(size=n) + 1j * rng.normal(size=n)


def f(zeta, k):
    E = np.exp(zeta * X)
    v = x.copy()
    for _ in range(k):
        v = E * (K @ (E * v))
    return np.vdot(y, v)


def taylor(k, lmax, npts=128, rad=0.7):
    """Taylor coefficients f^{(l)}(0)/l! by the trapezoid rule on a circle."""
    th = 2 * np.pi * np.arange(npts) / npts
    vals = np.array([f(rad * np.exp(1j * t), k) for t in th])
    c = np.fft.fft(vals) / npts
    return [c[l] / rad**l for l in range(lmax + 1)]


def slab_element(k, halfcharges):
    """<y, M_{2k} K^0 ... M_2 K^0 M_1' ...> : half rows 1..2k from the ket,
    after odd half rows one K (gap 1), after even half rows none (gap 0)."""
    v = x.copy()
    for h in range(2 * k):
        v = halfcharges[h] * v
        if h % 2 == 0:
            v = K @ v
    return np.vdot(y, v)


def ordered_sum(k, l):
    total = 0.0
    labels = list(itertools.product(range(2 * k), range(m)))
    for choice in itertools.product(labels, repeat=l):
        mult = [np.ones(n, dtype=complex) for _ in range(2 * k)]
        w = 1.0
        for (h, j) in choice:
            mult[h] = mult[h] * D[j]
            w *= b[j]
        total += w * slab_element(k, mult)
    return total


def regrouped_sum(k, l):
    """Same sum by time rows 0..k with multiplicity 2*eta_k(h)."""
    total = 0.0
    labels = list(itertools.product(range(k + 1), range(m)))
    for choice in itertools.product(labels, repeat=l):
        mult = [np.ones(n, dtype=complex) for _ in range(k + 1)]
        w = 1.0
        for (h, j) in choice:
            mult[h] = mult[h] * D[j]
            w *= b[j] * (1.0 if (h == 0 or h == k) else 2.0)
        v = mult[0] * x
        for h in range(1, k + 1):
            v = mult[h] * (K @ v)
        total += w * np.vdot(y, v)
    return total


ok_all = True
for k in (1, 2, 3):
    c = taylor(k, 3)
    for l in (1, 2, 3):
        if k == 3 and l == 3:
            continue  # 18^3 terms is fine too, but keep it quick
        s = ordered_sum(k, l)
        r = regrouped_sum(k, l)
        lhs = c[l] * math.factorial(l)          # f^{(l)}(0)
        e1 = abs(lhs - s) / abs(lhs)
        e2 = abs(lhs - r) / abs(lhs)
        good = e1 < 1e-9 and e2 < 1e-9
        ok_all &= good
        print(f"{'PASS' if good else 'FAIL'}  k={k} l={l}: f^(l)(0)={lhs:.10f}  "
              f"ordered={s:.10f}  rel.err={e1:.1e}  time-row regrouping rel.err={e2:.1e}")

# the physical point: sum_l b_l = f(1/2), with b_l = f^{(l)}(0)/(2^l l!)
for k in (1, 2, 3):
    c = taylor(k, 60, npts=256, rad=1.0)
    s = sum(c[l] / 2**l for l in range(61))
    good = abs(s - f(0.5, k)) / abs(f(0.5, k)) < 1e-10
    ok_all &= good
    print(f"{'PASS' if good else 'FAIL'}  k={k}: sum_l f^(l)(0)/(2^l l!) = f(1/2), rel.err "
          f"{abs(s - f(0.5, k)) / abs(f(0.5, k)):.1e}")
    # Cauchy bound |b_l| <= M 2^{-l}, M = max over |zeta|=1 of |f|
    th = 2 * np.pi * np.arange(720) / 720
    M = max(abs(f(np.exp(1j * t), k)) for t in th)
    worst = max(abs(c[l]) / 2**l / (M * 2.0**-l) for l in range(40))
    good = worst <= 1 + 1e-9
    ok_all &= good
    print(f"{'PASS' if good else 'FAIL'}  k={k}: max_l |b_l| / (M 2^-l) = {worst:.4f} <= 1")

print("ALL PASS" if ok_all else "SOME FAIL")
