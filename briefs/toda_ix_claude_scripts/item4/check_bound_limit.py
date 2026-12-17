#!/usr/bin/env python3
"""Item 4, checks 4-6: the mode bound for a h <= 1/2, the continuum limit of Delta_a, the method of
images, and the shift vectors p_j.  Written from book lines 826-836 and the Lean statements
`delta_bound`, `capImage`, `delta_limit`, `continuumImage`, `point_bound`, `point_limit`."""
import math
import random
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 30
random.seed(11)


def report(name, ok, extra=""):
    print(("PASS" if ok else "FAIL"), name, extra)
    return ok


def mode(j, M):
    om = 2 * mp.asinh(mp.sin(mp.pi * j / (2 * M)))
    return om, mp.exp(-om), 2 * mp.sinh(om)


def term(N, M, j, h, x, y):
    """Mode-j contribution to Delta_a = G_a - C_a (book line 826)."""
    om, r, kap = mode(j, M)
    bb = (mp.mpf(2) / M) * mp.sin(mp.pi * j * x / M) * mp.sin(mp.pi * j * y / M)
    return bb / kap * (r ** (N - h) + r ** (N + h)) / (1 - r ** N)


def cap(L, j):
    return 2 * mp.exp(-mp.mpf(j) / (2 * L)) / (1 - mp.exp(-1 / mp.mpf(L)))


allok = True
print("# check 4: |mode j of Delta_a| <= 2 e^{-j/(2L)}/(1-e^{-1/L}) for 0 <= a h <= 1/2")
worst = mp.mpf(0)
steps_ok = True
count = 0
for L in [Fraction(1, 2), Fraction(2, 3), Fraction(1), Fraction(3, 2), Fraction(7, 3), Fraction(5), Fraction(1, 5)]:
    Lf = mp.mpf(L.numerator) / L.denominator
    for mult in range(1, 13):
        N = L.denominator * mult
        M = L.numerator * mult
        if M < 2:
            continue
        for j in range(1, M):
            om, r, kap = mode(j, M)
            # the individual steps of the book's argument
            steps_ok &= (om >= mp.mpf(j) / M)                          # omega_j >= j/M
            steps_ok &= (2 / (M * kap) <= mp.mpf(1) / j)               # 2/(M kappa_j) <= 1/j
            steps_ok &= (1 - r ** N >= 1 - mp.exp(-1 / Lf))            # denominator
            hs = sorted(set([0, 1, N // 4, N // 2 - 1, N // 2]) & set(range(0, N // 2 + 1)))
            for h in hs:                                               # a h <= 1/2  <=>  h <= N/2
                steps_ok &= (r ** (N - h) <= mp.exp(-mp.mpf(j) / (2 * Lf)) * (1 + mp.mpf(10) ** -25))
                pts = [(x, x) for x in (1, M // 2, M - 1) if 1 <= x <= M - 1]
                pts += [(random.randint(1, M - 1), random.randint(1, M - 1)) for _ in range(3)]
                for x, y in pts:
                    v = abs(term(N, M, j, h, x, y))
                    c = cap(Lf, j)
                    worst = max(worst, v / c)
                    count += 1
                    if v > c:
                        steps_ok = False
allok &= report(f"mode bound and its four steps, {count} cases, 7 rational L, a h = 1/2 and coincident sites included",
                steps_ok, f"max ratio term/cap = {mp.nstr(worst, 6)}")

# exhaustive small case, all h <= N/2, all x, y, all j
ok = True
worst = mp.mpf(0)
for N, M in [(2, 3), (4, 6), (6, 9), (3, 2), (6, 4), (9, 6), (1, 2), (1, 5), (2, 2), (5, 5), (8, 8)]:
    L = mp.mpf(M) / N
    for j in range(1, M):
        for h in range(0, N // 2 + 1):
            for x in range(1, M):
                for y in range(1, M):
                    v = abs(term(N, M, j, h, x, y))
                    worst = max(worst, v / cap(L, j))
                    ok &= v <= cap(L, j)
allok &= report("exhaustive small meshes (incl. N=1,2)", ok, f"max ratio {mp.nstr(worst, 6)}")
# the sum bound of Lean delta_bound: |Delta| <= sum_{j>=1} cap(L,j) (Lean index j+1)
ok = True
for N, M in [(4, 6), (6, 4), (10, 15), (12, 8)]:
    L = mp.mpf(M) / N
    tot = mp.nsum(lambda j: cap(L, j), [1, mp.inf])
    closed = 2 * mp.exp(-1 / (2 * L)) / ((1 - mp.exp(-1 / (2 * L))) * (1 - mp.exp(-1 / L)))
    ok &= abs(tot - closed) < mp.mpf(10) ** -20
    for h in range(0, N // 2 + 1):
        for x in range(1, M):
            for y in range(1, M):
                d = mp.fsum(term(N, M, j, h, x, y) for j in range(1, M))
                ok &= abs(d) <= tot
allok &= report("|Delta_a| <= sum_j cap (delta_bound), sum = 2e^{-1/2L}/((1-e^{-1/2L})(1-e^{-1/L}))", ok)
# the bound is NOT claimed beyond a h = 1/2; show how it behaves there (information only)
N, M = 12, 12
L = mp.mpf(1)
viol = [(j, h) for j in range(1, M) for h in range(N // 2 + 1, N)
        if abs(term(N, M, j, h, 6, 6)) > cap(L, j)]
print(f"INFO  beyond a h = 1/2 (N=M=12, x=y=6): mode bound violated for (j,h) in {viol[:6]}{'...' if len(viol) > 6 else ''}")

print("# check 5: continuum limit of Delta_a and the method of images")


def continuum(L, s, X, Y, jmax=400):
    tot = mp.mpf(0)
    for j in range(1, jmax):
        nu = j * mp.pi / L
        tot += mp.sin(nu * X) * mp.sin(nu * Y) / (L * nu) * (mp.exp(-(1 - s) * nu) + mp.exp(-(1 + s) * nu)) / (1 - mp.exp(-nu))
    return tot


def strip_green(L, tau, X, Y):
    """Dirichlet Green function of -Laplace on the strip 0<X<L, closed form (image of a log):
    (1/4pi) log[(cosh(pi tau/L) - cos(pi (X+Y)/L)) / (cosh(pi tau/L) - cos(pi (X-Y)/L))]."""
    c = mp.cosh(mp.pi * tau / L)
    return mp.log((c - mp.cos(mp.pi * (X + Y) / L)) / (c - mp.cos(mp.pi * (X - Y) / L))) / (4 * mp.pi)


# (a) mode expansion of the strip Green function against the closed form (fixes the prefactor 1/(L nu))
ok = True
for L, tau, X, Y in [(mp.mpf(3) / 2, mp.mpf('0.37'), mp.mpf('0.41'), mp.mpf('1.13')),
                     (mp.sqrt(2), mp.mpf('0.21'), mp.mpf('0.3'), mp.mpf('0.9'))]:
    ser = mp.fsum(mp.sin(j * mp.pi * X / L) * mp.sin(j * mp.pi * Y / L) * mp.exp(-j * mp.pi * tau / L) / (j * mp.pi)
                  for j in range(1, 2000))          # 1/(L nu_j) = 1/(j pi)
    ok &= abs(ser - strip_green(L, tau, X, Y)) < mp.mpf(10) ** -20
allok &= report("strip Green function: sum_j sin sin e^{-nu|tau|}/(L nu) = closed form (-Laplace G = delta)", ok)
# (b) image sum over n != 0 equals the displayed series
ok = True
for L, s, X, Y in [(mp.mpf(3) / 2, mp.mpf('0.3'), mp.mpf('0.41'), mp.mpf('1.13')),
                   (mp.sqrt(2), mp.mpf('0.5'), mp.mpf('0.3'), mp.mpf('0.9')),
                   (mp.mpf(2) / 3, mp.mpf(0), mp.mpf('0.25'), mp.mpf('0.25')),
                   (mp.mpf(1), mp.mpf('0.13'), mp.mpf('0.6'), mp.mpf('0.6'))]:
    img = mp.fsum(strip_green(L, abs(s + n), X, Y) for n in range(-80, 81) if n != 0)
    ser = continuum(L, s, X, Y)
    ok &= abs(img - ser) < mp.mpf(10) ** -18
    print(f"   L={mp.nstr(L,5)} s={mp.nstr(s,3)} X={mp.nstr(X,3)} Y={mp.nstr(Y,3)}: images {mp.nstr(img,15)} series {mp.nstr(ser,15)}")
allok &= report("sum over time images n != 0 of the strip Green function = displayed series (incl. s=0, X=Y)", ok)
# (c) refining sequence
ok = True
for L, s, X, Y in [(Fraction(3, 2), mp.mpf('0.3'), mp.mpf('0.41'), mp.mpf('1.13')),
                   (Fraction(2, 3), mp.mpf('0.5'), mp.mpf('0.25'), mp.mpf('0.25')),
                   (Fraction(1), mp.mpf(0), mp.mpf('0.6'), mp.mpf('0.6'))]:
    Lf = mp.mpf(L.numerator) / L.denominator
    lim = continuum(Lf, s, X, Y)
    errs = []
    for mult in (8, 32, 128, 512):
        N = L.denominator * mult
        M = L.numerator * mult
        h = min(int(mp.floor(s * N)), N // 2)
        x = max(1, min(M - 1, int(mp.nint(X * N))))
        y = max(1, min(M - 1, int(mp.nint(Y * N))))
        d = mp.fsum(term(N, M, j, h, x, y) for j in range(1, M))
        errs.append(abs(d - lim))
    dec = all(errs[i + 1] < errs[i] for i in range(len(errs) - 1)) and errs[-1] < mp.mpf('2e-3')
    ok &= dec
    print(f"   L={L} s={mp.nstr(s,3)}: limit {mp.nstr(lim,12)}, errors {[mp.nstr(e,3) for e in errs]}")
allok &= report("Delta_a -> continuum series along refining meshes (errors decrease)", ok)
# (d) omega_j/a -> nu_j and kappa_j/a -> 2 nu_j; prefactor b b/kappa -> sin sin/(L nu)
ok = True
L = Fraction(3, 2)
Lf = mp.mpf(3) / 2
for j in (1, 2, 5):
    prev = None
    for mult in (10, 100, 1000, 10000):
        N, M = 2 * mult, 3 * mult
        om, r, kap = mode(j, M)
        e = abs(om * N - j * mp.pi / Lf) + abs(kap * N - 2 * j * mp.pi / Lf)
        if prev is not None:
            ok &= e < prev
        prev = e
    ok &= prev < mp.mpf('1e-6')
allok &= report("omega_j/a -> nu_j and kappa_j/a -> 2 nu_j", ok)

print("# check 6: the shift vectors")
ok = True
worst = mp.mpf(0)
for M in (2, 3, 5, 9, 30, 200):
    for j in range(1, M):
        om, r, kap = mode(j, M)
        for x in set([1, M // 2 or 1, M - 1, random.randint(1, M - 1)]):
            amp = abs(mp.sqrt(mp.mpf(2) / M) * mp.sin(mp.pi * j * x / M) / mp.sqrt(kap))   # |p_j|/|q|
            worst = max(worst, amp * mp.sqrt(j))
            ok &= amp <= 1 / mp.sqrt(j)
allok &= report("|b_j(x)|/sqrt(kappa_j) <= 1/sqrt(j) (so |p_{j,z}| <= |q_z|/sqrt j)", ok,
                f"max of sqrt(j)|b_j|/sqrt(kappa_j) = {mp.nstr(worst, 6)}")
ok = True
Lf = mp.mpf(3) / 2
X = mp.mpf('0.41')
for j in (1, 3, 7):
    nu = j * mp.pi / Lf
    lim = mp.sin(nu * X) / mp.sqrt(Lf * nu)
    prev = None
    for mult in (10, 100, 1000, 10000):
        N, M = 2 * mult, 3 * mult
        x = int(mp.nint(X * N))
        om, r, kap = mode(j, M)
        e = abs(mp.sqrt(mp.mpf(2) / M) * mp.sin(mp.pi * j * x / M) / mp.sqrt(kap) - lim)
        if prev is not None:
            ok &= e < prev
        prev = e
    ok &= prev < mp.mpf('1e-3')
allok &= report("b_j(x)/sqrt(kappa_j) -> sin(nu_j X)/sqrt(L nu_j)", ok)

print("ALL PASS" if allok else "SOME FAIL")
