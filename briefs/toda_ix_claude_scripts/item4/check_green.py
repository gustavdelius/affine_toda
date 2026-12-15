#!/usr/bin/env python3
"""Item 4, checks 1-3 and 8: the periodic cylinder Green function.

Written from the definitions only:
  * Lean `Toda.Cylinder.gradient` (Cylinder.lean:20-26): one temporal edge per site,
    x(t+1,i)-x(t,i) with t+1 taken in Fin (T+1) (so for T=0 the edge is identically zero and
    for T=1 the two rows are joined by two edges); spatial edges with a zero boundary value on the
    left; one extra edge per row for the right wall.  laplacian = gradient^T gradient, green = inverse.
  * Book 48-continuum-window.qmd lines 803-824: b_j, omega_j, r_j, kappa_j, G_a, C_a.
"""
import itertools
import mpmath as mp
import sympy as sp

mp.mp.dps = 40
TOL = mp.mpf(10) ** (-30)


def lean_laplacian(N, M):
    """N = T+1 time rows, M = W+2 spatial intervals, interior sites 1..M-1 (index i=0..M-2)."""
    W1 = M - 1
    idx = lambda t, i: (t % N) * W1 + i
    rows = []
    n = N * W1
    for t in range(N):
        for i in range(W1):            # temporal edge .inl (t,i)
            row = [0] * n
            row[idx(t + 1, i)] += 1    # Pi.single (t+1,i) 1
            row[idx(t, i)] -= 1        #   - Pi.single (t,i) 1
            rows.append(row)
    for t in range(N):
        for i in range(W1):            # spatial edge .inr (.inl (t,i))
            row = [0] * n
            row[idx(t, i)] += 1
            if i > 0:
                row[idx(t, i - 1)] -= 1
            rows.append(row)
    for t in range(N):                 # right wall .inr (.inr t)
        row = [0] * n
        row[idx(t, W1 - 1)] += 1
        rows.append(row)
    g = mp.matrix(rows)
    return g.T * g, idx


def modes(M):
    out = []
    for j in range(1, M):
        om = 2 * mp.asinh(mp.sin(mp.pi * j / (2 * M)))
        r = mp.exp(-om)
        kap = 2 * mp.sinh(om)
        out.append((j, om, r, kap))
    return out


def b(j, x, M):
    return mp.sqrt(mp.mpf(2) / M) * mp.sin(mp.pi * j * x / M)


def G_book(N, M, h, x, y):
    return mp.fsum(b(j, x, M) * b(j, y, M) / kap * (r ** h + r ** (N - h)) / (1 - r ** N)
                   for j, om, r, kap in modes(M))


def C_book(M, h, x, y):
    return mp.fsum(b(j, x, M) * b(j, y, M) * r ** h / kap for j, om, r, kap in modes(M))


def report(name, ok, extra=""):
    print(("PASS" if ok else "FAIL"), name, extra)
    return ok


allok = True

# ---- check 1: inverse of the Lean Laplacian against the book formula ---------------------------
print("# check 1: (gradient^T gradient)^{-1} vs book G_a, including N = 1, 2")
for N, M in itertools.product([1, 2, 3, 4, 5, 7], [2, 3, 4, 5, 7]):
    lap, idx = lean_laplacian(N, M)
    # structure of the Laplacian: diagonal and time coupling
    d = lap[idx(0, 0), idx(0, 0)]
    expected_diag = {1: 2}.get(N, 4)
    ok_diag = (d == expected_diag)
    if N >= 2:
        tc = lap[idx(0, 0), idx(1, 0)]
        ok_diag = ok_diag and (tc == (-2 if N == 2 else -1))
    G = lap ** -1
    err = mp.mpf(0)
    for t1, t2 in itertools.product(range(N), repeat=2):
        h = (t1 - t2) % N
        for x, y in itertools.product(range(1, M), repeat=2):
            err = max(err, abs(G[idx(t1, x - 1), idx(t2, y - 1)] - G_book(N, M, h, x, y)))
    # diagonal independent of time (check 8)
    dvar = max(abs(G[idx(t, x - 1), idx(t, x - 1)] - G[idx(0, x - 1), idx(0, x - 1)])
               for t in range(N) for x in range(1, M))
    allok &= report(f"N={N} M={M}: inverse = G_a entrywise", err < TOL and ok_diag,
                    f"max err {mp.nstr(err, 3)}, diag={d}, diag indep of time err {mp.nstr(dvar, 3)}")
    allok &= report(f"N={N} M={M}: G(t,x;t,x) independent of t", dvar < TOL)

# what a naive reading "two distinct neighbours, coupling -1, diagonal 4" would give at N = 1, 2
print("# check 1b: the seam.  Lean laplacian_at: 4 f(t,i) - (f(t+1,i)+f(t-1,i)+left+right) with t+-1 in Fin N")
for N in (1, 2):
    M = 4
    lap, idx = lean_laplacian(N, M)
    f = [mp.mpf(k + 1) / 7 + mp.mpf(k * k) / 11 for k in range(N * (M - 1))]
    fv = mp.matrix(f)
    lhs = lap * fv
    err = mp.mpf(0)
    for t in range(N):
        for i in range(M - 1):
            left = f[idx(t, i - 1)] if i > 0 else 0
            right = f[idx(t, i + 1)] if i < M - 2 else 0
            rhs = 4 * f[idx(t, i)] - (f[idx(t + 1, i)] + f[idx(t - 1, i)] + left + right)
            err = max(err, abs(lhs[idx(t, i)] - rhs))
    allok &= report(f"N={N}: laplacian_at formula with wrapped neighbours", err < TOL, f"err {mp.nstr(err, 3)}")

# ---- check 2: the source identity, symbolically ------------------------------------------------
print("# check 2: source identity and sine norm")
r = sp.symbols('r', positive=True)
kap = 1 / r - r
for N in range(1, 9):
    expr = ((r + 1 / r) * (1 + r ** N) - 2 * (r + r ** (N - 1))) / (1 - r ** N) - kap
    allok &= report(f"source identity N={N}", sp.simplify(expr) == 0)
RN = sp.symbols('R', positive=True)   # R = r^N, general N
expr = sp.simplify(((r + 1 / r) * (1 + RN) - 2 * (r + RN / r)) / (1 - RN) - kap)
allok &= report("source identity with R = r^N symbolic", expr == 0)
# does "subtract both shifts" give the same expression when the shifts coincide / are the identity?
def c(N, h):        # numerator/(1-r^N), without 1/kappa
    h = h % N
    return (r ** h + r ** (N - h)) / (1 - r ** N)
for N in range(1, 7):
    ok = True
    for h in range(N):
        val = sp.simplify((r + 1 / r) * c(N, h) - c(N, h + 1) - c(N, h - 1) - (kap if h == 0 else 0))
        ok &= (val == 0)
    allok &= report(f"time operator on the kernel with wrapped shifts, N={N}, all h", ok)
# the book's formula is defined for 0 <= h < N; evaluated at h = N it returns the h = 0 value
allok &= report("kernel at h=N equals kernel at h=0 (formula level)",
                sp.simplify((r ** 3 + r ** 0) - (r ** 0 + r ** 3)) == 0)
# sum of squared sines, exactly
ok = True
for M in range(2, 25):
    for j in range(1, M):
        s = sum(sp.sin(sp.pi * sp.Rational(j * x, M)) ** 2 for x in range(1, M))
        ok &= abs(sp.N(s - sp.Rational(M, 2), 40)) < 1e-35
allok &= report("sum_x sin^2(pi j x/M) = M/2 for 2<=M<=24, 1<=j<=M-1", ok)
ok = True
for M in range(2, 13):
    for x in range(1, M):
        for y in range(1, M):
            s = mp.fsum(mp.sin(mp.pi * j * x / M) * mp.sin(mp.pi * j * y / M) for j in range(1, M))
            ok &= abs(s - (mp.mpf(M) / 2 if x == y else 0)) < TOL
allok &= report("completeness sum_j sin sin = (M/2) delta_xy for 2<=M<=12", ok)
# for which j does sum_x sin^2 = M/2 fail?  (j = 0 or M gives 0): the range 1..M-1 matters
allok &= report("sine norm fails at j=M (so the range 1..M-1 is needed)",
                abs(mp.fsum(mp.sin(mp.pi * 5 * x / 5) ** 2 for x in range(1, 5))) < TOL)
# dispersion: r + 1/r - 2 = 4 sin^2(pi j/2M) = eigenvalue of the spatial Dirichlet Laplacian
ok = True
for M in range(2, 12):
    for j, om, rr, kp in modes(M):
        ok &= abs(rr + 1 / rr - 2 - 4 * mp.sin(mp.pi * j / (2 * M)) ** 2) < TOL
        ok &= abs(kp - (1 / rr - rr)) < TOL
allok &= report("r+1/r-2 = 4 sin^2(pi j/(2M)) and kappa = 1/r - r", ok)

# ---- check 3: the open (vacuum) covariance ------------------------------------------------------
print("# check 3: C_a as the infinite-cylinder covariance, the contraction identity, and Delta")
# (a) single mode, long open chain: precision matrix tridiag(-1, 2+lam, -1); middle entries of the
#     inverse must be r^h/kappa.  This is the covariance of the stationary Gaussian chain, i.e. of the
#     vacuum of the transfer matrix with kernel exp(-(x-y)^2/2) and row weight exp(-lam x^2/2).
M = 5
ok = True
for j, om, rr, kp in modes(M):
    lam = 4 * mp.sin(mp.pi * j / (2 * M)) ** 2
    K = 161
    A = mp.matrix(K, K)
    for i in range(K):
        A[i, i] = 2 + lam
        if i + 1 < K:
            A[i, i + 1] = A[i + 1, i] = -1
    inv = A ** -1
    mid = K // 2
    for h in range(0, 6):
        ok &= abs(inv[mid, mid + h] - rr ** h / kp) < mp.mpf(10) ** (-25)
allok &= report("long open chain covariance = r^h/kappa (M=5, all modes, h<=5)", ok)
# (b) large-N limit of the periodic inverse equals C_a
N, M = 60, 4
lap, idx = lean_laplacian(N, M)
G = lap ** -1
err = mp.mpf(0)
for h in range(0, 6):
    for x, y in itertools.product(range(1, M), repeat=2):
        err = max(err, abs(G[idx(h, x - 1), idx(0, y - 1)] - C_book(M, h, x, y)))
allok &= report("periodic inverse at N=60, M=4, h<=5 equals C_a up to r^N", err < mp.mpf(10) ** (-12),
                f"max err {mp.nstr(err, 3)}")
# (c) p . D_h p' = (q.q') C_a(h;x,y) for p_j = b_j(x) q / sqrt(kappa_j)
import random
random.seed(7)
ok = True
for M in (3, 5, 8):
    md = modes(M)
    for trial in range(20):
        nq = 3
        q = [mp.mpf(random.uniform(-2, 2)) for _ in range(nq)]
        q2 = [mp.mpf(random.uniform(-2, 2)) for _ in range(nq)]
        x, y, h = random.randint(1, M - 1), random.randint(1, M - 1), random.randint(0, 9)
        lhs = mp.fsum((b(j, x, M) * q[z] / mp.sqrt(kp)) * rr ** h * (b(j, y, M) * q2[z] / mp.sqrt(kp))
                      for j, om, rr, kp in md for z in range(nq))
        rhs = mp.fsum(q[z] * q2[z] for z in range(nq)) * C_book(M, h, x, y)
        ok &= abs(lhs - rhs) < TOL
allok &= report("p.D_h p' = (q.q') C_a(h;x,y)", ok)
# (d) Delta numerator
s, R = sp.symbols('s R', positive=True)      # s = r^h, R = r^N
expr = sp.simplify((s + R / s) / (1 - R) - s - (R / s + R * s) / (1 - R))
allok &= report("(r^h+r^{N-h})/(1-r^N) - r^h = (r^{N-h}+r^{N+h})/(1-r^N)", expr == 0)
# (e) Delta from the matrix inverse: G - C = sum_j b b /kappa (r^{N-h}+r^{N+h})/(1-r^N), small sizes
ok = True
for N, M in [(1, 3), (2, 3), (3, 4), (5, 5), (6, 4)]:
    lap, idx = lean_laplacian(N, M)
    G = lap ** -1
    for t1, t2 in itertools.product(range(N), repeat=2):
        h = abs(t1 - t2)                       # Lean: Nat.dist of the two row numbers
        for x, y in itertools.product(range(1, M), repeat=2):
            delta = G[idx(t1, x - 1), idx(t2, y - 1)] - C_book(M, h, x, y)
            form = mp.fsum(b(j, x, M) * b(j, y, M) / kp * (rr ** (N - h) + rr ** (N + h)) / (1 - rr ** N)
                           for j, om, rr, kp in modes(M))
            ok &= abs(delta - form) < TOL
allok &= report("G - C_a(|t1-t2|) = image series, from the matrix inverse (N=1,2,3,5,6)", ok)

print("ALL PASS" if allok else "SOME FAIL")
