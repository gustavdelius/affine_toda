"""Check 1: invert the cylinder Laplacian built as in Cylinder.lean and compare with
the book's G_a and Lean's spatial_green (cycleValue), including the seams N = 1, 2."""
import numpy as np
from common import *

def cycleValue(r, N, h):           # CycleMode.lean, written out again
    return (r**h + r**(N - h)) / ((1 - r**N) * (1 / r - r))

def lean_spatial_green(N, M, tx, x, ty, y):
    # spatial_green: 2/width * sum_j mode j y * timeKernel(decay j)(tx - ty mod N) * mode j x
    W = M - 2; width = W + 2
    tot = 0.0
    for jl in range(W + 1):                        # Lean index jl, coord = jl+1
        theta = (jl + 1) * np.pi / width
        gap = 2 * np.sin(theta / 2)
        rate = 2 * np.arcsinh(gap / 2)
        r = np.exp(-rate)
        tot += np.sin(y * theta) * cycleValue(r, N, (tx - ty) % N) * np.sin(x * theta)
    return 2 / width * tot

worst = {}
for N in range(1, 8):
    for M in range(2, 9):
        Gm, Lap, idx = green_matrix(N, M)
        e1 = e2 = e3 = 0.0
        for tx in range(N):
            for ty in range(N):
                for x in range(1, M):
                    for y in range(1, M):
                        g = Gm[idx(tx, x), idx(ty, y)]
                        e1 = max(e1, abs(g - lean_spatial_green(N, M, tx, x, ty, y)))
                        hd = (tx - ty) % N
                        e2 = max(e2, abs(g - G_book(N, M, hd, x, y)))
                        # book also uses h = |h_i - h_j| (not mod N); symmetric under h -> N-h
                        e3 = max(e3, abs(g - G_book(N, M, abs(tx - ty), x, y)))
        diag_t = max(abs(Gm[idx(t, x), idx(t, x)] - Gm[idx(0, x), idx(0, x)]) for t in range(N) for x in range(1, M))
        worst[(N, M)] = (e1, e2, e3, diag_t)
        report(f"N={N} M={M}: inv(D^T D) = Lean spatial_green, = book G_a(h mod N), = book G_a(|dh|); diag t-indep",
               max(e1, e2, e3, diag_t) < 1e-10, f"errs {e1:.1e} {e2:.1e} {e3:.1e} {diag_t:.1e}")

# Seam structure: N=1 has no time coupling; N=2 has a doubled bond.
for N in (1, 2):
    M = 5
    _, Lap, idx = green_matrix(N, M)
    n = M - 1
    tpart = Lap - np.kron(np.eye(N), Lap[:n, :n] if N == 1 else (Lap[:n, :n] - 2 * np.eye(n)))
    if N == 1:
        # spatial Dirichlet Laplacian only
        S = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
        report("N=1: Laplacian = spatial Dirichlet second difference (time edges vanish)", np.allclose(Lap, S))
    else:
        S = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
        T2 = np.array([[2., -2.], [-2., 2.]])
        report("N=2: Laplacian = I_2 (x) S + [[2,-2],[-2,2]] (x) I (doubled bond)",
               np.allclose(Lap, np.kron(np.eye(2), S) + np.kron(T2, np.eye(n))))

# Method of images on the lattice: G(h) = sum_n C(|h+nN|), identifies C as infinite-cylinder covariance
err = 0.0
for N in (1, 2, 3, 5):
    for M in (2, 3, 4, 6):
        for h in range(N):
            for x in range(1, M):
                for y in range(1, M):
                    s = sum(C_book(M, abs(h + n * N), x, y) for n in range(-400, 401))
                    err = max(err, abs(s - G_book(N, M, h, x, y)))
report("lattice images: G_a(h) = sum_{n in Z} C_a(|h+nN|)", err < 1e-10, f"err {err:.1e}")

# C as the infinite-strip lattice covariance: large periodic N, entries at small separation
M = 4; N = 120
Gm, Lap, idx = green_matrix(N, M)
err = max(abs(Gm[idx(h, x), idx(0, y)] - C_book(M, h, x, y)) for h in range(0, 6) for x in range(1, M) for y in range(1, M))
report("C_a(h;x,y) = infinite-time lattice Green (N=120, M=4, h<=5)", err < 1e-12, f"err {err:.1e}")

# Delta = G - C(dist) equals the book numerator (r^{N-h}+r^{N+h})/(1-r^N), from the inverted matrix
err = 0.0
for N in range(1, 8):
    for M in range(2, 8):
        Gm, Lap, idx = green_matrix(N, M)
        for tx in range(N):
            for ty in range(N):
                for x in range(1, M):
                    for y in range(1, M):
                        h = abs(tx - ty)
                        d = Gm[idx(tx, x), idx(ty, y)] - C_book(M, h, x, y)
                        err = max(err, abs(d - Delta_book(N, M, h, x, y)))
report("Delta_a = inv(Lap) - C_a(|dh|) matches (r^{N-h}+r^{N+h})/(1-r^N)/kappa, all N<=7, M<=7 incl. h=0, x=y",
       err < 1e-10, f"err {err:.1e}")
