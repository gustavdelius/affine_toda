"""item2a s3: exact free trace and the free-fraction bounds, from the definitions.

Trace side (no mode formula used): Tr K^N for the operator
  (K f)(x) = int exp(-|x-y|^2/2) f(y) dnu(y),  nu = N(0, A^{-1}) on R^{n d},
  A = spatial Dirichlet Laplacian on n = Nx-1 interior sites, d components,
is the Gaussian integral  int prod_t exp(-|x_{t+1}-x_t|^2/2) prod_t dnu(x_t)  (t mod N, seam included)
  = (det A)^{dN/2} * det(I_N (x) A + D_N (x) I_n)^{-d/2},
with D_N the periodic time Laplacian built bond by bond (so N=1 gives 0 and N=2 doubles the bond).
Prediction (book 48-continuum-window.qmd, 'The exact free normalization'; Lean ExactHeat.trace_eq):
  Tr K^N = rho^N prod_j (1-r_j^N)^{-d},  rho = ||K|| = prod_j (1-r_j)^d  [one-mode rho = sqrt(lambda r) = 1-r],
  r_j = exp(-omega_j), omega_j = 2 arsinh sin(j pi / (2 Nx)).
Then F = rho^N / Tr K^N = prod (1-r_j^N)^d and the bounds of the book/FreeHeat.share_bounds."""
import numpy as np, math

def report(name, ok, extra=""):
    print(("PASS" if ok else "FAIL"), name, extra)

def dirichlet(n):
    return 2*np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)

def modes(Nx):
    j = np.arange(1, Nx)
    om = 2*np.arcsinh(np.sin(j*np.pi/(2*Nx)))
    return j, om, np.exp(-om)

def trace_det(Nx, N, d):
    n = Nx-1
    A = dirichlet(n)
    Dt = np.zeros((N, N))
    for t in range(N):
        e = np.zeros(N); e[t] += 1; e[(t+1) % N] -= 1
        Dt += np.outer(e, e)
    big = np.kron(np.eye(N), A) + np.kron(Dt, np.eye(n))
    s1, l1 = np.linalg.slogdet(A); s2, l2 = np.linalg.slogdet(big)
    assert s1 > 0 and s2 > 0
    return d*(N/2*l1 - l2/2)          # log Tr K^N

# 1. exact trace, many sizes, d = 1,2,3
ok = True; worst = 0
for Nx in range(2, 11):
    j, om, r = modes(Nx)
    for N in range(1, 10):
        for d in (1, 2, 3):
            lt = trace_det(Nx, N, d)
            lrho = d*np.sum(np.log(1-r))
            pred = N*lrho - d*np.sum(np.log(1-r**N))
            worst = max(worst, abs(lt-pred)); ok &= abs(lt-pred) < 1e-9
report("log Tr K^N (Gaussian determinant, seam incl.) = N log rho - d sum log(1-r_j^N), Nx=2..10, N=1..9, d=1..3", ok, f"max abs diff {worst:.1e}")

# 2. rho = ||K||: independent of the mode formula, rho^N = lim_{M} (Tr K^{MN})^{1/M}; check log Tr K^N / N -> log rho
ok = True
for Nx in (3, 5, 8):
    j, om, r = modes(Nx)
    lrho = np.sum(np.log(1-r))
    e = abs(trace_det(Nx, 400, 1)/400 - lrho)
    ok &= e < 1e-3
report("(1/N) log Tr K^N -> log prod(1-r_j) as N grows (spectral radius identified without the mode formula)", ok)

# 3. book bounds for a mesh with generic P (P = sqrt 2), L = Nx a, a = P/N (Mesh P L of Mesh.lean)
P = math.sqrt(2)
ok_rate = ok_rN = ok_log = ok_F = ok_low = True; tight = []
for Nx in range(2, 40):
    for N in range(1, 40):
        a = P/N; L = Nx*a
        j, om, r = modes(Nx)
        ok_rate &= np.all(j/L <= om/a*(1+1e-14)) and np.all(om/a <= j*np.pi/L*(1+1e-14))
        q = math.exp(-P/L)
        ok_rN &= np.all(r**N <= q**j*(1+1e-12))
        ok_log &= np.all(-np.log1p(-r**N) <= q**j/(1-q)*(1+1e-12))
        for d in (1, 2):
            F = np.prod((1-r**N)**d)
            ok_F &= F <= 1
            low = math.exp(-d*q/(1-q)**2)
            ok_low &= low <= F*(1+1e-12)
            if low > 0: tight.append(F/low)
report("j/L <= omega_j/a <= j pi/L (Nx=2..39, N=1..39, P=sqrt2)", ok_rate)
report("r_j^N <= q*^j with q* = exp(-P/L)", ok_rN)
report("-log(1-r_j^N) <= q*^j/(1-q*)", ok_log)
report("F <= 1", ok_F)
report("exp(-d q*/(1-q*)^2) <= F  (book; Lean FreeHeat.share_bounds with cost = card R * q/(1-q)^2)", ok_low, f"min ratio F/lower = {min(tight):.4f}")

# 4. arsinh bounds used: x/2 <= arsinh x <= x on [0,1], and arsinh x >= log(1+x) >= x/(1+x)
x = np.linspace(0, 1, 100001)
report("x/2 <= arsinh x <= x and arsinh x >= log(1+x) >= x/(1+x) on [0,1]",
       np.all(x/2 <= np.arcsinh(x)+1e-16) and np.all(np.arcsinh(x) <= x+1e-16)
       and np.all(np.arcsinh(x) >= np.log1p(x)-1e-16) and np.all(np.log1p(x) >= x/(1+x)-1e-16))

# 5. Lean indexing: Fin (W+1) with coord j = j+1, width W = W+2: theta = (j+1) pi/(W+2) is the book's theta_{j+1}, Nx = W+2
ok = True
for W in range(0, 12):
    th_lean = (np.arange(W+1)+1)*np.pi/(W+2)
    j, om, r = modes(W+2)
    ok &= np.allclose(2*np.arcsinh(np.sin(th_lean/2)), om) and len(om) == W+1
report("Lean rate (eta (2 sin(theta/2)) = 2 arsinh sin(theta/2)), coord=j+1, width=W+2 matches book omega_j, Nx=W+2", ok)
