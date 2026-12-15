#!/usr/bin/env python3
"""Item 1, independent check of the free Gaussian transfer step and its normalisation.

Written from the book's definitions (48-continuum-window.qmd, lines 587-626, 749-758) and the
unfolded Lean definitions (rowLaw = N(0, Dirichlet-Laplacian^-1), kernel exp(-|x-y|^2/2) w.r.t.
the row law, freeTrace = Tr K^N, scaledRadius = (e^{B}/Tr K^N)^{1/N} rho(T)).
One field component.  The operator is discretised in SITE coordinates by a tensor Gauss-Hermite
rule, so the sine-mode formulas are tested, not assumed.
"""
import numpy as np, itertools, math
from numpy.polynomial.hermite_e import hermegauss

def dirichlet(M):            # M spatial intervals, M-1 interior sites
    n = M-1
    return 2*np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)

def cyl_laplacian(N, M):     # periodic time (N slices), Dirichlet space; Lean: gradient^T gradient
    n = M-1
    Dt = np.zeros((N, N))
    for t in range(N):       # one bond t -> t+1 (mod N) for every t, as in Cylinder.gradient
        e = np.zeros(N); e[(t+1) % N] += 1; e[t] -= 1
        Dt += np.outer(e, e)
    return np.kron(np.eye(N), dirichlet(M)) + np.kron(Dt, np.eye(n))

def grid(M, nq):
    """Nodes x_k (site coordinates) and weights w_k of the row law N(0, Delta^-1)."""
    n = M-1
    z, w = hermegauss(nq); w = w/np.sqrt(2*np.pi)
    A = np.linalg.cholesky(np.linalg.inv(dirichlet(M)))
    Z = np.array(list(itertools.product(z, repeat=n)))
    Wt = np.prod(np.array(list(itertools.product(w, repeat=n))), axis=1)
    return Z @ A.T, Wt

def free_matrix(M, nq):
    X, w = grid(M, nq)
    d2 = ((X[:, None, :] - X[None, :, :])**2).sum(-1)
    s = np.sqrt(w)
    return s[:, None]*np.exp(-d2/2)*s[None, :]

def modes(M):
    j = np.arange(1, M)
    th = j*np.pi/M
    lam = 4*np.sin(th/2)**2
    om = 2*np.arcsinh(np.sin(th/2))
    return lam, np.exp(-om)

ok = lambda b: "PASS" if b else "FAIL"
allok = True
def report(name, cond, detail):
    global allok; allok &= bool(cond)
    print(f"{ok(cond)}  {name}: {detail}")

for M, nq in [(3, 44), (4, 16)]:
    Kq = free_matrix(M, nq)
    ev = np.sort(np.linalg.eigvalsh(Kq))[::-1]
    lam, r = modes(M)
    # Dirichlet spectrum and 2+lambda = r + 1/r
    report(f"M={M} Dirichlet eigenvalues = 4 sin^2(theta/2)",
           np.allclose(np.sort(np.linalg.eigvalsh(dirichlet(M))), np.sort(lam)), f"{np.sort(lam)}")
    report(f"M={M} 2+lambda_j = r_j + 1/r_j", np.allclose(2+lam, r+1/r), f"r={r}")
    rho_pred = np.prod(np.sqrt(lam*r))
    report(f"M={M} rho(K) = prod sqrt(lambda_j r_j)", abs(ev[0]-rho_pred) < 1e-9,
           f"quadrature {ev[0]:.12f}  formula {rho_pred:.12f}")
    # low spectrum rho * prod r_j^{n_j}
    occ = sorted((np.prod(r**np.array(n)) for n in itertools.product(range(8), repeat=M-1)), reverse=True)[:8]
    report(f"M={M} spectrum = rho * prod r_j^n_j (top 8)", np.allclose(ev[:8]/ev[0], occ, atol=2e-6),
           f"max dev {np.max(np.abs(ev[:8]/ev[0]-occ)):.2e}")
    for N in [1, 2, 3, 4]:
        tr = np.sum(ev**N)
        ratio = tr/ev[0]**N
        pred = np.prod(1/(1-r**N))
        tol = 2e-3 if N == 1 else 2e-6       # N=1: the full trace needs all levels, quadrature-limited
        report(f"M={M} N={N} (i) Tr K^N / rho^N = prod (1-r_j^N)^-1", abs(ratio-pred) < tol*pred,
               f"quadrature {ratio:.10f}  formula {pred:.10f}")
        # independent Gaussian-determinant value of Tr K^N = int prod dnu(x_t) exp(-sum |x_t-x_{t+1}|^2/2)
        det = math.sqrt(np.linalg.det(dirichlet(M))**N/np.linalg.det(cyl_laplacian(N, M)))
        report(f"M={M} N={N} Tr K^N = sqrt(det(Delta_s)^N/det(Delta_cyl))", abs(rho_pred**N*pred-det) < 1e-10,
               f"modes {rho_pred**N*pred:.12f}  determinant {det:.12f}")
        # (ii) free case of Lean's scalar: scaledRadius = (e^0/Tr K^N)^{1/N} rho(K)
        scaled = (1/tr)**(1/N)*ev[0]
        F = np.prod(1-r**N)
        E = -N*np.log(scaled)
        report(f"M={M} N={N} (ii) free scaledRadius^N = F_a = prod(1-r_j^N), energy=-log F_a>0",
               abs(scaled**N-F) < tol and E > 0 and abs(E+np.log(F)) < tol,
               f"scaledRadius^N {scaled**N:.10f}  F_a {F:.10f}  energy {E:.8f}")

# (ii, continued) limit of the free energy along the explicit rational schedule of the book/Lean:
# L=p/q, N_i=q(i+2), M_i=p(i+2); energy -> -d*B_L with B_L = sum_j log(1-exp(-j pi/L)) < 0.
for p, q in [(3, 2), (2, 3)]:
    L = p/q
    BL = sum(math.log(1-math.exp(-j*math.pi/L)) for j in range(1, 400))
    qs = math.exp(-1/L)
    lower = math.exp(-qs/(1-qs)**2)
    vals, inside = [], True
    for i in [0, 2, 6, 30, 126, 510, 2046]:
        N, M = q*(i+2), p*(i+2)
        assert abs(M/N-L) < 1e-15
        lam, r = modes(M)
        F = np.exp(np.sum(np.log1p(-r**N)))
        inside &= (lower <= F <= 1)
        # book line 629: j/L <= omega_j/a <= j pi/L
        om = -np.log(r); j = np.arange(1, M)
        inside &= bool(np.all(j/L <= om*N+1e-12) and np.all(om*N <= j*np.pi/L+1e-12))
        vals.append((N, -math.log(F)))
    report(f"L={p}/{q} bounds exp(-q*/(1-q*)^2) <= F_a <= 1 and j/L <= omega_j/a <= j pi/L", inside,
           f"lower {lower:.6f}, F_a in [{min(math.exp(-v) for _,v in vals):.6f},{max(math.exp(-v) for _,v in vals):.6f}]")
    err = [abs(v+BL) for _, v in vals]
    report(f"L={p}/{q} free energy -N log scaledRadius -> -B_L (>0)",
           err[-1] < 1e-5 and all(err[k+1] < err[k] for k in range(len(err)-1)) and -BL > 0,
           f"-B_L={-BL:.10f}; errors {['%.1e'%e for e in err]}")
print("ALL PASS" if allok else "SOME FAIL")
