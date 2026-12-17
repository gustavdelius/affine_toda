"""Rerun of s2_brute.py (written in the interrupted first attempt) with a memory-light distance matrix
and one eigendecomposition per grid. Same checks."""
"""Items 1,3,4: brute-force checks in SITE coordinates by Gauss-Hermite (Nystrom) quadrature of the
Gaussian kernel k(x,y)=exp(-|x-y|^2/2) on L^2(nu), nu = N(0, A^{-1}), A = Dirichlet Laplacian.
No mode-by-mode formula is used on the brute-force side; the mode formulas of the book
(theta_j, lambda_j, omega_j, r_j, kappa_j, C(u)) are the predictions being tested."""
import numpy as np, itertools, math
from numpy.polynomial.hermite_e import hermegauss

def report(name, ok, extra=""):
    print(("PASS" if ok else "FAIL"), name, extra)

def dirichlet(n):
    return 2*np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)

def modes(Nx):
    j = np.arange(1, Nx)
    th = j*np.pi/Nx
    lam = 4*np.sin(th/2)**2
    om = 2*np.arcsinh(np.sin(th/2))
    r = np.exp(-om)
    return th, lam, om, r

# (a) sine eigenvectors of the Dirichlet Laplacian, distinct eigenvalues, orthonormality
ok = True
for Nx in range(2, 14):
    n = Nx-1
    A = dirichlet(n)
    th, lam, om, r = modes(Nx)
    i = np.arange(1, Nx)
    S = np.sin(np.outer(i, th))                     # columns = modes
    ok &= np.allclose(A@S, S*lam, atol=1e-12)
    Sn = S/np.linalg.norm(S, axis=0)
    ok &= np.allclose(Sn.T@Sn, np.eye(n), atol=1e-12)
    ok &= np.all(np.diff(lam) > 1e-6)
    ok &= np.allclose(np.linalg.norm(S, axis=0)**2, Nx/2)   # normalisation sqrt(2/Nx)
    ok &= np.allclose(2+lam, 1/r + r, atol=1e-13)
report("(a) sin(i theta_j) are eigenvectors of Dirichlet Laplacian with lambda_j, distinct, orthogonal; 2+lam=1/r+r (Nx=2..13)", ok)

def nystrom(Nx, m):
    n = Nx-1
    A = dirichlet(n)
    Lc = np.linalg.cholesky(np.linalg.inv(A))       # x = Lc z, z ~ N(0,1)
    z1, w1 = hermegauss(m); w1 = w1/np.sqrt(2*np.pi)
    Z = np.array(list(itertools.product(z1, repeat=n)))
    Wt = np.prod(np.array(list(itertools.product(w1, repeat=n))), axis=1)
    X = Z@Lc.T
    sq = (X**2).sum(1); D2 = np.maximum(sq[:, None] + sq[None, :] - 2*X@X.T, 0.0)
    sw = np.sqrt(Wt)
    M = sw[:, None]*np.exp(-D2/2)*sw[None, :]
    return A, X, Wt, M

def run(Nx, m, tol):
    n = Nx-1
    th, lam, om, r = modes(Nx)
    kap = 1/r - r
    A, X, Wt, M = nystrom(Nx, m)
    sw = np.sqrt(Wt)
    i = np.arange(1, Nx)
    Sn = np.sqrt(2/Nx)*np.sin(np.outer(i, th))
    XM = X@Sn                                        # mode coordinates x_j of each node
    wE, VE = np.linalg.eigh(M)
    ev = np.sort(wE)[::-1]
    mpow = lambda k: (VE*wE**k)@VE.T
    rho = np.prod(1-r)                               # = prod sqrt(lambda_j r_j)
    report(f"(b) Nx={Nx}: top Nystrom eigenvalue = rho = prod sqrt(lam_j r_j) = prod(1-r_j)", abs(ev[0]-rho) < tol and np.allclose(np.sqrt(lam*r), 1-r), f"num={ev[0]:.12f} pred={rho:.12f}")
    # (c) spectrum rho*prod r_j^{n_j}
    occ = [o for o in itertools.product(range(0, 12), repeat=n)]
    pred = np.sort([rho*np.prod(r**np.array(o)) for o in occ])[::-1][:12]
    report(f"(c) Nx={Nx}: first 12 eigenvalues = rho*prod r_j^n_j (occupation spectrum, multiplicity one each)", np.max(np.abs(ev[:12]-pred)) < tol, f"maxdiff={np.max(np.abs(ev[:12]-pred)):.2e}")
    # (d) traces: Nystrom, determinant formula, book formula
    okd = True; worst = 0
    for N in range(1, 8):
        trN = np.sum(wE**N)
        # periodic time Laplacian from sum_t |x_t - x_{t+1}|^2 (indices mod N), incl. the seam for N=1,2
        Dt = np.zeros((N, N))
        for t in range(N):
            e = np.zeros(N); e[t] += 1; e[(t+1) % N] -= 1
            Dt += np.outer(e, e)
        big = np.kron(np.eye(N), A) + np.kron(Dt, np.eye(n))
        trDet = np.linalg.det(A)**(N/2)/np.sqrt(np.linalg.det(big))
        trBook = rho**N*np.prod(1/(1-r**N))
        worst = max(worst, abs(trN/trBook-1), abs(trDet/trBook-1))
        okd &= abs(trN/trBook-1) < tol and abs(trDet/trBook-1) < 1e-10
        okd &= 1 <= trBook/rho**N <= np.prod(1/(1-r**N))*(1+1e-15)
    report(f"(d) Nx={Nx}: Tr K^N = rho^N prod(1-r_j^N)^-1 for N=1..7 (Nystrom and Gaussian determinant, seam N=1,2 included)", okd, f"worst rel diff={worst:.2e}")
    # coherent vectors on the grid
    h = np.exp(-((1-r)*XM**2).sum(1)/2)
    hn = np.sqrt((Wt*h**2).sum())
    report(f"(e0) Nx={Nx}: ||h||^2 = prod sqrt(lam_j/kappa_j); h^2 dnu has precision kappa_j in mode j",
           abs(hn**2-np.prod(np.sqrt(lam/kap))) < tol and np.allclose((Wt*h**2)@(XM**2)/hn**2, 1/kap, atol=tol))
    def C(u):
        return h/hn*np.exp((u@u)/2 + 1j*(XM*(np.sqrt(kap)*u)).sum(1))
    rng = np.random.default_rng(7)
    okg = oke = okp = okm = True; worst = 0
    for trial in range(4):
        u = rng.normal(size=n)*0.8; v = rng.normal(size=n)*0.8
        Cu, Cv = C(u), C(v)
        g = (Wt*np.conj(Cu)*Cv).sum()
        okg &= abs(g-np.exp(u@v)) < tol
        KCv = (M@(sw*Cv))/sw                         # (K C(v)) at the nodes
        err = np.sqrt((Wt*abs(KCv-rho*C(r*v))**2).sum())
        worst = max(worst, err)
        oke &= err < tol
        # parity: C(u)(-x) = C(-u)(x) on the (symmetric) grid
        Cu_ref = h/hn*np.exp((u@u)/2 + 1j*((-XM)*(np.sqrt(kap)*u)).sum(1))
        okp &= np.allclose(Cu_ref, C(-u))
        # matrix element of normalised free powers V0 = K/(Tr K^N)^(1/N)
        for N in (2, 3, 5):
            trN = np.sum(wE**N)
            F = np.prod(1-r**N)
            for k in (1, 2, N, N+3):
                lhs = (np.conj(sw*Cu)@mpow(k)@(sw*Cv))/trN**(k/N)
                rhs = F**(k/N)*np.exp((u*v*r**k).sum())
                okm &= abs(lhs-rhs) < 10*tol
    report(f"(f) Nx={Nx}: <C(u),C(v)> = exp(u.v) by quadrature", okg)
    report(f"(g) Nx={Nx}: K C(v) = rho C(r v) in L^2(nu) by quadrature of the kernel", oke, f"worst L2 err={worst:.2e}")
    report(f"(h) Nx={Nx}: S C(u) = C(-u)", okp)
    report(f"(i) Nx={Nx}: <C(u),V0^k C(v)> = F^(k/N) exp(sum u_j v_j r_j^k), F=prod(1-r_j^N), V0=K/(Tr K^N)^(1/N)", okm)
    # (j) parity of eigenvectors with non-degenerate eigenvalue: (-1)^{sum n_j}
    w, V = wE, VE; order = np.argsort(w)[::-1]
    labelled = sorted([(rho*np.prod(r**np.array(o)), sum(o)) for o in occ], reverse=True)[:8]
    idx = {tuple(np.round(x, 10)): k for k, x in enumerate(X)}
    perm = np.array([idx[tuple(np.round(-x, 10))] for x in X])
    okj = True
    for q in range(8):
        vec = V[:, order[q]]
        par = vec@vec[perm]
        okj &= abs(par-(-1)**labelled[q][1]) < 1e-6
    report(f"(j) Nx={Nx}: eigenvector of eigenvalue rho*r^n has field parity (-1)^(sum n_j) (first 8)", okj)

run(2, 80, 1e-9)       # one site
run(3, 44, 1e-8)       # two sites
run(4, 16, 2e-4)       # three sites (coarse grid, loose tolerance)

# (k) two components on one site (d=2): operator is the tensor square; trace picks up the power d
Nx = 2; th, lam, om, r = modes(Nx)
A1, X1, W1, M1 = nystrom(Nx, 40)
M2 = np.kron(M1, M1)
ok = True
for N in (1, 2, 3, 4):
    tr = np.trace(np.linalg.matrix_power(M2, N))
    ok &= abs(tr/((1-r[0])**(2*N)*(1-r[0]**N)**(-2))-1) < 1e-9
report("(k) d=2, Nx=2: Tr K^N = rho^N prod_j (1-r_j^N)^(-d), rho = prod_j (1-r_j)^d", ok)
