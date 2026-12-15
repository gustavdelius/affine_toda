#!/usr/bin/env python3
"""Independent finite-dimensional sanity checks for the abstract chain of
48-continuum-window.qmd, lines 533-681 (referee tag upstream_recon).
Written from the book's definitions; no book script is imported.
Each check prints one PASS/FAIL line."""
import numpy as np
from scipy.linalg import expm, null_space, subspace_angles

rng = np.random.default_rng(20261215)
ok_all = True
def report(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")

def rho(M):
    return max(abs(np.linalg.eigvals(M)))

# ---------------------------------------------------------------- C1
# Step 1 / "Removing the power bound", first paragraph.
# B = c e T^m p with p e = 1 (p NOT the adjoint of e), T entrywise positive.
n, N, m, c = 5, 8, 3, np.sqrt(2) / 3
T = rng.random((n, n)) + 0.1                      # Perron matrix, non-normal
e = rng.normal(size=(N, n))
p = np.linalg.pinv(e) + rng.normal(size=(n, N)) @ (np.eye(N) - e @ np.linalg.pinv(e))
assert np.allclose(p @ e, np.eye(n))
Tm = np.linalg.matrix_power(T, m)
B = c * e @ Tm @ p
w, V = np.linalg.eig(T)
k0 = np.argmax(w.real)
x = V[:, k0].real
r = c * rho(T) ** m
report("C1a r=c rho(T)^m is an eigenvalue of B with eigenvector e x",
       np.allclose(B @ (e @ x), r * (e @ x)) and np.linalg.norm(e @ x) > 1e-8, f"r={r:.6f}")
wB, VB = np.linalg.eig(B)
report("C1b every spectral value of B has modulus <= r", max(abs(wB)) <= r * (1 + 1e-10),
       f"max|z|={max(abs(wB)):.6f}")
okc = True
for z, y in zip(wB, VB.T):
    if abs(z) > 1e-8:
        py = p @ y
        okc &= np.linalg.norm(py) > 1e-8 and np.allclose(Tm @ py, (z / c) * py, atol=1e-8)
report("C1c nonzero eigenvectors of B project to nonzero eigenvectors of T^m at z/c", okc)
k = 4
report("C1d B^k = c^k e T^(km) p", np.allclose(np.linalg.matrix_power(B, k),
       c ** k * e @ np.linalg.matrix_power(T, k * m) @ p, rtol=1e-8))

# ---------------------------------------------------------------- C2
# Krein-symmetric, non-normal generator: A = S M, M Hermitian  =>  S A = A^* S.
d = 6
S = np.diag([1., -1., 1., -1., -1., 1.])
E = np.array([0.3, 1.1, 1.9, 2.8, 3.7, 4.9]) * np.sqrt(2)
W = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
W = 0.08 * (W + W.conj().T)
M = S @ np.diag(E) + W                             # Hermitian
A = S @ M
report("C2a model: S A = A^* S and A is not normal",
       np.allclose(S @ A, A.conj().T @ S) and np.linalg.norm(A @ A.conj().T - A.conj().T @ A) > 1e-3,
       f"||[A,A*]||={np.linalg.norm(A @ A.conj().T - A.conj().T @ A):.3f}")
U = lambda t: expm(-t * A)
evA = np.linalg.eigvals(A)
E0 = min(evA.real)
rho1 = rho(U(1.0))
ok = abs(-np.log(rho1) - E0) < 1e-10
for nn in range(0, 7):
    rn = rho(U(1.0 / (nn + 1)))
    ok &= abs(rn ** (nn + 1) - rho1) < 1e-10
report("C2b step 2: rho(U(1/(n+1)))^(n+1) = rho(U(1)), E0=-log rho = min Re spec(A)", ok,
       f"E0={E0:.6f}")
# eigenvector of U(1/(n+1)) at r_n is an eigenvector of U(t) at e^{-tE0} for all t
wU, VU = np.linalg.eig(U(1.0 / 4))
v = VU[:, np.argmax(abs(wU))]
t = np.e / 2
report("C2c step 2: leading vector obeys U(t)v = e^{-tE0}v (E0 real here)",
       np.allclose(U(t) @ v, np.exp(-t * evA[np.argmin(evA.real)]) * v) and
       abs(evA[np.argmin(evA.real)].imag) < 1e-10)
# step 3: any eigenvalue E of A obeys e^{-Re E} <= rho
report("C2d step 3: e^{-Re E} <= rho(U(1)) for all eigenvalues E", all(np.exp(-evA.real) <= rho1 * (1 + 1e-12)))

# ---------------------------------------------------------------- C3
# Step 4.  [x,y] = <x, S y>, inner product conjugate-linear in the FIRST slot (Mathlib).
ip = lambda a, b: np.vdot(a, b)
t = 0.7 * np.sqrt(2)
xx = rng.normal(size=d) + 1j * rng.normal(size=d)
yy = rng.normal(size=d) + 1j * rng.normal(size=d)
report("C3a Reflects: <U(t)x,Sy> = <x,S U(t)y>", abs(ip(U(t) @ xx, S @ yy) - ip(xx, S @ U(t) @ yy)) < 1e-10)
# I_t by Gauss-Legendre quadrature (independent of the closed form A^{-1}(1-U))
gx, gw = np.polynomial.legendre.leggauss(60)
It = sum(wq * U(0.5 * t * (xq + 1)) for xq, wq in zip(gx, gw)) * 0.5 * t
report("C3b A I_t = 1 - U(t)", np.allclose(A @ It, np.eye(d) - U(t), atol=1e-10))
report("C3c integral balance [I_t x,y]=[x,I_t y]", abs(ip(It @ xx, S @ yy) - ip(xx, S @ It @ yy)) < 1e-10)
# dualPair set from its definition: all (y,z) with <A x_k, S y> = <x_k, S z> for a basis x_k
def dual_graph(Aop):
    rows = []
    for kk in range(d):
        xk = rng.normal(size=d) + 1j * rng.normal(size=d)
        rows.append(np.concatenate([(Aop @ xk).conj() @ S, -(xk.conj() @ S)]))
    return null_space(np.array(rows))
def graph(Aop):
    return np.vstack([np.eye(d), Aop])
DG = dual_graph(A)
ang = subspace_angles(DG, graph(A))
report("C3d dualPair set of A equals graph(A) (Krein self-adjointness)",
       DG.shape[1] == d and max(ang) < 1e-8, f"dim={DG.shape[1]}, max angle={max(ang):.1e}")
# the intermediate identity of the proof: (y,z) in dual graph  =>  U(t)y = y - I_t z
coef = rng.normal(size=d) + 1j * rng.normal(size=d)
yz = DG @ coef
y_, z_ = yz[:d], yz[d:]
report("C3e (y,z) dual pair => U(t)y = y - I_t z, and then z = A y",
       np.allclose(U(t) @ y_, y_ - It @ z_, atol=1e-10) and np.allclose(z_, A @ y_, atol=1e-10))
# y = 0: only z = 0
sub = DG[:d, :]
report("C3f (0,z) dual pair forces z=0 (density argument)", np.linalg.matrix_rank(sub, tol=1e-10) == d)
# negative control: break the Krein symmetry
A2 = A + 0.2 * (rng.normal(size=(d, d)))
DG2 = dual_graph(A2)
ang2 = subspace_angles(DG2, graph(A2))
ang3 = subspace_angles(DG2, graph(S @ A2.conj().T @ S))
report("C3g control: without S A = A^* S the dualPair set is graph(S A^* S) != graph(A)",
       max(ang2) > 1e-3 and max(ang3) < 1e-8, f"angle to graph(A)={max(ang2):.2e}")

# ---------------------------------------------------------------- C4
# Isolation argument (book l.566): orthogonalised eigenvectors.
dd = 7
D = rng.normal(size=(dd, dd)) + 1j * rng.normal(size=(dd, dd))
zs, vs = np.linalg.eig(D)
X = []
ok = True
for j in range(dd):
    u = vs[:, j].copy()
    for xk in X:
        u -= np.vdot(xk, u) * xk
    u /= np.linalg.norm(u)
    # D x_j - z_j x_j in span(v_0..v_{j-1})
    resid = D @ u - zs[j] * u
    if j > 0:
        Pj = vs[:, :j]
        coeffs = np.linalg.lstsq(Pj, resid, rcond=None)[0]
        ok &= np.linalg.norm(Pj @ coeffs - resid) < 1e-8
    else:
        ok &= np.linalg.norm(resid) < 1e-8
    for xk in X:
        ok &= np.linalg.norm(D @ u - D @ xk) >= abs(zs[j]) * (1 - 1e-9)
    X.append(u)
report("C4 ||D x_j - D x_k|| >= |z_j| for k<j, D x_j - z_j x_j in preceding span", ok)

# ---------------------------------------------------------------- C5
# Resolvent identity and maximum principle (book l.568-571).
zc, xc = zs[0], vs[:, 0] / np.linalg.norm(vs[:, 0])
Bp = D + 1e-3 * (rng.normal(size=(dd, dd)))
lhs = np.linalg.solve(zc * np.eye(dd) - Bp, (D - Bp) @ xc)
report("C5a x = (z-B)^{-1}(D-B)x for D x = z x", np.allclose(lhs, xc, atol=1e-8))
# disc free of spectrum of Bp: centre far outside
cen = (rho(Bp) + 1.5) * np.exp(0.4j)
rad = 1.0
resn = lambda wv: np.linalg.norm(np.linalg.inv(wv * np.eye(dd) - Bp), 2)
bmax = max(resn(cen + rad * np.exp(2j * np.pi * q / 720)) for q in range(720))
inner = max(resn(cen + rad * s * np.exp(2j * np.pi * q / 36)) for q in range(36) for s in (0, 0.3, 0.6, 0.9))
report("C5b resolvent norm inside a disc in the resolvent set <= max on the circle", inner <= bmax * (1 + 1e-9),
       f"inside={inner:.5f}, boundary max={bmax:.5f}")

# ---------------------------------------------------------------- C6
# Block Krein symmetry from compatibility <e x,S y> = <x,P p y>, with a NON-isometric e.
Nn, nn_ = 8, 5
Sb = np.diag([1., 1., -1., -1., 1., -1., 1., -1.])
P = np.diag([1., -1., 1., -1., -1.])
idx = [0, 2, 1, 3, 5]                      # sign-matching injection
e0 = np.zeros((Nn, nn_)); [e0.__setitem__((idx[i], i), 1.0) for i in range(nn_)]
Y = rng.normal(size=(Nn, Nn)) + 1j * rng.normal(size=(Nn, Nn)); Y = 0.3 * (Y - Y.conj().T)
Q = expm(Sb @ Y)                           # S-unitary, not unitary
eb = Q @ e0
pb = P @ eb.conj().T @ Sb
Mh = rng.normal(size=(nn_, nn_)) + 1j * rng.normal(size=(nn_, nn_)); Mh = Mh + Mh.conj().T
Tb = P @ Mh                                # T^* = P T P
Bb = 0.37 * np.sqrt(2) * eb @ np.linalg.matrix_power(Tb, 3) @ pb
xa = rng.normal(size=nn_) + 1j * rng.normal(size=nn_); ya = rng.normal(size=Nn) + 1j * rng.normal(size=Nn)
compat = abs(ip(eb @ xa, Sb @ ya) - ip(xa, P @ pb @ ya)) < 1e-10
report("C6a compatibility, p e = 1, e not isometric", compat and np.allclose(pb @ eb, np.eye(nn_))
       and not np.allclose(eb.conj().T @ eb, np.eye(nn_)))
report("C6b block is Krein symmetric: B^* S = S B", np.allclose(Bb.conj().T @ Sb, Sb @ Bb))
Db = Bb + 0.0
x8 = rng.normal(size=Nn) + 1j * rng.normal(size=Nn); y8 = rng.normal(size=Nn) + 1j * rng.normal(size=Nn)
B2 = 1.1 * eb @ np.linalg.matrix_power(Tb, 2) @ pb
report("C6c <(B-D)x,y> = <x,S(B-D)S y> (book l.650)",
       abs(ip((B2 - Db) @ x8, y8) - ip(x8, Sb @ (B2 - Db) @ Sb @ y8)) < 1e-9)

# ---------------------------------------------------------------- C7
# Book l.679: r^N < 2^{-j}, k = ceil(N/j)  =>  r^k < 1/2 and k/N <= 1/j + 1/N.
ok = True
for Nq in (7, 50, 333, 4096):
    for j in range(1, 12):
        for frac in (0.999, 0.5, 0.01):
            rr = (2.0 ** (-j) * frac) ** (1.0 / Nq)
            kk = -(-Nq // j)
            ok &= rr ** kk < 0.5 and kk / Nq <= 1.0 / j + 1.0 / Nq + 1e-15 and kk >= 1
report("C7 k=ceil(N/j) gives r^k<1/2 and k a <= 1/j + a", ok)

# ---------------------------------------------------------------- C8
# Normalisations of l.488-495, 574-583, 679.
nk, Nt, bq = 4, 6, 0.37 * np.sqrt(2)
G = rng.normal(size=(nk, nk)); K = G @ G.T + 0.2 * np.eye(nk)          # positive self-adjoint
Ta = np.exp(-bq) * K * np.exp(1j * 0.3 * rng.normal(size=(nk, nk)))    # some non-normal step
trK = np.trace(np.linalg.matrix_power(K, Nt)).real
Va = (np.exp(Nt * bq) / trK) ** (1 / Nt) * Ta
V0 = trK ** (-1 / Nt) * K
Da = np.exp(bq) / rho(K) * Ta
F = rho(K) ** Nt / trK
n2 = lambda Mx: np.linalg.norm(Mx, 2)
report("C8a F ||D_a||^N = ||V_a||^N", abs(F * n2(Da) ** Nt - n2(Va) ** Nt) < 1e-10 * n2(Va) ** Nt)
report("C8b ||V_{a,0}||^N = F_a for positive self-adjoint K, and F_a <= 1", abs(n2(V0) ** Nt - F) < 1e-12 and F <= 1)
report("C8c -N log rho(V_a) = -N log rho(D_a) - log F_a",
       abs(-Nt * np.log(rho(Va)) - (-Nt * np.log(rho(Da)) - np.log(F))) < 1e-10)

print("ALL PASS" if ok_all else "SOME FAIL")
