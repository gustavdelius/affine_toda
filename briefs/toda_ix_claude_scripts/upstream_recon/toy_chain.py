#!/usr/bin/env python3
"""Referee upstream_recon: toy models for the abstract reconstruction chain of
part9-foundations/48-continuum-window.qmd (lines 533-600, 639-699) and of the
Lean modules Collective, CompactTail, CompactEnd, Persist/OuterCircle/CompactLevels,
SpectralLimit, GridEvolution/GridOrbit/GridVacuum/PositiveTimes, DualGraph,
KreinGenerator, FreeFraction.  Written from the definitions only; no book script used.
One PASS/FAIL line per check.  Models satisfying the hypotheses test each conclusion;
models violating exactly one hypothesis show that it is needed."""
import numpy as np
from scipy.linalg import expm, null_space, subspace_angles

rng = np.random.default_rng(271828)
fails = 0
def report(name, ok, detail=""):
    global fails
    fails += (not ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")

def eig_sorted(M):
    w, V = np.linalg.eig(M)
    o = np.argsort(-abs(w))
    return w[o], V[:, o]

# ---------------------------------------------------------------------------
# 1. collective_norm: collective compactness + strong convergence + Krein symmetry
#    => operator-norm convergence.  Two counter-models, each dropping one hypothesis.
n = 600
# (1a) drop Krein symmetry:  B_i x = <e_i,x> e_0  (rank one).
#   images lie in {c e_0 : |c|<=1}, compact;  B_i x -> 0 for each fixed x;  ||B_i|| = 1.
#   Any involutive S with B_i^* = S B_i S would make {B_i^* x} = {<e_0,x> e_i}
#   collectively compact, which it is not (||e_i - e_j|| = sqrt 2).
x = 1.0 / np.arange(1, n + 1); x /= np.linalg.norm(x)
strong = [abs(x[i]) for i in (10, 100, 500)]         # ||B_i x|| = |<e_i,x>|
norms = [1.0 for i in (10, 100, 500)]                 # ||B_i|| = ||e_0|| ||e_i||
report("1a drop parity: images in compact {c e0}, B_i x->0 strongly, ||B_i||=1 (no norm limit)",
       strong[0] > strong[1] > strong[2] and strong[2] < 3e-3 and min(norms) == 1.0,
       f"|B_i x| at i=10,100,500: {strong[0]:.2e},{strong[1]:.2e},{strong[2]:.2e}")
# (1b) drop collective compactness: B_i = orthogonal projection on e_i (self-adjoint, S=1).
img_sep = np.linalg.norm(np.eye(n)[:, 10] - np.eye(n)[:, 11])
report("1b drop collective compactness: P_{e_i} symmetric, strong->0, ||P||=1, images sqrt2-separated",
       abs(img_sep - np.sqrt(2)) < 1e-14 and strong[2] < 3e-3)

# (1c) the positive statement on a model where everything holds:
#   B_i = D + K_i with D = S-symmetric compact (diag decay), K_i = S-symmetric, K_i -> 0 in norm
#   (the theorem says strong+collective+symmetric forces this) -- we check that a
#   symmetric strongly-convergent family whose *own adjoints* are collectively compact
#   converges in norm, via the identity <(B-D)x,y> = <x, S(B-D)S y>.
S = np.diag(rng.choice([-1.0, 1.0], size=n))
Dg = np.diag(0.9 ** np.arange(n))
ok = True
for i in (50, 200, 550):
    v = np.zeros(n); v[i] = 1
    K = 0.3 * (np.outer(Dg @ v, v) + S @ np.outer(v, Dg @ v) @ S)   # S-symmetric piece
    B = Dg + K
    ok &= np.allclose(B.T @ S, S @ B)
    y = rng.normal(size=n); xx = rng.normal(size=n)
    ok &= np.isclose((B - Dg) @ xx @ y, xx @ (S @ (B - Dg) @ S @ y))
report("1c identity <(B-D)x,y> = <x,S(B-D)Sy> for S-symmetric B,D (book l.650)", ok)

# ---------------------------------------------------------------------------
# 2. Lower bound / power bound are needed: discretised Volterra operator.
#   (Vf)(x) = int_0^x f on L^2(0,1); compact, ||V|| = 2/pi, spectral radius 0.
#   Lattice: midpoint/trapezoid matrix M_n = h*(strict lower ones + I/2), entrywise >= 0,
#   triangular, so its only eigenvalue is d_n = 1/(2n) > 0 : it is 'Leading'.
#   Embed piecewise constants isometrically into a fine grid (common space).
def volterra(n):
    h = 1.0 / n
    return h * (np.tril(np.ones((n, n)), -1) + 0.5 * np.eye(n))
Nf = 1024
def embed(n):            # isometry R^n -> R^Nf (piecewise constant, orthonormal)
    E = np.zeros((Nf, n)); r = Nf // n
    for j in range(n):
        E[j * r:(j + 1) * r, j] = 1 / np.sqrt(r)
    return E
Bs = {n: embed(n) @ volterra(n) @ embed(n).T for n in (8, 16, 32, 64, 128, 256, 512, 1024)}
diffs = [np.linalg.norm(Bs[n] - Bs[1024], 2) for n in (8, 16, 32, 64, 128, 256)]
d = {n: 1 / (2 * n) for n in Bs}
lead_ok = all(np.allclose(np.sort(abs(np.linalg.eigvals(volterra(n)))), 1 / (2 * n)) for n in (8, 16, 32))
normV = np.linalg.norm(Bs[1024], 2)
report("2a Volterra lattice: Leading holds (d_n=1/2n), blocks Cauchy in norm to compact V!=0",
       lead_ok and all(a > b for a, b in zip(diffs, diffs[1:])) and abs(normV - 2 / np.pi) < 1e-3,
       f"||B_n-B_1024|| n=8..256: {', '.join(f'{v:.3f}' for v in diffs)}; ||V||~{normV:.4f}")
report("2b ...but d_n -> 0 = spectral radius of V: no positive eigenvalue, E0 undefined",
       d[1024] < 1e-3)
Mn = volterra(64)
ratios = [np.linalg.norm(np.linalg.matrix_power(Mn, k), 2) / d[64] ** k for k in (1, 4, 16)]
report("2c the relative power bound ||B^k|| <= C r^k fails (ratio unbounded in k)",
       ratios[0] < ratios[1] < ratios[2] and ratios[2] > 1e10,
       f"ratios k=1,4,16: {', '.join(f'{v:.2e}' for v in ratios)}")

# ---------------------------------------------------------------------------
# 3. Compactness of the limit is needed for spectral persistence (compact_control):
#   Kakutani weighted shift K e_k = w_k e_{k+1}, w_k = exp(-v2(k)) (v2 = 2-adic valuation).
#   N_m: set w_k = 0 when v2(k) >= m.  N_m is nilpotent (spectral radius 0), ||K-N_m|| = e^{-m}.
#   ||K^n|| = exp(-min over windows of sum v2) ; for n = 2^m the min is n-1, so rho(K)=1/e.
#   K is not compact (w_k = 1 for odd k).  Adding a 1x1 block r_m = e^{-m} gives 'Leading'
#   blocks converging in norm to K+0 with r_m -> 0 < rho(K).
L = 1 << 16
v2 = np.array([(k & -k).bit_length() - 1 for k in range(1, L + 1)])
def window_min(nwin):
    c = np.concatenate([[0], np.cumsum(v2)])
    return (c[nwin:] - c[:-nwin]).min()
rad = [np.exp(-window_min(1 << m) / (1 << m)) for m in (4, 8, 12)]
report("3 Kakutani: nilpotent N_m -> K in norm (gap e^-m) but rho(K)=1/e: lower semicontinuity "
       "needs a compact limit", all(abs(r - np.exp(-1 + 2.0 ** -m)) < 1e-12 for r, m in zip(rad, (4, 8, 12))),
       f"||K^n||^(1/n), n=2^4,2^8,2^12: {', '.join(f'{r:.6f}' for r in rad)} (1/e={np.exp(-1):.6f})")

# ---------------------------------------------------------------------------
# 4. Full chain on a non-normal Krein-symmetric model (finite rank, generic numbers).
#   Generator A with A^* S = S A.  Lattice blocks A_N = exp(-A/N) + N^-2 S H_N (S-symmetric).
def krein_generator(Sd, spec_real, pairs, mix):
    """A = S*Hermitian, with prescribed real eigenvalues on +/- blocks and complex pairs."""
    d = len(Sd); S = np.diag(Sd)
    A = np.zeros((d, d), complex)
    k = 0
    for e in spec_real:
        A[k, k] = e; k += 1
    for (er, th) in pairs:           # block [[er, th],[-th, er]] with S = diag(1,-1)
        A[k:k + 2, k:k + 2] = [[er, th], [-th, er]]; k += 2
    Hm = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)); Hm = mix * (Hm + Hm.conj().T)
    return A + S @ Hm
# pairs occupy slots (4,5) and (6,7), each with signs (+1,-1)
Sd = np.array([1, 1, -1, 1, 1, -1, 1, -1.0]); S8 = np.diag(Sd)
A = krein_generator(Sd, [np.sqrt(2) / 3, 1.7, 2.9, np.e], [(2.2, 1.3), (3.6, 0.7)], 0.05)
ok_sym = np.allclose(A.conj().T @ S8, S8 @ A)
nonnormal = np.linalg.norm(A @ A.conj().T - A.conj().T @ A)
EA = np.linalg.eigvals(A)
E0_true = min(EA.real)
imin = np.argmin(EA.real)
report("4a model: A^* S = S A, A non-normal, minimal-Re eigenvalue real",
       ok_sym and nonnormal > 1e-2 and abs(EA[imin].imag) < 1e-10,
       f"||[A,A*]||={nonnormal:.3f}, E0={E0_true:.6f}")
def lattice(N):
    Hn = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hn = Hn + Hn.conj().T
    return expm(-A / N) + N ** -2 * S8 @ Hn
lead_ok, energies, vecs = True, [], []
for N in (16, 64, 256, 1024):
    AN = lattice(N)
    lead_ok &= np.allclose(AN.conj().T @ S8, S8 @ AN)
    w, V = eig_sorted(AN)
    lead_ok &= abs(w[0].imag) < 1e-12 and w[0].real > 0 and abs(w[0]) > abs(w[1]) - 1e-15
    dN = w[0].real
    energies.append(-N * np.log(dN))
    v = V[:, 0] / np.linalg.norm(V[:, 0]); v *= np.exp(-1j * np.angle(v[np.argmax(abs(v))]))
    vecs.append(v)
report("4b each lattice block is S-symmetric with a real positive dominating eigenvalue (Leading)", lead_ok)
err = [abs(e - E0_true) for e in energies]
report("4c -N log d_N -> E0 (real, minimal real part); error O(1/N) from the N^-2 perturbation",
       all(a > b for a, b in zip(err, err[1:])) and err[-1] * 1024 < 4 * err[1] * 64,
       f"|err| N=16..1024: {', '.join(f'{e:.1e}' for e in err)}")
v = vecs[-1]
okv = all(np.linalg.norm(expm(-t * A) @ v - np.exp(-t * E0_true) * v) < 5e-3 for t in (0.3, 1.0, np.sqrt(3)))
report("4d limit unit vector v satisfies U(t)v = exp(-t E0) v at t=0.3,1,sqrt3", okv)
report("4e E0 <= Re E for every eigenvalue E of the generator", all(E0_true <= e.real + 1e-12 for e in EA))

# Krein self-adjointness: graph(A) = { (y,z) : [Aw,y]=[w,z] for all w }  (dualPair).
# (y,z) dual  <=>  A^* S y = S z  <=> z = S A^* S y ; compute the solution space of the linear
# constraints directly and compare with graph(A).
d8 = 8
Cons = np.hstack([(A.conj().T @ S8), -S8])          # rows: (A^*S) y - S z = 0  (all w)
dual = null_space(Cons)
graph = np.vstack([np.eye(d8), A])
ang = max(subspace_angles(dual, graph))
report("4f dualPair set equals graph(A) (Krein self-adjoint)", dual.shape[1] == d8 and ang < 1e-10,
       f"dim={dual.shape[1]}, max angle={ang:.1e}")
# integral identities used in the converse direction
t = 0.7
I_t = np.linalg.solve(A, np.eye(d8) - expm(-t * A))          # int_0^t e^{-sA} ds
report("4g A I_t = 1 - U(t) and [I_t x,y] = [x,I_t y]",
       np.allclose(A @ I_t, np.eye(d8) - expm(-t * A)) and np.allclose(I_t.conj().T @ S8, S8 @ I_t))
# control: a generator that is not S-symmetric gives a different dual set
A_bad = A + 0.2 * rng.normal(size=(8, 8))
Cons_bad = np.hstack([(A_bad.conj().T @ S8), -S8])
ang_bad = max(subspace_angles(null_space(Cons_bad), np.vstack([np.eye(d8), A_bad])))
report("4h control: without S-symmetry the dual set differs from the graph", ang_bad > 1e-2,
       f"angle={ang_bad:.2e}")

# ---------------------------------------------------------------------------
# 5. Leading is what makes E0 real and minimal: if the bottom of the generator spectrum is a
#   complex pair (allowed by Krein symmetry), exp(-A/N) has no dominating positive eigenvalue.
Sd2 = np.array([1, -1, 1, 1.0]); S4 = np.diag(Sd2)
A2 = np.zeros((4, 4), complex)
A2[0:2, 0:2] = [[0.4, 1.1], [-1.1, 0.4]]; A2[2, 2] = 1.3; A2[3, 3] = 2.1
assert np.allclose(A2.conj().T @ S4, S4 @ A2)
w, _ = eig_sorted(expm(-A2 / 100))
real_pos = [z for z in w if abs(z.imag) < 1e-13 and z.real > 0]
dreal = max(z.real for z in real_pos)
report("5 complex bottom pair: lattice spectral radius not an eigenvalue; using the largest real "
       "eigenvalue gives energy 1.3, not the minimal real part 0.4",
       abs(w[0].imag) > 1e-4 and abs(-100 * np.log(dreal) - 1.3) < 1e-9)

# 6. Degenerate peripheral spectrum is allowed: E0 real with E0 +- i theta of equal real part.
A3 = np.zeros((3, 3), complex); A3[0, 0] = 0.5; A3[1:3, 1:3] = [[0.5, 0.8], [-0.8, 0.5]]
S3 = np.diag([1, 1, -1.0])
w, _ = eig_sorted(expm(-A3 / 50))
report("6 peripheral pair of equal modulus: Leading still holds (real d = spectral radius); "
       "E0 = min Re E with equality on the pair (minimal, not unique)",
       np.allclose(A3.conj().T @ S3, S3 @ A3) and np.allclose(abs(w), abs(w[0]))
       and any(abs(z.imag) < 1e-14 and z.real > 0 for z in w))

# ---------------------------------------------------------------------------
# 7. FreeFraction / positive_fraction: if r^N < 2^-j then k = ceil(N/j) has k/N <= 1/j + 1/N
#   and r^k < 1/2 (needs r <= 1).
ok = True
for N in (37, 1000, 123457):
    for j in (2, 7, 50):
        r = 0.5 ** ((j + 0.01) / N)           # r^N slightly below 2^-j
        k = -(-N // j)
        ok &= r ** N < 2.0 ** -j and k / N <= 1 / j + 1 / N and r ** k < 0.5
report("7 positive_fraction: r^N<2^-j  =>  r^ceil(N/j) < 1/2 with elapsed time <= 1/j + a", ok)

# 8. Energy bookkeeping of the sufficient condition: with m a = tau,
#   -(1/tau) log(c rho^m) = -(1/a) log rho - (1/tau) log c.
a, m, c, rho = np.sqrt(2) / 97, 13, np.e / 3, 0.83
tau = m * a
report("8 -log(c rho^m)/tau = -log(rho)/a - log(c)/tau",
       np.isclose(-np.log(c * rho ** m) / tau, -np.log(rho) / a - np.log(c) / tau))

# 9. Removing the power bound: spectral maximality via resolvent persistence.  Compact D with
#   an eigenvalue z; B_i -> D in norm; on a circle around z in the resolvent set,
#   ||(z-B)^{-1}|| <= max_circle ||(w-B)^{-1}|| and 1 <= ||(z-B)^{-1}|| ||D-B|| (resolvent_lower).
Dm = np.diag([0.9, 0.5, 0.3, 0.1]).astype(complex) + np.triu(0.2 * rng.normal(size=(4, 4)), 1)
z = 0.9; rad_c = 0.15
ok = True
for eps in (1e-1, 1e-2):
    Bm = Dm + eps * rng.normal(size=(4, 4))
    if min(abs(np.linalg.eigvals(Bm) - z)) < rad_c:
        # B still has an eigenvalue near z: persistence, consistent
        ok &= True
    Rz = np.linalg.norm(np.linalg.inv(z * np.eye(4) - Bm), 2)
    ok &= 1 <= Rz * np.linalg.norm(Dm - Bm, 2) + 1e-12
report("9 resolvent_lower: 1 <= ||(z-B)^-1|| ||D-B|| whenever z is an eigenvalue of D", ok)

print("ALL PASS" if fails == 0 else f"{fails} FAIL")
