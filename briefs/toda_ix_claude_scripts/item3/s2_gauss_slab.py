"""Item 3, check s2 (written fresh by the item3 referee from the book/Lean definitions).

Actual Gaussian row, M = 3 spatial intervals (two interior sites, two sine modes), one
field component.  Quadrature: trapezoid rule on a tensor grid in sine coordinates; the
free kernel is applied separably, operator norms by Lanczos (eigsh) on D^* D.

Definitions (book ch. 48 "Free evolution in occupation coordinates"; Lean GroundForm,
CoherentRow, ChargeShift, SlabWeights, SlabMatrix, HalfInsertion, SlabOrders, DiscStep):
  theta_j = j pi/M, lambda_j = 4 sin^2(theta_j/2), omega_j = 2 arsinh(sin(theta_j/2)),
  r_j = e^{-omega_j}, kappa_j = 1/r_j - r_j,  y = B x sine coordinates,
  nu ~ exp(-sum lambda_j y_j^2/2),  (K f)(y) = int exp(-|y-y'|^2/2) f(y') dnu(y'),
  h = exp(-sum (1-r_j) y_j^2/2),  C(u) = h/||h|| exp(|u|^2/2 + i sum sqrt(kappa_j) u_j y_j),
  vertex(q) = e^{i q.x},  shift(q)_j = (Bq)_j / sqrt(kappa_j),  propagate k v = (r_j^k v_j),
  response / pairsLog / slabLog exactly as in SlabWeights.lean,
  X = sum_{site,species} c_s e^{i q_s x_site}  (rowB = c_s, physical full-row activities),
  D(z) = e^{zX} K e^{zX}   (= discStep m (enlarge g 2) z up to the scalar freeScale),
  balanced dominating step D_bal = e^{Y} K e^{Y}, Y = sum c_s cos(q_s x_site)
        (= discStep m (balancedGas (enlarge g 2)) 1 up to the same scalar).
"""
import itertools, math
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

M = 3
modes = np.arange(1, M); sites = np.arange(1, M)
theta = modes * np.pi / M
lam = 4 * np.sin(theta / 2) ** 2
omega = 2 * np.arcsinh(np.sin(theta / 2))
r = np.exp(-omega); kappa = 1 / r - r
B = np.sqrt(2 / M) * np.sin(np.pi * np.outer(modes, sites) / M)   # B[j, s] = b_j(s)

allok = True
def rep(ok, msg):
    global allok; allok &= bool(ok); print(("PASS " if ok else "FAIL ") + msg)

rep(np.allclose(B @ B.T, np.eye(M - 1)), "B orthogonal")
lap = 2 * np.eye(M - 1) - np.eye(M - 1, k=1) - np.eye(M - 1, k=-1)
rep(np.allclose(B @ lap @ B.T, np.diag(lam)), "B diagonalises the Dirichlet Laplacian")
rep(np.allclose(2 + lam, r + 1 / r), "2 + lambda_j = r_j + 1/r_j")

# grid
dy = 0.15
g1 = np.arange(-9.0, 9.0 + 1e-9, dy); g2 = np.arange(-5.5, 5.5 + 1e-9, dy)
n1, n2 = len(g1), len(g2)
Y1, Y2 = np.meshgrid(g1, g2, indexing="ij")
w1 = np.exp(-lam[0] * g1 ** 2 / 2); w1 /= w1.sum()
w2 = np.exp(-lam[1] * g2 ** 2 / 2); w2 /= w2.sum()
W = np.outer(w1, w2)
k1 = np.exp(-(g1[:, None] - g1[None, :]) ** 2 / 2)
k2 = np.exp(-(g2[:, None] - g2[None, :]) ** 2 / 2)
Xs = (B.T @ np.stack([Y1.ravel(), Y2.ravel()])).reshape(M - 1, n1, n2)  # site values x_s

def Kapply(F):                       # F array (n1,n2) of values; returns values of K F
    return k1 @ (w1[:, None] * F * w2[None, :]) @ k2.T
def ip(F, G):
    return np.sum(W * np.conj(F) * G)

h = np.exp(-(1 - r[0]) * Y1 ** 2 / 2 - (1 - r[1]) * Y2 ** 2 / 2)
hn = np.sqrt(ip(h, h).real)
Kh = Kapply(h)
rho = (ip(h, Kh) / ip(h, h)).real
rep(np.sqrt(ip(Kh - rho * h, Kh - rho * h).real) / hn < 1e-10, f"K h = rho h, rho = {rho:.12f}")

def C(u):
    u = np.asarray(u, float)
    return h / hn * np.exp(u @ u / 2 + 1j * (np.sqrt(kappa[0]) * u[0] * Y1 + np.sqrt(kappa[1]) * u[1] * Y2))

u = np.array([0.31, -0.22]); v = np.array([-0.17, 0.41])
rep(abs(ip(C(u), C(v)) - np.exp(u @ v)) < 1e-11, "<C(u),C(v)> = exp(u.v)")
kc = Kapply(C(v)); tc = rho * C(r * v)
rep(np.sqrt(ip(kc - tc, kc - tc).real) < 1e-10, "K C(v) = rho C(r v)")

def vert(qsite):                    # qsite: charge per interior site (length M-1)
    return np.exp(1j * np.tensordot(np.asarray(qsite, float), Xs, axes=1))
def shift(qsite):
    return (B @ np.asarray(qsite, float)) / np.sqrt(kappa)

qq = np.array([0.7, -0.45]); p = shift(qq)
lhs = vert(qq) * C(v); rhs = np.exp(-v @ p - p @ p / 2) * C(v + p)
rep(np.sqrt(ip(lhs - rhs, lhs - rhs).real) < 1e-10, "charge shift e^{iq.x}C(v) = exp(-v.p-|p|^2/2) C(v+p)")

# ---- Lean recursions (SlabWeights.lean) ----
prop = lambda k, x: (r ** k) * x
def response(u, v, s):
    if not s: return u @ v
    (q, k), rest = s[0], s[1:]
    return -(v @ shift(q)) + response(u, prop(k, v), rest)
def pairsLog(u, s):
    if not s: return 0.0
    (q, k), rest = s[0], s[1:]
    return -shift(q) @ shift(q) / 2 + response(u, prop(k, shift(q)), rest) + pairsLog(u, rest)
slabLog = lambda u, v, s: response(u, v, s) + pairsLog(u, s)
duration = lambda s: sum(k for _, k in s)

def inserted(s, F):                  # first entry acts first: charge, then k free steps
    for q, k in s:
        F = vert(q) * F
        for _ in range(k):
            F = Kapply(F)
    return F

rng = np.random.default_rng(7)
worst = 0; allpos = True
for trial in range(10):
    L = rng.integers(1, 5)
    s = [(rng.normal(scale=0.6, size=M - 1), int(rng.integers(0, 3))) for _ in range(L)]
    num = ip(C(u), inserted(s, C(v)))
    ana = rho ** duration(s) * np.exp(slabLog(u, v, s))
    worst = max(worst, abs(num - ana) / abs(ana)); allpos &= ana > 0
rep(worst < 1e-9, f"slab_matrix: <C(u), insertedRows s C(v)> = |K|^dur exp(slabLog), 10 random slabs (zero gaps incl.), max rel.err {worst:.1e}")

# ---- the physical activity, the disc and the Taylor coefficients ----
spec_q = [0.9, -1.3]; spec_c = [0.35, 0.2]         # generic charges / full-row activities
jlist = []
for si in range(M - 1):
    for qs, cs in zip(spec_q, spec_c):
        q = np.zeros(M - 1); q[si] = qs
        jlist.append((q, cs))
Xf = sum(c * vert(q) for q, c in jlist)
Yf = sum(c * np.cos(np.tensordot(q, Xs, axes=1)) for q, c in jlist)

def Dapply(z, F):
    E = np.exp(z * Xf)
    return E * Kapply(E * F)

def opnorm(mult):                   # || mult K mult || on L^2(nu), mult = array of values
    sw = np.sqrt(W)
    def mv(x):
        F = x.reshape(n1, n2) / sw
        G = mult * Kapply(mult * F)
        H2 = np.conj(mult) * Kapply_adj(np.conj(mult) * G)
        return (H2 * sw).ravel()
    op = LinearOperator((n1 * n2, n1 * n2), matvec=mv, dtype=complex)
    val = eigsh(op, k=1, which="LA", return_eigenvectors=False, tol=1e-12)[0]
    return math.sqrt(val.real)
def Kapply_adj(F):                  # K is self-adjoint on L^2(nu)
    return Kapply(F)

nK = opnorm(np.ones_like(Xf))
rep(abs(nK - rho) / rho < 1e-9, f"||K|| = rho ({nK:.12f})")
nbal = opnorm(np.exp(Yf))
zs = [np.exp(1j * t) for t in np.linspace(0, 2 * np.pi, 13)[:-1]] + [0.5, -0.8, 0.6j, 0.3 - 0.4j]
ratios = [opnorm(np.exp(z * Xf)) / nbal for z in zs]
print("ratios:", " ".join(f"{x:.9f}" for x in ratios))
rep(max(ratios) <= 1 + 1e-9, f"domination ||D(z)|| <= ||D_bal|| on |z|<=1 (16 points): max ratio {max(ratios):.6f}, attained at z={zs[int(np.argmax(ratios))]:.3f}")

def blank(k):
    out = []
    for _ in range(k): out += [(np.zeros(M - 1), 1), (np.zeros(M - 1), 0)]
    return out
def addAt(p, i, s):
    s = [(q.copy(), k) for q, k in s]; s[i] = (s[i][0] + p, s[i][1]); return s
def ordered(n, s):
    if n == 0:
        return rho ** duration(s) * np.exp(slabLog(u, v, s))
    return sum(c * ordered(n - 1, addAt(q, i, s)) for i in range(len(s)) for q, c in jlist)
def summands(n, s, acc=1.0):
    if n == 0:
        yield acc * rho ** duration(s) * np.exp(slabLog(u, v, s)); return
    for i in range(len(s)):
        for q, c in jlist:
            yield from summands(n - 1, addAt(q, i, s), acc * c)

Cu, Cv = C(u), C(v)
nCu, nCv = math.sqrt(ip(Cu, Cu).real), math.sqrt(ip(Cv, Cv).real)
for k in (1, 2):
    npts = 48
    zc = np.exp(2j * np.pi * np.arange(npts) / npts)
    vals = []
    for z in zc:
        F = Cv
        for _ in range(k): F = Dapply(z, F)
        vals.append(ip(Cu, F))
    vals = np.array(vals)
    a = np.fft.fft(vals) / npts                          # a_n = f^(n)(0)/n!
    b = np.array([a[n] / 2 ** n for n in range(npts // 2)])
    F = Cv
    for _ in range(k): F = Dapply(0.5, F)
    fhalf = ip(Cu, F)
    rep(abs(b.sum() - fhalf) / abs(fhalf) < 1e-10, f"k={k}: sum_l b_l = f(1/2) = {fhalf.real:.10f}{fhalf.imag:+.1e}i")
    b0 = rho ** k * np.exp(u @ (r ** k * v))
    rep(abs(b[0] - b0) / b0 < 1e-10, f"k={k}: b_0 = ||K||^k exp(u.D_k v) (free element)")
    for l in (1, 2, 3):
        o = ordered(l, blank(k)) / (2 ** l * math.factorial(l))
        e = abs(b[l] - o) / o
        rep(e < 1e-8 and abs(b[l].imag) < 1e-8 * o, f"k={k} l={l}: b_l (FFT of f) = ordered/(2^l l!) = {o:.10f}, rel.err {e:.1e}")
    pos = min(summands(2, blank(k)))
    rep(pos > 0, f"k={k}: every ordered summand at l=2 strictly positive (min {pos:.3e})")
    Mlean = nCu * nCv * nbal ** k           # Lean probe_bound: ||y|| ||x|| e^{C(t+1)} >= this
    worst = max(abs(b[l]) / (Mlean * 2.0 ** -l) for l in range(len(b)))
    rep(worst <= 1 + 1e-9, f"k={k}: |b_l| <= ||C(u)|| ||C(v)|| ||D_bal||^k 2^-l for all l<{len(b)}: max ratio {worst:.4f}")

print("ALL PASS" if allok else "SOME FAIL")
