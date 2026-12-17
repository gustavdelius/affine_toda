"""Item 6: the Riemann-sum-to-integral passage at orders l=1,2.
Lattice: a^{2l} sum_z f_a(z), with k = floor(t/a)+1, endpoint weights eta_k (1/2 at h=0,k),
periodic weights, A_a, R_a  (definitions as in lattice.py / SlabLimit.md).
Continuum: integral over ((0,t) x (0,L))^l of the a.e. limit F.
d = 2 components, two species, L = 3/2, t = 1/4 and 1/3."""
import math, time, sys
import numpy as np
from lattice import Mesh, free_cont, open_cont

Lnum, Lden = 3, 2
L = Lnum / Lden
d = 2
SPEC = [(np.array([1.9, 0.7]), 0.8), (np.array([-1.1, 1.6]), 1.3)]
Ud = {1: np.array([0.4, -0.3]), 2: np.array([0.2, 0.5]), 4: np.array([-0.35, 0.1])}
Vd = {1: np.array([0.3, 0.25]), 3: np.array([-0.45, 0.2]), 4: np.array([0.15, -0.6])}

def lattice_terms(N, t, lmax):
    m = Mesh(N, Lnum, Lden, d)
    a, M, r = m.a, m.M, m.r
    k = math.floor(t * N) + 1
    U, V = m.pad(Ud), m.pad(Vd)
    x = np.arange(1, M)
    S = np.sin(np.pi * np.outer(x, m.j) / M)                 # S[x-1, j-1]
    P = S / np.sqrt(M * np.sinh(m.om))[None, :]               # unit-charge shift per component
    h = np.arange(0, k + 1)
    eta = np.where((h > 0) & (h < k), 1.0, 0.5)
    # e[h, x, c] = sum_j (u_{jc} r^{k-h} - v_{jc} r^h) P[x, j]
    e = np.einsum('hjc,xj->hxc', U[None] * (r[None, :] ** (k - h)[:, None])[..., None]
                  - V[None] * (r[None, :] ** h[:, None])[..., None], P)
    kern = (2.0 / M) * S ** 2 / m.kap[None, :]
    Ddiag = kern @ ((r ** N + r ** N) / (1 - r ** N))         # Delta(0; x, x)
    A = m.normV ** k * math.exp(float(np.sum(U * (r ** k)[:, None] * V)))
    g = []
    for q, lam in SPEC:
        g.append(lam * eta[:, None] * np.exp(e @ q + 0.5 * float(q @ q) * Ddiag[None, :]))
    out = {1: a ** 2 * A * sum(gi.sum() for gi in g)}
    if lmax >= 2:
        Bm = np.sqrt(2.0 / M) * S
        tot = 0.0
        for dd in range(0, k + 1):
            Cdd = (Bm * (r ** dd / m.kap)[None, :]) @ Bm.T      # open covariance C(dd; x, y)
            mult = 1.0 if dd == 0 else 2.0
            for i1, (q1, _) in enumerate(SPEC):
                for i2, (q2, _) in enumerate(SPEC):
                    K = np.exp(-float(q1 @ q2) * Cdd)
                    tot += mult * np.einsum('hx,xy,hy->', g[i1][:k + 1 - dd], K, g[i2][dd:], optimize=True)
        out[2] = a ** 4 * A * tot / 2.0
    return out, k

# ---------- continuum ----------
JD = 200
jj = np.arange(1, JD + 1)
NU = jj * math.pi / L

def delta_diag(X):
    X = np.asarray(X, float)[..., None]
    return np.sum(np.sin(NU * X) ** 2 / (L * NU) * 2 * np.exp(-NU) / (-np.expm1(-NU)), axis=-1)

def e_cont(t, s, X, c):
    s = np.asarray(s, float); X = np.asarray(X, float)
    out = np.zeros(np.broadcast(s, X).shape)
    for j, val in Ud.items():
        n = j * math.pi / L
        out = out + val[c] * np.exp(-(t - s) * n) * np.sin(n * X) / math.sqrt(L * n)
    for j, val in Vd.items():
        n = j * math.pi / L
        out = out - val[c] * np.exp(-s * n) * np.sin(n * X) / math.sqrt(L * n)
    return out

def gcont(t, q, lam, s, X):
    ev = sum(q[c] * e_cont(t, s, X, c) for c in range(d))
    return lam * np.exp(ev + 0.5 * float(q @ q) * delta_diag(X))

def open_vec(s, X, Y):
    sg = np.pi * s / L; tm = np.pi * (X - Y) / L; tp = np.pi * (X + Y) / L
    e = np.exp(-sg)
    lm = np.expm1(-sg) ** 2 + 4 * e * np.sin(tm / 2) ** 2
    lp = np.expm1(-sg) ** 2 + 4 * e * np.sin(tp / 2) ** 2
    return (np.log(lp) - np.log(lm)) / (4 * np.pi)

def gauss(n, lo, hi):
    g, w = np.polynomial.legendre.leggauss(n)
    return lo + (hi - lo) * (g + 1) / 2, (hi - lo) * w / 2

def graded(n, p=4):
    g, w = np.polynomial.legendre.leggauss(n)
    u = (g + 1) / 2; ww = w / 2
    return u ** p, ww * p * u ** (p - 1)

def cont1(t, n=60):
    S, WS = gauss(n, 0, t); X, WX = gauss(n, 0, L)
    SS, XX = np.meshgrid(S, X, indexing='ij'); W = np.outer(WS, WX)
    return free_cont(t, Ud, Vd, L, d) * sum(np.sum(W * gcont(t, q, lam, SS, XX)) for q, lam in SPEC)

def cont2(t, nout, nin):
    S1, WS1 = gauss(nout, 0, t); X1, WX1 = gauss(nout, 0, L)
    xg, wg = graded(nin)
    tot = 0.0
    for s1, ws1 in zip(S1, WS1):
        for x1, wx1 in zip(X1, WX1):
            g1 = [float(gcont(t, q, lam, s1, x1)) for q, lam in SPEC]
            for len_s, sgn_s in ((s1, -1), (t - s1, 1)):
                for len_x, sgn_x in ((x1, -1), (L - x1, 1)):
                    S2 = (s1 + sgn_s * len_s * xg)[:, None]; X2 = (x1 + sgn_x * len_x * xg)[None, :]
                    W2 = (len_s * wg)[:, None] * (len_x * wg)[None, :]
                    S2b, X2b = np.broadcast_arrays(S2, X2)
                    C = open_vec(np.abs(S2b - s1), x1, X2b)
                    for i2, (q2, lam2) in enumerate(SPEC):
                        g2 = gcont(t, q2, lam2, S2b, X2b)
                        for i1, (q1, _) in enumerate(SPEC):
                            tot += ws1 * wx1 * g1[i1] * np.sum(W2 * g2 * np.exp(-float(q1 @ q2) * C))
    return free_cont(t, Ud, Vd, L, d) * tot / 2.0

allok = True
for t in (1 / 4, 1 / 3):
    print(f"=== t = {t:.6f}")
    I1 = cont1(t, 60); I1b = cont1(t, 90)
    I2 = cont2(t, 24, 24); I2b = cont2(t, 32, 32)
    print(f"  continuum l=1: {I1:.12f} / {I1b:.12f};  l=2: {I2:.10f} / {I2b:.10f}")
    Ns = [16, 32, 64, 128, 256] + ([512] if t == 1 / 4 else [])
    v1, v2 = [], []
    for N in Ns:
        t0 = time.time()
        out, k = lattice_terms(N, t, 2)
        v1.append(out[1]); v2.append(out[2])
        print(f"  N={N:4d} k={k:4d} ka={k/N:.4f}  l=1: {out[1]:.10f} (diff {out[1]-I1b:+.2e})  l=2: {out[2]:.10f} (diff {out[2]-I2b:+.2e})  [{time.time()-t0:.1f}s]")
    e1 = [abs(v - I1b) for v in v1]; e2 = [abs(v - I2b) for v in v2]
    o1 = [math.log2(e1[i] / e1[i + 1]) for i in range(len(e1) - 1)]
    o2 = [math.log2(e2[i] / e2[i + 1]) for i in range(len(e2) - 1)]
    print(f"  observed orders l=1 {['%.2f' % o for o in o1]}  l=2 {['%.2f' % o for o in o2]}")
    # The error is O(a): k a - t lies in (0, a].  Criteria (revised after the first run, whose
    # fixed 5e-3 threshold at N=512 was too strict for an O(a) error): e*N bounded and decreasing
    # error overall; at t=1/4 (k a - t = a exactly for N a power of two) Richardson 2v(N)-v(N/2)
    # must reproduce the integral far better than v(N).
    c1 = [e * N for e, N in zip(e1, Ns)]; c2 = [e * N for e, N in zip(e2, Ns)]
    print(f"  error*N  l=1 {['%.3f' % c for c in c1]}  l=2 {['%.3f' % c for c in c2]}")
    good1 = max(c1[2:]) <= 2 * max(c1[:2]) and e1[-1] < e1[0] / 10 and abs(I1 - I1b) < 1e-9 * I1b
    good2 = max(c2[2:]) <= 2 * max(c2[:2]) and e2[-1] < e2[0] / 10 and abs(I2 - I2b) < 1e-4 * I2b
    if t == 1 / 4:
        r1 = 2 * v1[-1] - v1[-2]; r2 = 2 * v2[-1] - v2[-2]
        print(f"  Richardson: l=1 {r1:.10f} (rel diff {abs(r1-I1b)/I1b:.1e}), l=2 {r2:.10f} (rel diff {abs(r2-I2b)/I2b:.1e})")
        good1 &= abs(r1 - I1b) < 1e-4 * I1b
        good2 &= abs(r2 - I2b) < 1e-3 * I2b
    print(("PASS" if good1 else "FAIL") + f": l=1 Riemann sum -> integral of the a.e. limit at t={t:.4f}, O(a) (rel err at finest N {e1[-1]/I1b:.1e})")
    print(("PASS" if good2 else "FAIL") + f": l=2 Riemann sum -> integral of the a.e. limit at t={t:.4f}, O(a) (rel err at finest N {e2[-1]/I2b:.1e})")
    allok &= good1 and good2
print("OVERALL", "PASS" if allok else "FAIL")
