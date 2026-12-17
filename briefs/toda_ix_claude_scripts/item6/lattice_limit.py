#!/usr/bin/env python3
"""Referee item6: independent check of the fixed-order limit behind thm-full-vacuum.

Written from the book's definitions (48-continuum-window.qmd, lines 801-867):
  modes  b_j(x)=sqrt(2/M) sin(pi j x/M), omega_j=2 arsinh(sin(pi j/(2M))),
         r_j=exp(-omega_j), kappa_j=2 sinh(omega_j),   j,x = 1..M-1
  shift  p_j = b_j(x) q / sqrt(kappa_j)
  G_a(h;x,y)     = sum_j b_j(x) b_j(y)/kappa_j (r^h + r^(N-h))/(1-r^N)
  Delta_a(h;x,y) = sum_j b_j(x) b_j(y)/kappa_j (r^(N-h) + r^(N+h))/(1-r^N)
  A_a = ||V_{a,0}||^k exp(u.D_k v),  ||V_{a,0}|| = F_a^(1/N), F_a = prod_j (1-r_j^N)^d
  E_i = u.D_{k-h_i} p_i - p_i.D_{h_i} v
  f_a(z) = 1/l! sum_species prod_i lambda_i eta_k(h_i) exp(-1/2 sum_{i!=j} G_ij q_i q_j) A_a exp(R_a)
  R_a = sum_i E_i + 1/2 sum_{i,j} Delta_ij q_i q_j
Taylor term = a^(2l) sum_z f_a(z).   One field component (d=1), species +q and -q.
"""
import sys, math, time
import numpy as np
from scipy import integrate

L_NUM, L_DEN = 3, 2
L = L_NUM / L_DEN
Q2 = 3.0
Q = math.sqrt(Q2)                      # |q|^2 = 3 < 4 pi
SPECIES = [(+Q, 1.0), (-Q, 0.7)]       # (charge, activity before Wick ordering)
U = {1: 0.3, 2: -0.2}                  # finitely supported endpoint vectors (mode -> value)
V = {1: 0.25, 2: 0.1, 3: 0.15}
D = 1

def eta(k, h):
    return np.where((h > 0) & (h < k), 1.0, np.where((h == 0) | (h == k), 0.5, 0.0))

class Mesh:
    def __init__(self, N, t):
        assert (N * L_NUM) % L_DEN == 0
        self.N = N; self.a = 1.0 / N; self.M = N * L_NUM // L_DEN
        M = self.M
        self.j = np.arange(1, M)
        self.x = np.arange(1, M)
        self.om = 2 * np.arcsinh(np.sin(np.pi * self.j / (2 * M)))
        self.r = np.exp(-self.om)
        self.kap = 2 * np.sinh(self.om)
        self.B = np.sqrt(2.0 / M) * np.sin(np.pi * np.outer(self.x, self.j) / M)   # B[x-1,j-1]
        self.k = int(math.floor(t * N + 1e-12)) + 1
        self.t = t
        self.F = np.prod((1 - self.r ** N) ** D)
        self.normV = self.F ** (1.0 / N)
        u = np.zeros(M - 1); v = np.zeros(M - 1)
        for jj, val in U.items(): u[jj - 1] = val
        for jj, val in V.items(): v[jj - 1] = val
        self.u, self.v = u, v
        self.A = self.normV ** self.k * math.exp(np.sum(u * self.r ** self.k * v))

    def e_unit(self):
        """E(h,x) for unit charge, h=0..k : array (k+1, M-1)."""
        k = self.k
        h = np.arange(0, k + 1)
        P = self.B / np.sqrt(self.kap)[None, :]            # p_j for unit charge at x
        up = (self.u[None, :] * self.r[None, :] ** (k - h)[:, None])      # (k+1, modes)
        dn = (self.v[None, :] * self.r[None, :] ** h[:, None])
        return (up - dn) @ P.T                              # (k+1, M-1)

    def modeweight_G(self, h):
        r, N = self.r, self.N
        return (r ** h + r ** (N - h)) / (1 - r ** N) / self.kap
    def modeweight_D(self, h):
        r, N = self.r, self.N
        return (r ** (N - h) + r ** (N + h)) / (1 - r ** N) / self.kap
    def Gmat(self, h):  return (self.B * self.modeweight_G(h)[None, :]) @ self.B.T
    def Dmat(self, h):  return (self.B * self.modeweight_D(h)[None, :]) @ self.B.T
    def Ddiag0(self):   return (self.B ** 2) @ self.modeweight_D(0)
    def Gdiag0(self):   return (self.B ** 2) @ self.modeweight_G(0)

def order1(mesh):
    k, a = mesh.k, mesh.a
    h = np.arange(0, k + 1)
    e = mesh.e_unit()
    d0 = mesh.Ddiag0()
    tot = 0.0; ratio = 0.0
    for q, lam in SPECIES:
        w = np.exp(q * e + 0.5 * q * q * d0[None, :])
        ratio = max(ratio, mesh.A * w.max())
        tot += lam * np.sum(eta(k, h)[:, None] * w)
    return a ** 2 * mesh.A * tot, ratio

def order2(mesh):
    """a^4 sum_{z1,z2} f_a(z1,z2); also max over sites/species of the ratio f/(lambda-weighted periodic weight)."""
    k, a = mesh.k, mesh.a
    h = np.arange(0, k + 1)
    e = mesh.e_unit()
    d0 = mesh.Ddiag0()
    et = eta(k, h)[:, None]
    gs = [lam * et * np.exp(q * e + 0.5 * q * q * d0[None, :]) for q, lam in SPECIES]  # (k+1, M-1)
    rs = [np.exp(q * e + 0.5 * q * q * d0[None, :]) for q, lam in SPECIES]             # ratio pieces
    tot = 0.0; ratio = 0.0
    for dd in range(0, k + 1):
        G = mesh.Gmat(dd); Dl = mesh.Dmat(dd)
        mult = 1.0 if dd == 0 else 2.0
        for i1, (q1, _) in enumerate(SPECIES):
            for i2, (q2, _) in enumerate(SPECIES):
                # periodic weight exp(-1/2 sum_{i!=j} G_ij q_i q_j) = exp(-G_12 q1 q2); image part exp(+Delta_12 q1 q2)
                per = np.exp(-q1 * q2 * G)
                img = np.exp(q1 * q2 * Dl)
                K = per * img
                g1 = gs[i1][: k + 1 - dd]          # h1 = 0..k-dd
                g2 = gs[i2][dd:]                   # h2 = h1+dd
                tot += mult * np.einsum('hx,xy,hy->', g1, K, g2, optimize=True)
                # ratio f/(lambda lambda eta eta per) = A exp(E1+E2+..)*img : bound check
                r1 = rs[i1][: k + 1 - dd].max(axis=0); r2 = rs[i2][dd:].max(axis=0)
                ratio = max(ratio, mesh.A * (np.outer(r1, r2) * img).max())
    return a ** 4 * mesh.A * tot / 2.0, ratio

# ---------------- continuum prediction ----------------
JMAX = 400
def nu(j): return j * math.pi / L
B_L = sum(math.log(1 - math.exp(-nu(j))) for j in range(1, 2000))

def A_cont(t):
    return math.exp(t * D * B_L + sum(U[j] * V[j] * math.exp(-t * nu(j)) for j in U if j in V))

def e_cont(t, s, X):
    """unit-charge endpoint term: sum_j [u_j e^{-(t-s)nu_j} - e^{-s nu_j} v_j] sin(nu_j X)/sqrt(L nu_j)"""
    s = np.asarray(s, float); X = np.asarray(X, float)
    out = np.zeros(np.broadcast(s, X).shape)
    for j, val in U.items():
        out = out + val * np.exp(-(t - s) * nu(j)) * np.sin(nu(j) * X) / math.sqrt(L * nu(j))
    for j, val in V.items():
        out = out - val * np.exp(-s * nu(j)) * np.sin(nu(j) * X) / math.sqrt(L * nu(j))
    return out

_jj = np.arange(1, JMAX + 1); _nu = _jj * math.pi / L
def delta_cont(s, X, Y):
    """image series: sum_j sin(nu X) sin(nu Y)/(L nu) (e^{-(1-s)nu}+e^{-(1+s)nu})/(1-e^{-nu})"""
    s = np.asarray(s, float)[..., None]; X = np.asarray(X, float)[..., None]; Y = np.asarray(Y, float)[..., None]
    w = (np.exp(-(1 - s) * _nu) + np.exp(-(1 + s) * _nu)) / (1 - np.exp(-_nu))
    return np.sum(np.sin(_nu * X) * np.sin(_nu * Y) / (L * _nu) * w, axis=-1)

def open_cont(s, X, Y):
    """closed form of sum_j sin(nu X) sin(nu Y) e^{-nu s}/(L nu)  (= G_cont - Delta_cont), s>=0"""
    sg = np.pi * np.asarray(s, float) / L
    tm = np.pi * (X - Y) / L; tp = np.pi * (X + Y) / L
    lm = 1 - 2 * np.exp(-sg) * np.cos(tm) + np.exp(-2 * sg)
    lp = 1 - 2 * np.exp(-sg) * np.cos(tp) + np.exp(-2 * sg)
    return (np.log(lp) - np.log(lm)) / (4 * np.pi)

def order1_cont(t):
    def integrand(X, s):
        dl = float(delta_cont(0.0, X, X))
        ev = float(e_cont(t, s, X))
        return sum(lam * math.exp(q * ev + 0.5 * q * q * dl) for q, lam in SPECIES)
    val, err = integrate.dblquad(integrand, 0, t, 0, L, epsabs=1e-12, epsrel=1e-12)
    return A_cont(t) * val, err

def graded_nodes(n, p=5):
    """nodes/weights on (0,1) for int_0^1 f, graded towards 0: x=u^p."""
    g, w = np.polynomial.legendre.leggauss(n)
    uu = 0.5 * (g + 1); ww = 0.5 * w
    return uu ** p, ww * p * uu ** (p - 1)

def order2_cont(t, nout=28, nin=28):
    """1/2 sum_species int int over ([0,t]x[0,L])^2 of
       lam1 lam2 A exp(q1 e1 + q2 e2 + q^2/2 (D11+D22)) exp(-q1 q2 (G12 - D12)),  G12-D12 = open covariance."""
    go, wo = np.polynomial.legendre.leggauss(nout)
    S1 = 0.5 * t * (go + 1); WS1 = 0.5 * t * wo
    X1 = 0.5 * L * (go + 1); WX1 = 0.5 * L * wo
    xg, wg = graded_nodes(nin)
    tot = 0.0
    def gfun(q, s, X):
        return np.exp(q * e_cont(t, s, X) + 0.5 * q * q * delta_cont(0.0, X, X))
    for s1, ws1 in zip(S1, WS1):
        for x1, wx1 in zip(X1, WX1):
            inner = {(i1, i2): 0.0 for i1 in range(2) for i2 in range(2)}
            for sgn_s, len_s in ((-1, s1), (+1, t - s1)):
                for sgn_x, len_x in ((-1, x1), (+1, L - x1)):
                    ds = len_s * xg; dx = len_x * xg
                    S2 = (s1 + sgn_s * ds)[:, None]; X2 = (x1 + sgn_x * dx)[None, :]
                    W2 = (len_s * wg)[:, None] * (len_x * wg)[None, :]
                    S2b, X2b = np.broadcast_arrays(S2, X2)
                    Cop = open_cont(np.abs(S2b - s1), x1, X2b)
                    for i2, (q2, lam2) in enumerate(SPECIES):
                        g2 = gfun(q2, S2b, X2b)
                        for i1, (q1, lam1) in enumerate(SPECIES):
                            inner[(i1, i2)] += lam2 * np.sum(W2 * g2 * np.exp(-q1 * q2 * Cop))
            for i1, (q1, lam1) in enumerate(SPECIES):
                g1 = float(gfun(q1, np.array(s1), np.array(x1)))
                for i2 in range(2):
                    tot += ws1 * wx1 * lam1 * g1 * inner[(i1, i2)]
    return A_cont(t) * tot / 2.0

def ratio_cap(l):
    """Lean ratioCap (RatioBound.lean), maximised over species assignments (all |q_i| equal here)."""
    capsum = sum(2 * math.exp(-(n + 1) / (2 * L)) / (1 - math.exp(-1 / L)) for n in range(0, 5000))
    endcap = Q * (sum(abs(x) for x in U.values()) + sum(abs(x) for x in V.values()))
    uv = sum(abs(U[j]) * abs(V[j]) for j in U if j in V)
    return math.exp(uv) * math.exp(l * endcap + l * l * capsum * Q2 / 2)

def rates(Ns, vals, limit):
    errs = [abs(v - limit) for v in vals]
    return errs, [math.log(errs[i] / errs[i + 1]) / math.log(Ns[i + 1] / Ns[i]) for i in range(len(errs) - 1)]

def main():
    ok_all = True
    for t in (0.25, 1.0 / 3.0):
        print(f"\n=== t = {t:.6f}, L = {L}, q^2 = {Q2}, species {SPECIES}, u = {U}, v = {V}")
        # ---- order 1
        I1, qerr = order1_cont(t)
        Ns = [8, 16, 32, 64, 128, 256, 512, 1024, 2048]
        vals = []; rmax = 0.0
        for N in Ns:
            m = Mesh(N, t); val, rr = order1(m); vals.append(val); rmax = max(rmax, rr)
            print(f"  l=1 N={N:5d} k={m.k:4d} ka={m.k*m.a:.5f}  a^2 sum f = {val:.12f}   diff to integral = {val-I1:+.3e}")
        errs, rs = rates(Ns, vals, I1)
        print(f"  l=1 continuum integral = {I1:.12f} (quad err {qerr:.1e}); observed orders {['%.2f'%r for r in rs]}")
        good = errs[-1] < 2e-3 * abs(I1) and all(errs[i + 1] < errs[i] for i in range(len(errs) - 1)) if abs(t-0.25)<1e-9 else errs[-1] < 2e-3 * abs(I1)
        ok_all &= good
        print(("PASS" if good else "FAIL") + f": l=1 lattice Taylor term converges to the predicted continuum integral at t={t:.4f} (final rel. error {errs[-1]/abs(I1):.2e}, order ~{rs[-1]:.2f})")
        cap = ratio_cap(1)
        good = rmax <= cap; ok_all &= good
        print(("PASS" if good else "FAIL") + f": l=1 domination, max_z,species eta-free ratio A e^R = {rmax:.6f} <= ratioCap = {cap:.4e}")
        # ---- order 2
        Ns2 = [8, 16, 32, 64, 128, 256] + ([512] if '--big' in sys.argv else [])
        vals2 = []; rmax2 = 0.0
        for N in Ns2:
            t0 = time.time(); m = Mesh(N, t); val, rr = order2(m); vals2.append(val); rmax2 = max(rmax2, rr)
            print(f"  l=2 N={N:5d} k={m.k:4d}  a^4 sum f = {val:.12f}   ({time.time()-t0:.1f}s)")
        I2a = order2_cont(t, 20, 20); I2b = order2_cont(t, 28, 28)
        print(f"  l=2 continuum integral (graded Gauss, 20/28 nodes) = {I2a:.10f} / {I2b:.10f}")
        errs2, rs2 = rates(Ns2, vals2, I2b)
        print(f"  l=2 differences to integral {['%.3e'%(v-I2b) for v in vals2]}; observed orders {['%.2f'%r for r in rs2]}")
        good = errs2[-1] < 1e-2 * abs(I2b) and abs(I2a - I2b) < 1e-4 * abs(I2b); ok_all &= good
        print(("PASS" if good else "FAIL") + f": l=2 lattice Taylor term converges to the predicted continuum integral at t={t:.4f} (final rel. error {errs2[-1]/abs(I2b):.2e}, order ~{rs2[-1]:.2f})")
        cap2 = ratio_cap(2)
        good = rmax2 <= cap2; ok_all &= good
        print(("PASS" if good else "FAIL") + f": l=2 domination, max ratio f/(periodic term) = {rmax2:.6f} <= ratioCap = {cap2:.4e}")
    print("\nOVERALL", "PASS" if ok_all else "FAIL")

if __name__ == "__main__":
    main()
