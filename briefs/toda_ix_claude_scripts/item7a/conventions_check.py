"""item7a: independent checks of the upstream conventions used by thm-subsequence-vacuum / thm-full-vacuum.

Written from the book's definitions (46:20-30 lattice action, 47:13-32 collapse exponent,
48:589-603 free row kernel), not from the book's scripts.

1. Lattice action (1/2) sum_edges |phi_u - phi_v|^2  =>  covariance = inverse graph Laplacian, whose
   potential kernel grows like (1/2pi) log r.  Hence a +q/-q pair has weight r^{-|q|^2/(2pi)},
   integrable in 2D iff |q|^2 < 4 pi.
2. With |alpha|^2 <= 2, beta^2 < 2pi gives |q|^2 = beta^2 |alpha|^2 < 4pi; for a_1^(1) the collapse
   formula of 47:16 gives beta^2_UV = 2pi, i.e. beta_SG^2 = 2 beta^2 < 4pi.
3. Sign of H with U = e^{-tH}: the free row kernel multiplies occupation n_j by r_j^{n_j}, r_j = e^{-omega_j},
   so -(1/a) log(multiplier) -> n_j * j pi / L >= 0: free excitations have positive energy, i.e. the
   generator H = -U'(0) is bounded below, consistent with U(t) = e^{-tH}.
"""
import math
import numpy as np
import sympy as sp
from scipy import integrate

ok = True
def report(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS " if cond else "FAIL ") + name)

# ---- 1. potential kernel of the 2D graph Laplacian (degree 4) --------------------------------
def a_of(x):
    # a(x) = G(0) - G(x) = (1/(2pi)^2) int int (1 - cos(k.x)) / (4 - 2cos k1 - 2cos k2) dk
    f = lambda k2, k1: (1 - math.cos(k1 * x)) / (4 - 2 * math.cos(k1) - 2 * math.cos(k2))
    val, _ = integrate.dblquad(f, 0, math.pi, 0, math.pi, epsabs=1e-11, epsrel=1e-10)
    return 4 * val / (2 * math.pi) ** 2
xs = [8, 16, 32, 64]
aa = [a_of(x) for x in xs]
slopes = [(aa[i + 1] - aa[i]) / math.log(xs[i + 1] / xs[i]) for i in range(len(xs) - 1)]
print("potential kernel slopes d a / d log r:", ["%.6f" % s for s in slopes], " 1/(2pi) =", "%.6f" % (1 / (2 * math.pi)))
report("covariance of (1/2)sum|grad phi|^2 grows like (1/2pi) log r (slope within 1e-3)",
       abs(slopes[-1] - 1 / (2 * math.pi)) < 1e-3)
# pair weight exp(+|q|^2 C(r)) ~ r^{-|q|^2/2pi}; integrable near 0 in 2D iff |q|^2/(2pi) < 2
for q2, expect in ((4 * math.pi * 0.97, True), (4 * math.pi * 1.03, False)):
    p = q2 / (2 * math.pi)
    integrable = p < 2  # int_0 r^{1-p} dr finite iff p < 2
    report(f"pair r^(-|q|^2/2pi) integrable in 2D for |q|^2/(4pi) = {q2/(4*math.pi):.2f}: {integrable}", integrable == expect)

# ---- 2. coupling window ----------------------------------------------------------------------
beta2 = sp.symbols("beta2", positive=True)
# 47:16 exponent: weight ~ s^{2(|S|-1) - beta^2/(4pi) (sum|a_k|^2 - |sum a_k|^2)}; S = {alpha,-alpha}, |alpha|^2=2
expo = 2 * (2 - 1) - beta2 / (4 * sp.pi) * (2 + 2 - 0)
thr = sp.solve(sp.Eq(expo, 0), beta2)
report("a_1^(1) pair (alpha,-alpha) gives beta^2_UV = 2pi", thr == [2 * sp.pi])
report("beta_SG^2 = 2 beta^2 < 4pi at beta^2 < 2pi (sine-Gordon free-fermion bound)", sp.simplify(2 * thr[0] - 4 * sp.pi) == 0)
rng = np.random.default_rng(7)
viol = 0
for _ in range(20000):
    b2 = rng.uniform(0, 2 * math.pi) * (1 - 1e-12)
    al2 = rng.uniform(0, 2)
    if not b2 * al2 < 4 * math.pi:
        viol += 1
report("beta^2<2pi and |alpha|^2<=2 imply |q|^2<4pi (20000 samples, plus the edge |alpha|^2=2)",
       viol == 0 and (2 * math.pi * (1 - 1e-12)) * 2 < 4 * math.pi)
# the converse fails, so the book must not state an equivalence: |q|^2<4pi with |alpha|^2=1 allows beta^2 up to 4pi
report("converse is false: |alpha|^2 = 1 and beta^2 = 3pi give |q|^2 = 3pi < 4pi with beta^2 > 2pi", 3 * math.pi * 1 < 4 * math.pi)

# ---- 3. free row kernel: eigenvalues and the sign of H ---------------------------------------
r, x, y = sp.symbols("r x y", positive=True)
lam = r + 1 / r - 2
lhs = lam * y**2 + (x - y) ** 2 + (1 - r) * y**2
rhs = (1 - r) * x**2 + (y - r * x) ** 2 / r
report("48:600 completed square identity", sp.simplify(lhs - rhs) == 0)

def Kapply(f, rv):
    # (K f)(x) = int exp(-(x-y)^2/2) f(y) dnu(y), nu density prop. to exp(-lam y^2/2)  (normalisation irrelevant)
    lamv = rv + 1 / rv - 2
    Z = math.sqrt(2 * math.pi / lamv)
    def Kf(xv):
        g = lambda yv: math.exp(-(xv - yv) ** 2 / 2) * f(yv) * math.exp(-lamv * yv**2 / 2) / Z
        return integrate.quad(g, -40, 40, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
    return Kf
rv = math.exp(-math.sqrt(2) / 3)  # generic r in (0,1)
h = lambda yv: math.exp(-(1 - rv) * yv**2 / 2)
Kh = Kapply(h, rv)
rho = Kh(0.0) / h(0.0)
ratios0 = [Kh(xv) / h(xv) for xv in (0.3, 1.1, 2.0)]
report("K h = rho h (vacuum eigenfunction)", max(abs(q - rho) for q in ratios0) < 1e-9 * rho)
# first two excitations: Hermite-type functions in the coordinate sqrt(kappa) x, kappa = 1/r - r
kap = 1 / rv - rv
h1 = lambda yv: h(yv) * yv
h2 = lambda yv: h(yv) * (kap * yv**2 - 1)
K1, K2 = Kapply(h1, rv), Kapply(h2, rv)
e1 = [K1(xv) / h1(xv) / rho for xv in (0.3, 1.1, 2.0)]
e2 = [K2(xv) / h2(xv) / rho for xv in (0.3, 1.7, 2.2)]
report("one-quantum state has multiplier rho*r (e = %.10f vs r = %.10f)" % (e1[0], rv), max(abs(q - rv) for q in e1) < 1e-8)
report("two-quantum state has multiplier rho*r^2", max(abs(q - rv**2) for q in e2) < 1e-8)
# energies -(1/a) log(r_j^{n_j}) with omega_j = 2 arsinh(sin(theta_j/2)), theta_j = j pi / N_x, a = L/N_x
L = math.sqrt(2)
for j in (1, 2, 5):
    for Nx in (200, 2000, 20000):
        a = L / Nx
        om = 2 * math.asinh(math.sin(j * math.pi / Nx / 2))
        E = om / a
    report(f"mode {j}: energy omega_j/a -> j pi/L > 0 (got {E:.6f}, limit {j*math.pi/L:.6f})",
           E > 0 and abs(E - j * math.pi / L) < 1e-4)
print("ALL PASS" if ok else "SOME FAIL")
