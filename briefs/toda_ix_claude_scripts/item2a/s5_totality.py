"""item2a s5: the occupation-coordinate isometry and the totality ('onto') argument.

Book 'Free evolution in occupation coordinates' and 'The exact free normalization'; Lean FockVectors,
ModePeak (tilt k = e^{-k}, peak m n = prod_j (1-(e^{-n_j}-e^{-m_j})^2)), FullModes (Vanishes.unique)."""
import numpy as np, math, itertools

def report(name, ok, extra=""):
    print(("PASS" if ok else "FAIL"), name, extra)

rng = np.random.default_rng(5)
D = 3; Kmax = 30
occ = list(itertools.product(range(Kmax), repeat=D))
occ_arr = np.array(occ)
logfact = np.array([math.lgamma(k+1) for k in range(Kmax)])

def Mvec(u):
    # M_n(u) = prod_j u_j^{n_j}/sqrt(n_j!)
    out = np.ones(len(occ))
    for j in range(D):
        out *= u[j]**occ_arr[:, j] / np.exp(0.5*logfact[occ_arr[:, j]])
    return out

# 1. Gram: sum_n M_n(u) M_n(v) = exp(u.v)
ok = True
for _ in range(5):
    u = rng.normal(size=D); v = rng.normal(size=D)
    ok &= abs(Mvec(u)@Mvec(v) - math.exp(u@v)) < 1e-10*math.exp(abs(u)@abs(v))
report("sum_n M_n(u) M_n(v) = exp(u.v) (truncated at 30 per mode, D=3)", ok)

# 2. K-action: M_n(r u) = prod r_j^{n_j} M_n(u); parity M_n(-u) = (-1)^{|n|} M_n(u)
u = rng.normal(size=D); r = np.exp(-rng.uniform(0.1, 2, size=D))
report("M_n(r u) = prod_j r_j^{n_j} M_n(u) and M_n(-u) = (-1)^{sum n} M_n(u)",
       np.allclose(Mvec(r*u), np.prod(r**occ_arr, axis=1)*Mvec(u)) and
       np.allclose(Mvec(-u), (-1.0)**occ_arr.sum(1)*Mvec(u)))

# 3. peak polynomial: in [0,1], = 1 exactly at m
m = (2, 0, 5)
tilt = lambda k: np.exp(-np.asarray(k, float))
P = np.prod(1-(tilt(occ_arr)-tilt(np.array(m)))**2, axis=1)
im = occ.index(m)
report("P_m(n) in [0,1], P_m(m)=1, P_m(n)<1 for n != m (grid 30^3)",
       P.min() >= 0 and P.max() <= 1 and P[im] == 1 and np.all(np.delete(P, im) < 1))
# 4. multiplying by e^{-n_j} is the substitution u_j -> e^{-1} u_j (book), and the peak is a polynomial in these factors
ok = True
for j in range(D):
    e = np.ones(D); e[j] = math.exp(-1)
    ok &= np.allclose(Mvec(e*u), np.exp(-occ_arr[:, j])*Mvec(u))
report("M_n(u with u_j -> u_j/e) = e^{-n_j} M_n(u)", ok)
# 5. dominated convergence: sum_n P_m(n)^k M_n(1) x_n -> M_m(1) x_m for a random l^2 vector x
x = rng.normal(size=len(occ))/(1+occ_arr.sum(1))**2
one = Mvec(np.ones(D))
vals = [np.sum(P**k*one*x) for k in (1, 10, 100, 1000, 10000, 100000, 1000000)]
target = one[im]*x[im]
report("sum_n P_m(n)^k M_n(1) x_n -> M_m(1) x_m as k grows: "
       + ", ".join(f"{abs(v-target):.1e}" for v in vals), all(abs(vals[q+1]-target) <= abs(vals[q]-target) for q in range(len(vals)-1))
       and abs(vals[-1]-target) < 1e-3*abs(vals[0]-target), f"(target {target:.3e})")
# Note: convergence is slow because 1-P_m(n) is small when n differs from m only in large entries
# (e^{-n} ~ e^{-m} for large n,m); it still tends to 0 pointwise, and domination by |M_n(1) x_n| is summable.
