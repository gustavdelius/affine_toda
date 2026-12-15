"""Item 6: pointwise (cell-value) convergence behind IntervalPoint.lean / DensityLimit.lean.
For continuum tuples x = ((s_i, X_i))_i, evaluate the lattice density
   f_a(z) = (1/l!) sum_species prod_i lam_i eta_k(h_i) * periodic weight * A_a e^{R_a}
at z = locate(x) (time bins on representatives in (-a/2, 1-a/2], k = floor(t/a)+1) and compare with
   F(x) = 1[all s_i < t] (1/l!) sum_species prod lam_i * exp(-1/2 sum_{i!=j} G_cont q_i.q_j)
          * freeElement * exp(sourceLimit + differenceLimit)
built from the continuum formulas.  Cases: generic interior points, a point near the seam
(s = 0.9995: located at h=0 with eta=1/2 on coarse meshes), s just above and below t,
points near the walls, two nearly coincident points, and equal times."""
import math
import numpy as np
from lattice import Mesh, delta_cont, green_cont, end_cont, free_cont

Lnum, Lden = 3, 2
L = Lnum / Lden
d = 2
SPEC = [(np.array([1.9, 0.7]), 0.8), (np.array([-1.1, 1.6]), 1.3), (np.array([0.0, -2.3]), 0.5)]
Ud = {1: np.array([0.4, -0.3]), 2: np.array([0.2, 0.5]), 4: np.array([-0.35, 0.1])}
Vd = {1: np.array([0.3, 0.25]), 3: np.array([-0.45, 0.2]), 4: np.array([0.15, -0.6])}

def species_tuples(l):
    import itertools
    return list(itertools.product(range(len(SPEC)), repeat=l))

def lattice_value(m, t, pts):
    l = len(pts)
    k = math.floor(t * m.N) + 1
    sites = [m.locate(s, X) for (s, X) in pts]
    if any(z is None for z in sites):
        return float('nan'), sites, k
    U, V = m.pad(Ud), m.pad(Vd)
    tot = 0.0
    for sp in species_tuples(l):
        qs = [SPEC[c][0] for c in sp]
        lam = math.prod(SPEC[c][1] for c in sp)
        tot += lam * m.periodic_weight(sites, qs) * m.slab_ratio(U, V, k, sites, qs)
    return tot / math.factorial(l), sites, k

def cont_value(t, pts):
    l = len(pts)
    if not all(s < t for s, _ in pts):
        return 0.0
    A = free_cont(t, Ud, Vd, L, d)
    tot = 0.0
    for sp in species_tuples(l):
        qs = [SPEC[c][0] for c in sp]
        lam = math.prod(SPEC[c][1] for c in sp)
        per = 0.0
        for i in range(l):
            for j in range(l):
                if i != j:
                    per += green_cont(abs(pts[i][0] - pts[j][0]), pts[i][1], pts[j][1], L) * float(qs[i] @ qs[j])
        src = sum(end_cont(t - s, Ud, X, q, L) - end_cont(s, Vd, X, q, L) for (s, X), q in zip(pts, qs))
        dif = sum(delta_cont(abs(pts[i][0] - pts[j][0]), pts[i][1], pts[j][1], L) * float(qs[i] @ qs[j])
                  for i in range(l) for j in range(l)) / 2
        tot += lam * math.exp(-per / 2) * A * math.exp(src + dif)
    return tot / math.factorial(l)

t = 1 / 4
cases = {
    "l=1 generic":            [(0.137, 0.61)],
    "l=1 near wall":          [(0.2, 0.013)],
    "l=1 near seam s=0.9995": [(0.9995, 0.7)],
    "l=1 s slightly > t":     [(t + 0.003, 0.9)],
    "l=1 s slightly < t":     [(t - 0.003, 0.9)],
    "l=1 small s":            [(0.004, 1.1)],
    "l=2 generic":            [(0.05, 0.4), (0.21, 1.2)],
    "l=2 equal times":        [(0.1, 0.3), (0.1, 1.31)],
    "l=2 close pair":         [(0.12, 0.70), (0.1215, 0.7012)],
    "l=2 one outside":        [(0.12, 0.70), (0.6, 0.2)],
    "l=3 generic + wall":     [(0.03, 0.2), (0.17, 1.49), (0.24, 0.75)],
}
Ns = [16, 64, 256, 1024, 4096]
allok = True
for name, pts in cases.items():
    F = cont_value(t, pts)
    vals = []
    for N in Ns:
        m = Mesh(N, Lnum, Lden, d)
        v, sites, k = lattice_value(m, t, pts)
        vals.append((v, sites, k))
    errs = [abs(v - F) for v, _, _ in vals]
    scale = max(abs(F), 1e-300)
    desc = "  ".join(f"N={N}:{v:.6g} h={[s[0] if s else None for s in st]} k={k}" for N, (v, st, k) in zip(Ns, vals))
    print(f"{name}: F={F:.8g}\n   {desc}")
    if F == 0.0:
        good = vals[-1][0] == 0.0
    else:
        good = errs[-1] / scale < 2e-2 and errs[-1] < errs[2]
    print(("PASS" if good else "FAIL") + f": {name}: cell values converge to F (final rel err {errs[-1]/scale if F else errs[-1]:.2e})")
    allok &= good
print("OVERALL", "PASS" if allok else "FAIL")
