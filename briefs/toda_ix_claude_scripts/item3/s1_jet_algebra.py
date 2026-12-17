"""Item 3, check s1 (written fresh by the item3 referee, not copied).

Generic finite model of the Lean objects in SlabDeriv.lean / SlabOrders.lean /
DiscOrders.lean, to test the *algebra* of the uniqueness test independently of the
Gaussian structure:

  configuration space: x in Z_P^S (S sites, one component), functions on it = C^(P^S)
  vertex(q): multiplication by exp(2 pi i q.x / P), q in Z^S (so vertex(q)vertex(q')=vertex(q+q'))
  K: a generic matrix (any operator; Lean's reference step)
  X = sum_j rowB_j vertex(rowQ_j), j = (site, species)  [X_value, X_sum]
  halfInsert(q, z) = exp(z X) * vertex(q)               [HalfInsertion.lean]
  slab(z, [])=1, slab(z,(q,k)::s) = slab(z,s) K^k halfInsert(q,z)   [SlabDeriv.slab]
  blank 0 = [], blank (k+1) = (0,1)::(0,0)::blank k
  addAt p i s : add p to the charge of entry i
  ordered-type recursion: J(0)(s) = phi(slab(0,s)),
     J(n+1)(s) = sum_{i<len s} sum_j rowB_j J(n)(addAt rowQ_j i s)   [markSum / jet]
Claims tested:
  A  slab(z, blank k) = (e^{zX} K e^{zX})^k                         [blank_step]
  B  d^n/dz^n phi(slab(z,blank k)) at 0 = J(n)(blank k)              [jet_eq, jet_zero]
  C  sum_n J(n)/(2^n n!) = phi(slab(1/2, blank k)) = phi((e^{X/2}Ke^{X/2})^k)  [half_series]
  D  |J(n)/(2^n n!)| <= M 2^-n with M = max_{|z|=1}|phi(slab(z,blank k))|    [half_bound]
  E  regrouping by time slice: each insertion lands at time h with multiplicity
     2*eta_k(h) (eta=1 inside, 1/2 at h=0,k), so J(n)/2^n = sum over time lists of
     prod eta_k(h_i) * (sum over sites/species of phi with charges at those times).
"""
import itertools, math
import numpy as np

rng = np.random.default_rng(20261215)
P, S = 5, 2
dim = P ** S
pts = np.array(list(itertools.product(range(P), repeat=S)))  # (dim, S)

def vertex(q):
    return np.exp(2j * np.pi * (pts @ np.asarray(q)) / P)      # diagonal entries

species_q = [1, -2]                         # integer charges of the two species
rowB = {}                                   # generic positive row activities
jlist = []
for s in range(S):
    for sp, qq in enumerate(species_q):
        q = np.zeros(S, dtype=int); q[s] = qq
        jlist.append((tuple(q), 0.3 + 0.4 * rng.random()))
Xdiag = sum(b * vertex(q) for q, b in jlist)

A = rng.normal(size=(dim, dim)); K = (A @ A.T) / dim + 0.1 * rng.normal(size=(dim, dim))
u = rng.normal(size=dim) + 1j * rng.normal(size=dim)
v = rng.normal(size=dim) + 1j * rng.normal(size=dim)
phi = lambda Op: np.vdot(u, Op @ v)           # <u, Op v>, conj-linear in u like Lean inner

zero = (0,) * S
def blank(k):
    out = []
    for _ in range(k):
        out += [(zero, 1), (zero, 0)]
    return out

def slab_lean(z, s):
    if not s:
        return np.eye(dim, dtype=complex)
    (q, k), rest = s[0], s[1:]
    return slab_lean(z, rest) @ np.linalg.matrix_power(K, k) @ np.diag(np.exp(z * Xdiag) * vertex(q))

def addAt(p, i, s):
    s = list(s)
    if i < len(s):
        q, k = s[i]
        s[i] = (tuple(np.add(q, p)), k)
    return s

def J(n, s):
    if n == 0:
        return phi(slab_lean(0.0, s))
    return sum(b * J(n - 1, addAt(q, i, s)) for i in range(len(s)) for q, b in jlist)

def taylor(f, nmax, radius=1.0, npts=128):
    zs = radius * np.exp(2j * np.pi * np.arange(npts) / npts)
    vals = np.array([f(z) for z in zs])
    c = np.fft.fft(vals) / npts                       # c_n = f^(n)(0)/n! * radius^n
    return np.array([c[n] / radius ** n for n in range(nmax + 1)]), np.max(np.abs(vals))

allok = True
def rep(ok, msg):
    global allok; allok &= bool(ok); print(("PASS " if ok else "FAIL ") + msg)

for k in (1, 2, 3):
    E = lambda z: np.diag(np.exp(z * Xdiag))
    D = lambda z: E(z) @ K @ E(z)
    zt = 0.37 - 0.61j
    err = np.linalg.norm(slab_lean(zt, blank(k)) - np.linalg.matrix_power(D(zt), k)) / np.linalg.norm(slab_lean(zt, blank(k)))
    rep(err < 1e-12, f"A k={k}: slab(z,blank k) = (e^(zX) K e^(zX))^k, rel.err {err:.1e}")
    f = lambda z: phi(np.linalg.matrix_power(D(z), k))
    coef, M = taylor(f, 40)
    for n in range(0, 4 if k < 3 else 3):
        Jn = J(n, blank(k))
        deriv = coef[n] * math.factorial(n)
        e = abs(Jn - deriv) / max(abs(Jn), 1e-300)
        rep(e < 1e-9, f"B k={k} n={n}: f^(n)(0) = J(n)(blank k): {deriv:.6g} vs {Jn:.6g}, rel.err {e:.1e}")
    b = np.array([coef[n] * math.factorial(n) / (2 ** n * math.factorial(n)) for n in range(41)])
    fhalf = phi(np.linalg.matrix_power(D(0.5), k))
    rep(abs(b.sum() - fhalf) / abs(fhalf) < 1e-10, f"C k={k}: sum_n b_n = f(1/2) ({b.sum():.8g} vs {fhalf:.8g})")
    Vphys = np.diag(np.exp(Xdiag / 2)) @ K @ np.diag(np.exp(Xdiag / 2))
    rep(abs(phi(np.linalg.matrix_power(Vphys, k)) - fhalf) / abs(fhalf) < 1e-12,
        f"C' k={k}: f(1/2) is the physical step e^(X/2) K e^(X/2) (full activity per row, half per half row)")
    ratio = max(abs(b[n]) / (M * 2.0 ** -n) for n in range(41))
    rep(ratio <= 1 + 1e-9, f"D k={k}: max_n |b_n|/(M 2^-n) = {ratio:.4f} <= 1 (M = {M:.4g})")

    # E: regrouping by time.  time of entry i in blank k = sum of gaps of entries before it
    s0 = blank(k)
    times = [sum(g for _, g in s0[:i]) for i in range(len(s0))]
    mult = {h: times.count(h) for h in range(k + 1)}
    eta = {h: (0.5 if h in (0, k) else 1.0) for h in range(k + 1)}
    rep(all(mult[h] == 2 * eta[h] for h in range(k + 1)) and set(times) == set(range(k + 1)),
        f"E k={k}: half rows per time slice = 2*eta_k(h): {mult}")
    # regrouped sum at order n: choose times h_1..h_n and (site,species) j_1..j_n;
    # all charges at time h are put on the FIRST half row of that time (any is equivalent).
    first_at = {h: times.index(h) for h in range(k + 1)}
    for n in (1, 2):
        tot = 0
        for hs in itertools.product(range(k + 1), repeat=n):
            w = np.prod([2 * eta[h] for h in hs])
            for js in itertools.product(range(len(jlist)), repeat=n):
                s = s0
                for h, j in zip(hs, js):
                    s = addAt(jlist[j][0], first_at[h], s)
                tot += w * np.prod([jlist[j][1] for j in js]) * phi(slab_lean(0.0, s))
        Jn = J(n, s0)
        e = abs(tot - Jn) / abs(Jn)
        rep(e < 1e-10, f"E k={k} n={n}: regrouped (prod 2 eta) sum = J(n), rel.err {e:.1e}")

print("ALL PASS" if allok else "SOME FAIL")
