#!/usr/bin/env python3
"""Item 5, check R: brute-force ordered choices on the coherent-vector model versus
(i) the multinomial Taylor expansion of prod_b exp(z X_b) (no product rule),
(ii) Lean's `ordered` recursion with `slabLog = response + pairsLog` (SlabWeights.lean),
(iii) the regrouped site density of the book (48-continuum-window.qmd ~851-866) /
     `intervalDensity` (WickDensity.lean), with a^{2l}, eta_k, 1/l!, species sum,
     periodic G off-diagonal by INDEX, Delta with diagonal.
Also: `slab_change` insertion formula on random slabs (zero gaps, repeated charges),
and mutation tests (wrong signs / multiplicities / diagonals must fail).
All from the definitions: sine modes, omega_j = 2 arsinh(sin(pi j/(2M))), r=e^{-omega},
kappa = 1/r - r, G = explicit inverse of the cylinder Laplacian (4 - neighbours,
periodic in time with N rows, Dirichlet in space).
"""
import numpy as np, itertools, math
rng = np.random.default_rng(515)
PASS_ALL = True
def report(ok, msg):
    global PASS_ALL
    PASS_ALL &= bool(ok)
    print(("PASS" if ok else "FAIL"), msg)

# ---------------- mesh
N = 5                     # rows (time circumference one, a = 1/N)
M = 4                     # spatial intervals, interior sites 1..M-1
a = 1.0/N
S = M-1                   # interior sites
modes = np.arange(1, M)
xs = np.arange(1, M)
bmat = np.sqrt(2.0/M)*np.sin(np.pi*np.outer(modes, xs)/M)   # b_j(x), rows j
omega = 2*np.arcsinh(np.sin(np.pi*modes/(2*M)))
r = np.exp(-omega)
kappa = 1/r - r
report(np.allclose(bmat @ bmat.T, np.eye(S)), "sine basis orthonormal")
report(np.allclose(kappa, 2*np.sinh(omega)), "kappa = 1/r - r = 2 sinh omega")

# cylinder Laplacian on N x S sites, index (h, x) -> h*S + (x-1)
def idx(h, x): return (h % N)*S + (x-1)
Lap = np.zeros((N*S, N*S))
for h in range(N):
    for x in xs:
        i = idx(h, x); Lap[i, i] += 4
        for (hh, yy) in ((h+1, x), (h-1, x), (h, x+1), (h, x-1)):
            if 1 <= yy <= M-1:
                Lap[i, idx(hh, yy)] -= 1
G = np.linalg.inv(Lap)
def Gs(h1, x1, h2, x2): return G[idx(h1, x1), idx(h2, x2)]
# book's mode formula for G (consistency, item 4 territory)
def Gbook(h, x, y):
    return sum(bmat[j, x-1]*bmat[j, y-1]/kappa[j]*(r[j]**h + r[j]**(N-h))/(1-r[j]**N) for j in range(S))
report(all(abs(Gs(h, x, 0, y)-Gbook(h, x, y)) < 1e-12 for h in range(N) for x in xs for y in xs),
       "periodic G mode formula equals explicit inverse (N=5)")
def Copen(h, x, y):
    return sum(bmat[j, x-1]*bmat[j, y-1]*r[j]**h/kappa[j] for j in range(S))

# ---------------- charges / species
R = 2
J = 2
qsp = np.array([[0.9, -0.4], [-0.3, 1.1]])       # species charges (field R)
lam = np.array([0.7, 1.3])                        # activities before Wick ordering
Vnorm = 0.83                                      # ||V_{a,0}|| (any positive number)
u = 0.4*rng.normal(size=(S, R))                   # mode-space endpoint vectors (mode, component)
v = 0.4*rng.normal(size=(S, R))

def shift_row(Q):          # Q: array (S sites, R) -> p (S modes, R):  p_j = (B Q)_j / sqrt(kappa_j)
    return (bmat @ Q)/np.sqrt(kappa)[:, None]
def prop(h, w): return (r**h)[:, None]*w
def ip(x, y): return float(np.sum(x*y))
def rowB(x, s):            # a^2 * lambda_s * exp(G(0x,0x)|q_s|^2/2)
    return a*a*lam[s]*np.exp(Gs(0, x, 0, x)*ip(qsp[s], qsp[s])/2)
def charge_at(x, s):
    Q = np.zeros((S, R)); Q[x-1] = qsp[s]; return Q

# ---------------- coherent matrix element: direct simulation of C(v) -> exp(-v.p-|p|^2/2) C(v+p)
def logmat_sim(slab):      # slab: list of (Q, gap), first entry acts first on the ket
    w = v.copy(); lg = 0.0
    for Q, g in slab:
        p = shift_row(Q)
        lg += -ip(w, p) - ip(p, p)/2
        w = prop(g, w + p)
    return lg + ip(u, w)

# ---------------- Lean definitions (SlabWeights.lean)
def response(uu, vv, slab):
    if not slab: return ip(uu, vv)
    (Q, g), rest = slab[0], slab[1:]
    return -ip(vv, shift_row(Q)) + response(uu, prop(g, vv), rest)
def pairsLog(uu, slab):
    if not slab: return 0.0
    (Q, g), rest = slab[0], slab[1:]
    p = shift_row(Q)
    return -ip(p, p)/2 + response(uu, prop(g, p), rest) + pairsLog(uu, rest)
def slabLog(uu, vv, slab): return response(uu, vv, slab) + pairsLog(uu, slab)
def duration(slab): return sum(g for _, g in slab)
def timeAt(slab, i): return sum(g for _, g in slab[:i])

# random slabs with zero gaps and repeated charges
okA = okB = True
for trial in range(40):
    n = rng.integers(1, 7)
    slab = [(rng.normal(size=(S, R))*(rng.random() < 0.8), int(rng.integers(0, 3))) for _ in range(n)]
    okA &= abs(slabLog(u, v, slab)-logmat_sim(slab)) < 1e-11
    # slab_change: add p at half row i
    i = int(rng.integers(0, n)); P = rng.normal(size=(S, R))
    new = [(Q + (P if b == i else 0), g) for b, (Q, g) in enumerate(slab)]
    k = duration(slab); h = timeAt(slab, i); pp = shift_row(P)
    cross = sum(ip(pp, prop(abs(h - timeAt(slab, b)), shift_row(Q))) for b, (Q, g) in enumerate(slab))
    pred = slabLog(u, v, slab) + ip(u, prop(k-h, pp)) - ip(pp, prop(h, v)) - cross - ip(pp, pp)/2
    okB &= abs(slabLog(u, v, new) - pred) < 1e-11
report(okA, "Lean slabLog (response+pairsLog) = direct coherent-shift simulation, 40 random slabs")
report(okB, "insertion formula u.D_{k-h}p - p.D_h v - |p|^2/2 - sum_b p.D_|h-t_b| w_b (incl. own row), 40 random slabs")

# ---------------- blank slab and the three LHS
def blank(k): return [(np.zeros((S, R)), g) for g in [1, 0]*k]
choices_row = [(x, s) for x in xs for s in range(J)]

def brute_ordered(k, l):
    """sum over ordered l-tuples of (half row, site, species) / (2^l l!)"""
    base = blank(k); nb = len(base); tot = 0.0
    for ch in itertools.product(range(nb), choices_row, repeat=1) if False else \
            itertools.product(itertools.product(range(nb), choices_row), repeat=l):
        slab = [[Q.copy(), g] for Q, g in base]; w = 1.0
        for hb, (x, s) in ch:
            slab[hb][0] += charge_at(x, s); w *= rowB(x, s)
        tot += w*Vnorm**k*np.exp(logmat_sim([tuple(e) for e in slab]))
    return tot/(2**l*math.factorial(l))

def multinomial(k, l):
    """[z^l] prod_b exp(z X_b) at doubled activity, /2^l : sum over n_b with sum l of prod 1/n_b!
    times X_b^{n_b} (ordered tuples within each half row)."""
    base = blank(k); nb = len(base); tot = 0.0
    def comps(n, parts):
        if parts == 1: yield (n,); return
        for i in range(n+1):
            for rest in comps(n-i, parts-1): yield (i,)+rest
    for nvec in comps(l, nb):
        coef = 1.0/np.prod([math.factorial(n) for n in nvec])
        per_row = [list(itertools.product(choices_row, repeat=n)) for n in nvec]
        for sel in itertools.product(*per_row):
            slab = [[Q.copy(), g] for Q, g in base]; w = 1.0
            for hb, tup in enumerate(sel):
                for (x, s) in tup:
                    slab[hb][0] += charge_at(x, s); w *= rowB(x, s)
            tot += coef*w*Vnorm**k*np.exp(logmat_sim([tuple(e) for e in slab]))
    return tot/2**l

def lean_ordered(n, slab):
    if n == 0: return Vnorm**duration(slab)*np.exp(slabLog(u, v, slab))
    tot = 0.0
    for i in range(len(slab)):
        for (x, s) in choices_row:
            new = [(Q + (charge_at(x, s) if b == i else 0), g) for b, (Q, g) in enumerate(slab)]
            tot += rowB(x, s)*lean_ordered(n-1, new)
    return tot
def slabCoeff(k, l): return lean_ordered(l, blank(k))/(math.factorial(l)*2**l)

def eta(k, h): return 1.0 if 0 < h < k else (0.5 if h in (0, k) else 0.0)

def density(k, l, sites, mut=None):
    """book f_a(z) (and Lean intervalDensity) at a tuple of sites z_i=(h_i,x_i)"""
    tot = 0.0
    for sp in itertools.product(range(J), repeat=l):
        q = [qsp[s] for s in sp]
        p = [shift_row(charge_at(x, s)) for (h, x), s in zip(sites, sp)]
        A = Vnorm**k*np.exp(ip(u, prop(k, v)))
        if mut == "eta1":
            wt = np.prod([lam[s]*(1.0 if 0 <= h <= k else 0) for (h, x), s in zip(sites, sp)])
        else:
            wt = np.prod([lam[s]*eta(k, h) for (h, x), s in zip(sites, sp)])
        Gint = 0.0; Dsum = 0.0; E = 0.0
        for i, (hi, xi) in enumerate(sites):
            kh = max(k-hi, 0)                  # Nat subtraction
            sgn = -1.0 if mut != "ketsign" else 1.0
            E += ip(u, prop(kh, p[i])) + sgn*ip(p[i], prop(hi, v))
            for j, (hj, xj) in enumerate(sites):
                qq = ip(q[i], q[j]); hij = abs(hi-hj)
                Gij = Gs(hi, xi, hj, xj)
                Dij = Gij - Copen(hij, xi, xj)
                if i != j or mut == "Gdiag": Gint += Gij*qq
                if i != j or mut != "Dnodiag": Dsum += Dij*qq
        Ra = E + 0.5*Dsum
        tot += wt*np.exp(-0.5*Gint)*A*np.exp(Ra)
    return tot/math.factorial(l)

def regrouped(k, l, mut=None):
    sites = [(h, x) for h in range(N) for x in xs]     # all lattice sites; eta kills h>k
    return a**(2*l)*sum(density(k, l, z, mut) for z in itertools.product(sites, repeat=l))

def close(x, y): return abs(x-y) <= 1e-11*max(1.0, abs(x))

for k, l in [(1, 0), (1, 1), (1, 2), (2, 1), (2, 2), (3, 1), (3, 2), (4, 1), (4, 2), (1, 3), (2, 3)]:
    B = brute_ordered(k, l)
    Mn = multinomial(k, l)
    Lo = slabCoeff(k, l) if l <= 2 or k == 1 else B   # Lean recursion (skip the slow largest)
    Rg = regrouped(k, l)
    report(close(B, Mn), f"k={k} l={l}: ordered choices/(2^l l!) = multinomial Taylor  {B:.12g} vs {Mn:.12g}")
    if not (l == 3 and k > 1):
        report(close(B, Lo), f"k={k} l={l}: = Lean `ordered`/slabCoeff recursion  {Lo:.12g}")
    report(close(B, Rg), f"k={k} l={l}: = book/Lean regrouped a^(2l) sum_z f_a(z)  {Rg:.12g}")

# mutation tests: each wrong variant must disagree (shows the check is sensitive)
for mut, desc in [("ketsign", "ket sign flipped to +p.D_h v"), ("eta1", "endpoint weights 1 instead of 1/2"),
                  ("Gdiag", "periodic G sum including i=j"), ("Dnodiag", "Delta sum without diagonal")]:
    B = brute_ordered(2, 2); Rg = regrouped(2, 2, mut)
    report(not close(B, Rg), f"mutation detected ({desc}): {B:.8g} vs {Rg:.8g}")
print("OVERALL", "PASS" if PASS_ALL else "FAIL")
