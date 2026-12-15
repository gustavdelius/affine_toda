"""Item 3, checks 5 and 6 on an actual lattice row.

Row with M = 3 spatial intervals (two interior sites, two sine modes), one field
component.  Everything is built from the definitions in
part9-foundations/48-continuum-window.qmd ('Free evolution in occupation coordinates',
'The positive orders as finite sums'):

  theta_j = j pi/M, lambda_j = 4 sin^2(theta_j/2), omega_j = 2 arsinh(sin(theta_j/2)),
  r_j = exp(-omega_j), kappa_j = 1/r_j - r_j,
  row law nu ~ exp(-sum lambda_j y_j^2/2) in sine coordinates y = B x,
  (K f)(x) = int exp(-|x-x'|^2/2) f(x') dnu(x'),
  h = exp(-sum (1-r_j) y_j^2/2),
  C(u) = h/||h|| exp(|u|^2/2 + i sum sqrt(kappa_j) u_j y_j).

Integrals are done by the trapezoid rule on a tensor grid in the sine coordinates
(spectrally accurate for these Gaussians).  No book script is used.
"""
import itertools
import math
import numpy as np

M = 3
modes = np.arange(1, M)
sites = np.arange(1, M)
theta = modes * np.pi / M
lam = 4 * np.sin(theta / 2) ** 2
omega = 2 * np.arcsinh(np.sin(theta / 2))
r = np.exp(-omega)
kappa = 1 / r - r
Bmat = np.sqrt(2 / M) * np.sin(np.pi * np.outer(modes, sites) / M)   # B[j, s] = b_j(s)

ok_all = True


def report(good, msg):
    global ok_all
    ok_all &= bool(good)
    print(f"{'PASS' if good else 'FAIL'}  {msg}")


report(np.allclose(Bmat @ Bmat.T, np.eye(M - 1)), "sine change of basis B is orthogonal")
lap = 2 * np.eye(M - 1) - np.eye(M - 1, k=1) - np.eye(M - 1, k=-1)
report(np.allclose(Bmat @ lap @ Bmat.T, np.diag(lam)), "B diagonalises the Dirichlet Laplacian with lambda_j")
report(np.allclose(2 + lam, 1 / r + r), "2 + lambda_j = 1/r_j + r_j")

# ---- grid in sine coordinates -------------------------------------------------
Y, dy = 7.0, 0.125
g1 = np.arange(-Y, Y + dy / 2, dy)
n1 = len(g1)
Y1, Y2 = np.meshgrid(g1, g1, indexing="ij")
ys = [Y1, Y2]
# sqrt of the nu-weights, mode by mode
sw = [np.sqrt(np.sqrt(l / (2 * np.pi)) * np.exp(-l * g1 ** 2 / 2) * dy) for l in lam]
SW = np.outer(sw[0], sw[1])
# symmetrised one-dimensional kernels: Ktilde = sqrt(w) k sqrt(w)
k1d = np.exp(-(g1[:, None] - g1[None, :]) ** 2 / 2)
Kt = [s[:, None] * k1d * s[None, :] for s in sw]


def applyK(F):
    return Kt[0] @ F @ Kt[1].T


def inner(F, G):
    return np.vdot(F, G)


hfun = np.exp(-sum((1 - r[j]) * ys[j] ** 2 / 2 for j in range(2)))
ht = SW * hfun
hnorm = np.sqrt(inner(ht, ht).real)
rho = np.prod(np.sqrt(r * lam))                 # my closed form for K h = rho h
report(np.max(np.abs(applyK(ht) - rho * ht)) < 1e-12, f"K h = rho h with rho = prod sqrt(r_j lambda_j) = {rho:.12f}")


def C(u):
    u = np.asarray(u, float)
    ph = sum(np.sqrt(kappa[j]) * u[j] * ys[j] for j in range(2))
    return ht / hnorm * np.exp(u @ u / 2 + 1j * ph)


def vertex(q0, s):
    """multiplication by e^{i q.x} for the charge q0 at interior site s (index 0,1)."""
    return np.exp(1j * q0 * sum(Bmat[j, s] * ys[j] for j in range(2)))


def shift(q0, s):
    return Bmat[:, s] * q0 / np.sqrt(kappa)


u = np.array([0.4, -0.7])
v = np.array([-0.3, 0.55])
report(abs(inner(C(u), C(v)) - np.exp(u @ v)) < 1e-12, f"<C(u),C(v)> = exp(u.v): {inner(C(u), C(v)):.12f} vs {np.exp(u @ v):.12f}")
report(np.max(np.abs(applyK(C(v)) - rho * C(r * v))) < 1e-12, "K C(v) = rho C(r v)")
q0, s0 = 0.9, 1
p = shift(q0, s0)
lhs = vertex(q0, s0) * C(v)
rhs = np.exp(-v @ p - p @ p / 2) * C(v + p)
report(np.max(np.abs(lhs - rhs)) < 1e-13, "charge shift: e^{iq.x} C(v) = exp(-v.p - |p|^2/2) C(v+p), p_j = (Bq)_j/sqrt(kappa_j)")

# ---- slab matrix elements -----------------------------------------------------
c0 = 0.8 / rho            # V0 = c0 K is the stand-in for V_{a,0}; ||V0|| = c0 rho = 0.8
normV0 = c0 * rho


def closed_form(slab, u, v):
    """slab = list of (shift vector p, gap); first entry acts first (ket side)."""
    w = np.array(v, float)
    logamp = 0.0
    for pvec, gap in slab:
        logamp += -w @ pvec - pvec @ pvec / 2
        w = w + pvec
        logamp += gap * np.log(normV0)
        w = r ** gap * w
    return np.exp(logamp + u @ w)


def numeric(slab_mult, u, v):
    """slab_mult = list of (multiplier array, gap)."""
    F = C(v)
    for mult, gap in slab_mult:
        F = mult * F
        for _ in range(gap):
            F = c0 * applyK(F)
    return inner(C(u), F)


rng = np.random.default_rng(7)
worst = 0.0
allpos = True
for trial in range(8):
    length = rng.integers(1, 6)
    slab, slab_mult = [], []
    for _ in range(length):
        qq = rng.choice([0.9, -1.3, 0.0, 2.1])
        ss = rng.integers(0, 2)
        gap = int(rng.integers(0, 3))
        # allow a second charge on the same half row (repeated choices)
        pvec = shift(qq, ss)
        mult = vertex(qq, ss)
        if rng.random() < 0.4:
            q2, s2 = rng.choice([0.9, -1.3]), rng.integers(0, 2)
            pvec = pvec + shift(q2, s2)
            mult = mult * vertex(q2, s2)
        slab.append((pvec, gap))
        slab_mult.append((mult, gap))
    a, b_ = numeric(slab_mult, u, v), closed_form(slab, u, v)
    worst = max(worst, abs(a - b_) / abs(b_))
    allpos &= (b_ > 0) and abs(a.imag) < 1e-12 * abs(a) and a.real > 0
report(worst < 1e-11, f"slab matrix element, 8 random lists of (charge, gap): max rel.err {worst:.1e}")
report(allpos, "these matrix elements are strictly positive reals (real u, v)")

# ---- Taylor coefficients of f(zeta) = <C(u),(e^{zeta X} V0 e^{zeta X})^k C(v)> ----
charges = [0.9, -1.3]                       # two species, generic charges
act = np.array([[0.31, 0.17], [0.23, 0.29]])   # row activity b[site, species] > 0
labels = [(s, j) for s in range(2) for j in range(2)]
Xfun = sum(act[s, j] * vertex(charges[j], s) for (s, j) in labels)
bsum = act.sum()
report(np.max(np.abs(Xfun)) <= bsum + 1e-14, f"|X| <= b = {bsum:.2f} pointwise")


def f(zeta, k):
    E = np.exp(zeta * Xfun)
    F = C(v)
    for _ in range(k):
        F = E * (c0 * applyK(E * F))
    return inner(C(u), F)


def taylor(k, lmax, npts=64, rad=1.0):
    th = 2 * np.pi * np.arange(npts) / npts
    vals = np.array([f(rad * np.exp(1j * t), k) for t in th])
    c = np.fft.fft(vals) / npts
    return [c[l] / rad ** l for l in range(lmax + 1)], np.max(np.abs(vals))


def ordered_sum(k, l):
    total, minterm = 0.0, np.inf
    half_labels = list(itertools.product(range(2 * k), labels))
    for choice in itertools.product(half_labels, repeat=l):
        pv = [np.zeros(2) for _ in range(2 * k)]
        w = 1.0
        for (hrow, (s, j)) in choice:
            pv[hrow] = pv[hrow] + shift(charges[j], s)
            w *= act[s, j]
        slab = [(pv[hrow], 1 if hrow % 2 == 0 else 0) for hrow in range(2 * k)]
        term = w * closed_form(slab, u, v)
        minterm = min(minterm, term)
        total += term
    return total, minterm


for k in (1, 2, 3):
    c, Mmax = taylor(k, 12)
    free = normV0 ** k * np.exp(u @ (r ** k * v))
    report(abs(c[0] - free) / free < 1e-11, f"k={k} l=0: b_0 = ||V0||^k exp(u.D_k v) (free element), rel.err {abs(c[0] - free) / free:.1e}")
    for l in (1, 2):
        s, mn = ordered_sum(k, l)
        b_l = c[l] / 2 ** l                    # = f^{(l)}(0) / (2^l l!)
        mine = s / (2 ** l * math.factorial(l))
        err = abs(b_l - mine) / abs(mine)
        report(err < 1e-10, f"k={k} l={l}: b_l = ordered sum/(2^l l!) = {mine:.12f}, numeric {b_l.real:.12f}{b_l.imag:+.1e}i, rel.err {err:.1e}")
        report(mn > 0, f"k={k} l={l}: every summand is > 0 (smallest {mn:.3e})")
    # physical point and the Cauchy bound
    phys = f(0.5, k)
    ssum = sum(c[l] / 2 ** l for l in range(13))
    report(abs(ssum - phys) < 1e-3 * abs(phys), f"k={k}: partial sum of b_l (l<=12) vs f(1/2): {ssum.real:.9f} vs {phys.real:.9f}")
    report(all(abs(c[l]) / 2 ** l <= Mmax * 2.0 ** -l * (1 + 1e-9) for l in range(13)),
           f"k={k}: |b_l| <= M 2^-l with M = max_|zeta|=1 |f| = {Mmax:.6f}")
    # e^{X/2} V0 e^{X/2} = e^{b} * (weight-normalised step): the physical step at zeta = 1/2
    Wgt = np.exp(sum(act[s, j] / 2 * (vertex(charges[j], s) - 1) for (s, j) in labels))  # half multiplier of T_a
    F = C(v)
    for _ in range(k):
        F = Wgt * (applyK(Wgt * F))
    Ta_elem = inner(C(u), F)                 # <C(u), T_a^k C(v)> with K unnormalised
    Va_elem = (np.exp(bsum) * c0) ** k * Ta_elem   # V_a = e^{b} c0 T_a  when V_{a,0} = c0 K
    report(abs(Va_elem - phys) / abs(phys) < 1e-11,
           f"k={k}: D(1/R)^k = V_a^k with V_a = e^b c0 T_a (the e^b cancels e^-b in T_a's multiplier), rel.err {abs(Va_elem - phys) / abs(phys):.1e}")

print("ALL PASS" if ok_all else "SOME FAIL")
