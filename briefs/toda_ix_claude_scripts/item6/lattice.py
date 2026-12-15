"""Item 6 referee: lattice and continuum objects written from the definitions
(SlabLimit.md, 48-continuum-window.qmd and the Lean definitions quoted in findings.md),
not from the book's scripts.

Mesh: reference circumference 1, N = T+1 time rows, a = 1/N, M = W+2 = L/a,
spatial sites x = 1..M-1 (Dirichlet walls at 0 and M), modes j = 1..M-1,
d field components.
"""
import math
import numpy as np


class Mesh:
    def __init__(self, N, Lnum, Lden, d):
        assert (N * Lnum) % Lden == 0
        self.N = N
        self.a = 1.0 / N
        self.M = N * Lnum // Lden
        self.L = Lnum / Lden
        self.d = d
        M = self.M
        self.j = np.arange(1, M)
        gap = 2 * np.sin(np.pi * self.j / (2 * M))
        self.om = 2 * np.arcsinh(gap / 2)            # cosh(om) = 1 + gap^2/2
        self.r = np.exp(-self.om)
        self.kap = 2 * np.sinh(self.om)
        # ||V_{a,0}|| modelled as F_a^(1/N), F_a = prod (1-r^N)^d  (<= 1)
        self.normV = math.exp(d * np.sum(np.log1p(-self.r ** N)) / N)

    def sinv(self, x):
        return np.sin(np.pi * self.j * x / self.M)

    def shift(self, x, q):
        """p_{j,c} = sin(pi j x/M) q_c / sqrt(M sinh om_j); array (modes, d)."""
        return (self.sinv(x) / np.sqrt(self.M * np.sinh(self.om)))[:, None] * np.asarray(q)[None, :]

    def mode_kernel(self, x, y):
        return (2.0 / self.M) * self.sinv(x) * self.sinv(y) / self.kap

    def G(self, h, x, y):
        N, r = self.N, self.r
        return float(np.sum(self.mode_kernel(x, y) * (r ** h + r ** (N - h)) / (1 - r ** N)))

    def C(self, h, x, y):
        return float(np.sum(self.mode_kernel(x, y) * self.r ** h))

    def Delta(self, h, x, y):
        N, r = self.N, self.r
        return float(np.sum(self.mode_kernel(x, y) * (r ** (N - h) + r ** (N + h)) / (1 - r ** N)))

    def pad(self, u):
        """u: dict mode(1-based) -> d-vector ; returns (modes, d) array."""
        out = np.zeros((self.M - 1, self.d))
        for jj, val in u.items():
            out[jj - 1] = val
        return out

    # ---- the pieces of slabRatio (WickDensity.lean) ----
    def copies(self, k, h):
        return (1 if h < k else 0) + (1 if h < k + 1 else 0) - (1 if h < 1 else 0)

    def vacuum_term(self, U, V, k):
        return self.normV ** k * math.exp(float(np.sum(U * (self.r ** k)[:, None] * V)))

    def ends(self, U, V, k, sites, qs):
        tot = 0.0
        for (h, x), q in zip(sites, qs):
            p = self.shift(x, q)
            kh = max(k - h, 0)                       # natural subtraction
            tot += float(np.sum(U * (self.r ** kh)[:, None] * p)) - float(np.sum(p * (self.r ** h)[:, None] * V))
        return tot

    def image_log(self, sites, qs):
        tot = 0.0
        for (h1, x1), q1 in zip(sites, qs):
            for (h2, x2), q2 in zip(sites, qs):
                tot += self.Delta(abs(h1 - h2), x1, x2) * float(np.dot(q1, q2))
        return tot / 2

    def slab_ratio(self, U, V, k, sites, qs):
        eta = 1.0
        for (h, x) in sites:
            eta *= self.copies(k, h) / 2
        return eta * self.vacuum_term(U, V, k) * math.exp(self.ends(U, V, k, sites, qs) + self.image_log(sites, qs))

    def periodic_weight(self, sites, qs):
        tot = 0.0
        n = len(sites)
        for i in range(n):
            for j in range(n):
                if i != j:
                    (h1, x1), (h2, x2) = sites[i], sites[j]
                    tot += self.G(abs(h1 - h2), x1, x2) * float(np.dot(qs[i], qs[j]))
        return math.exp(-tot / 2)

    # ---- locate (Grid.lean: time bins Ioc(-a/2+h a, -a/2+(h+1)a) on rep in (-a/2,1-a/2];
    #      space bins Ioc(a/2 + j a, a/2+(j+1)a), coord = j+1) ----
    def locate(self, s, X):
        a = self.a
        rep = s if s <= 1 - a / 2 else s - 1
        h = math.ceil((rep + a / 2) / a) - 1
        jx = math.ceil((X - a / 2) / a) - 1
        assert 0 <= h <= self.N - 1, (s, h)
        if not (0 <= jx <= self.M - 2):
            return None                              # point in a wall strip of width a/2: no cell yet
        return h, jx + 1


def ratio_cap(L, U, V, qs):
    S = sum(2 * math.exp(-(n + 1) / (2 * L)) / (1 - math.exp(-1 / L)) for n in range(20000))
    uv = float(np.sum(np.abs(U) * np.abs(V)))
    endcap = sum(float(np.sum(np.abs(q)[None, :] * np.abs(U))) + float(np.sum(np.abs(q)[None, :] * np.abs(V))) for q in qs)
    img = sum(S * abs(float(np.dot(q1, q2))) for q1 in qs for q2 in qs) / 2
    return math.exp(uv) * math.exp(endcap + img)


# ---- continuum limits ----
def nu(j, L):
    return j * math.pi / L


def B_L(L, jmax=4000):
    return sum(math.log1p(-math.exp(-nu(j, L))) for j in range(1, jmax))


JM = 400


def delta_cont(s, X, Y, L):
    jj = np.arange(1, JM + 1)
    n = jj * math.pi / L
    w = (np.exp(-(1 - s) * n) + np.exp(-(1 + s) * n)) / (-np.expm1(-n))
    return float(np.sum(np.sin(n * X) * np.sin(n * Y) / (L * n) * w))


def open_cont(s, X, Y, L):
    """sum_j sin(nu X) sin(nu Y) e^{-nu s}/(L nu), closed form, stable."""
    sg = math.pi * s / L
    tm = math.pi * (X - Y) / L
    tp = math.pi * (X + Y) / L
    e = math.exp(-sg)
    lm = math.expm1(-sg) ** 2 + 4 * e * math.sin(tm / 2) ** 2
    lp = math.expm1(-sg) ** 2 + 4 * e * math.sin(tp / 2) ** 2
    return (math.log(lp) - math.log(lm)) / (4 * math.pi)


def green_cont(s, X, Y, L):
    """periodic (circumference 1) Dirichlet Green, 0<=s<=1: open(s)+open(1-s)+ images."""
    return open_cont(s, X, Y, L) + delta_cont(s, X, Y, L)


def end_cont(tau, Ud, X, q, L):
    tot = 0.0
    for jj, val in Ud.items():
        n = nu(jj, L)
        tot += float(np.dot(val, q)) * math.exp(-tau * n) * math.sin(n * X) / math.sqrt(L * n)
    return tot


def free_cont(t, Ud, Vd, L, d):
    s = sum(math.exp(-t * nu(jj, L)) * float(np.dot(Ud[jj], Vd[jj])) for jj in Ud if jj in Vd)
    return math.exp(t * d * B_L(L)) * math.exp(s)
