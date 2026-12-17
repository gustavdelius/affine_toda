"""Fix the integer lifts of the f_4^(1) 27 amplitude from its breathers alone.

Chapter 22 (sec-scalar-factor) writes the 27 x 27 amplitude as S = F R, with
F = c f the Gamma-product scalar factor with zeros A = {w+g, 3w+g', 4w+e, T}
and T = 6w + d.  The lowest breather B of the 27 sits in the singlet at t = T-1.
Passing a spectator 27 through its two constituents and projecting on the
singlet gives a scalar.  Because x = exp(2 pi i t) is unchanged by t -> t+1,
the matrices are those of the annihilation configuration at separation T,
where crossing and unitarity make the full product 1.  Hence the breather-27
scalar is K(t) = F(t+D)/F(t+D+1), D = (T-1)/2, and

    S_BB(t) = K(t+D) K(t-D) = F(t) F(t+T-1) / ( F(t+1) F(t+T) ).

This script
  1. checks numerically, from the Gamma-product definition of F in ch. 22,
     that this second difference equals the finite block product
     prod_{a in A} P(a)/P(a+1), P(y) = (y)(T-y),
     (y) = sin(pi(t+y)/2T) / sin(pi(t-y)/2T);
  2. compares that block product exactly (as a divisor of blocks whose
     positions are linear in w, for generic w) with every expanded CDS
     amplitude S_ab (hep-th/9304065, eqs. (3.4), (3.9), (4.5), (4.6) first
     list), with H = 2T/(w+s) for every rational s that could give a match;
  3. scans the lifts g, g' over a wide window and the gradation offset d over
     the values allowed by the self-fusion at 2 pi/3, with e fixed by it.

The R-matrix fixes g in Z, g' in 1/2 + Z and d in 1/2 + Z (ch. 27).  The
self-fusion 27+27 -> 27 at t = 2T/3 fixes e = 2d/3 and d in 3/2 + 3Z.
The gradation formula of ch. 21, 2T = 4 pi h/beta^2 - h^vee with h = 12 and
h^vee = 9, gives d = 3/2 exactly; the scan over d shows what the breathers
say without that input.  They cannot distinguish d = 3/2 from d = 3/2 + 6j,
which is the same amplitude with w replaced by w + j (check 6): the breathers
fix the amplitude as a function of w + j, and the gradation fixes j = 0.

Each check prints one PASS or FAIL line.
"""

from fractions import Fraction as Fr
from collections import Counter
import itertools
import cmath
import math

import numpy as np
from scipy.special import loggamma

HALF = Fr(1, 2)
WIN = int(__import__('os').environ.get('WIN', 8))

# ---------------------------------------------------------------------------
# Exact block algebra.  A position is a triple (p, r, q): y = p*w + r + q*s.
# A block product is a Counter {canonical (p, r): exponent} plus a sign.
# ---------------------------------------------------------------------------


def canon(p, r, d):
    """Canonical form of the block (p w + r) for T = 6w + d, generic w.

    Returns (key, exponent, sign) with (y) = sign * (key)**exponent.
    Uses (y + 2T) = (y), (-y) = 1/(y), (0) = 1 and (T) = -1.
    """
    p, r = Fr(p), Fr(r)
    k = math.floor((p + 6) / 12)          # bring p into [-6, 6)
    p, r = p - 12 * k, r - 2 * d * k
    if p == -6:                           # move to (-6, 6]
        p, r = p + 12, r + 2 * d
    expo = 1
    if p < 0 or (p == 0 and r < 0):
        p, r, expo = -p, -r, -1
        if p == -6 or p > 6:              # cannot happen after the shift
            raise AssertionError
    if p == 0 and r == 0:
        return None, 0, 1
    if p == 6:
        if r == d:
            return None, 0, -1
        if r > d:                         # (6w + r) = 1/(6w + 2d - r)
            r, expo = 2 * d - r, -expo
    return (p, r), expo, 1


class Div:
    """A signed finite product of blocks (y)."""

    def __init__(self):
        self.c = Counter()
        self.sign = 1

    def mul(self, p, r, d, n=1):
        key, e, sg = canon(p, r, d)
        if n % 2:
            self.sign *= sg
        if key is not None:
            self.c[key] += e * n
            if self.c[key] == 0:
                del self.c[key]

    def key(self):
        return (self.sign, frozenset(self.c.items()))


# ---------------------------------------------------------------------------
# The breather side: prod_{a in A} P(a)/P(a+1), P(y) = (y)(T-y).
# ---------------------------------------------------------------------------


def breather_div(g, gp, e, d):
    """Exact divisor of S_BB for zeros w+g, 3w+gp, 4w+e, T and T = 6w+d."""
    D = Div()
    for (p, r) in [(1, g), (3, gp), (4, e), (6, d)]:
        for (pp, rr, n) in [(p, r, 1), (p, r + 1, -1)]:
            D.mul(pp, rr, d, n)             # (a)^{+-1}
            D.mul(6 - pp, d - rr, d, n)     # (T-a)^{+-1}
    return D


def breather_raw(g, gp, e, d):
    """Raw positions (p, r) of the breather blocks, before cancellation."""
    out = []
    for (p, r) in [(1, g), (3, gp), (4, e), (6, d)]:
        for rr in (r, r + 1):
            out += [(Fr(p), Fr(rr)), (Fr(6 - p), Fr(d - rr))]
    return out


# ---------------------------------------------------------------------------
# The CDS side.  (x)_H = sinh(th/2 + i pi x/2H)/sinh(th/2 - i pi x/2H) with
# th = i pi t/T equals our (y) with y = x T/H.  With H = 2T/(w+s) and
# B = (H-12)/3:  T/H = (w+s)/2  and  B T/H = T/3 - 2(w+s).
# A CDS position x = cH*H + c0 + cB*B therefore maps to y = p w + r + q s.
# ---------------------------------------------------------------------------


def cds_pos(cH, c0, cB, d):
    p = 6 * cH + Fr(c0) / 2 + cB * (2 - 2)
    r = d * cH + cB * d / 3
    q = Fr(c0) / 2 - 2 * cB
    return (Fr(p), Fr(r), Fr(q))


def curly(cH, c0):
    """{x}_0 = (x-1)(x+1) / ((x+B-1)(x-B+1)) as a list of (cH, c0, cB, n)."""
    return [(cH, c0 - 1, 0, 1), (cH, c0 + 1, 0, 1),
            (cH, c0 - 1, 1, -1), (cH, c0 + 1, -1, -1)]


def square(cH, c0):
    """[x] = {x}_0 {H-x}_0."""
    return curly(cH, c0) + curly(1 - cH, -c0)


# Expanded CDS list (4.6, first form).  Each centre is (cH, c0, power).
T3 = Fr(1, 3)
T6 = Fr(1, 6)
CDS = {
    (1, 1): [(0, 1, 1), (T3, 1, 1)],
    (1, 2): [(T6, 2, 1), (HALF, 2, 1)],
    (1, 3): [(0, 2, 1), (T3, 0, 1), (T3, 2, 1)],
    (1, 4): [(0, 3, 1), (T3, -1, 1), (T3, 1, 1), (T3, 3, 1)],
    (2, 2): [(0, 1, 1), (T3, -3, 1), (T3, 1, 1), (T3, 3, 1)],
    (2, 3): [(T6, 1, 1), (T6, 3, 1), (HALF, 1, 1), (HALF, 3, 1)],
    (2, 4): [(T6, 0, 1), (T6, 2, 1), (T6, 4, 1), (HALF, 0, 1), (HALF, 2, 1),
             (HALF, 4, 1)],
    (3, 3): [(0, 1, 1), (0, 3, 1), (T3, -1, 1), (T3, 1, 2), (T3, 3, 1)],
    (3, 4): [(0, 2, 1), (0, 4, 1), (T3, -2, 1), (T3, 0, 2), (T3, 2, 2),
             (T3, 4, 1)],
    (4, 4): [(0, 1, 1), (0, 3, 1), (0, 5, 1), (T3, -3, 1), (T3, -1, 2),
             (T3, 1, 3), (T3, 3, 2), (T3, 5, 1)],
}


def cds_blocks(ab):
    out = []
    for (cH, c0, pw) in CDS[ab]:
        for (h, c, b, n) in square(Fr(cH), Fr(c0)):
            out.append((h, c, b, n * pw))
    return out


_cds_cache = {}


def cds_div(ab, s, d):
    if (ab, s, d) in _cds_cache:
        return _cds_cache[(ab, s, d)]
    D = Div()
    for (h, c, b, n) in cds_blocks(ab):
        p, r, q = cds_pos(h, c, b, d)
        D.mul(p, r + q * s, d, n)
    _cds_cache[(ab, s, d)] = D
    return D


def candidate_s(ab, raw_breather, d):
    """Every s at which a CDS block can coincide with a breather block or
    with another CDS block (mod 2T, up to sign).  For s outside this set the
    s-dependent CDS blocks survive and no s-independent product can match."""
    pos = [cds_pos(h, c, b, d) for (h, c, b, n) in cds_blocks(ab)]
    others = ([(p, r, Fr(0)) for (p, r) in raw_breather] + pos
              + [(Fr(0), Fr(0), Fr(0)), (Fr(6), Fr(d), Fr(0))])
    out = {Fr(1, 7), Fr(-5, 13)}          # two generic values as controls
    for (p1, r1, q1) in pos:
        for (p2, r2, q2) in others:
            for sg in (1, -1):
                dq = q1 - sg * q2
                if dq == 0:
                    continue
                dp = p1 - sg * p2
                if dp % 12 != 0:
                    continue
                k = dp // 12
                out.add((sg * r2 + 2 * d * k - r1) / dq)
    return out


# ---------------------------------------------------------------------------
# Numerical evaluation, independent of the exact canonicalisation.
# ---------------------------------------------------------------------------


def blk(y, t, T):
    return cmath.sin(math.pi * (t + y) / (2 * T)) / cmath.sin(math.pi * (t - y) / (2 * T))


def breather_num(A, t, T):
    val = 1
    for a in A:
        val *= blk(a, t, T) * blk(T - a, t, T) / (blk(a + 1, t, T) * blk(T - a - 1, t, T))
    return val


def cds_num(ab, H, t, T):
    """Expanded CDS amplitude from (3.4), (3.9), (4.5) in theta = i pi t/T."""
    B = (H - 12) / 3
    th = 1j * math.pi * t / T

    def rnd(x):
        return cmath.sinh(th / 2 + 1j * math.pi * x / (2 * H)) / cmath.sinh(th / 2 - 1j * math.pi * x / (2 * H))

    def cur(x):
        return rnd(x - 1) * rnd(x + 1) / (rnd(x + B - 1) * rnd(x - B + 1))

    val = 1
    for (cH, c0, pw) in CDS[ab]:
        x = float(cH) * H + float(c0)
        val *= (cur(x) * cur(H - x)) ** pw
    return val


def logF(t, A, T, M):
    """log of F = c f of ch. 22, truncated at M factors, up to a t-independent
    constant (which cancels in the second difference)."""
    A = np.asarray(A, dtype=float)

    def L(u):
        u = np.asarray(u, dtype=complex)[..., None]
        return np.sum(loggamma(u - A) + loggamma(1 + u + A), axis=-1)

    m = np.arange(1, M + 1)
    tot = np.sum(L(t + 2 * T * (m - 1)) + L(-t + 2 * T * (m - 0.5))
                 - L(t + 2 * T * (m - 0.5)) - L(-t + 2 * T * m))
    tot += np.sum(np.log(np.sin(np.pi * (t - A)).astype(complex)))
    return tot


def second_difference(t, A, T, M):
    return np.exp(logF(t, A, T, M) + logF(t + T - 1, A, T, M)
                  - logF(t + 1, A, T, M) - logF(t + T, A, T, M))


# ---------------------------------------------------------------------------

def report(name, ok, info=""):
    print(f"{'PASS' if ok else 'FAIL'} {name}{(': ' + info) if info else ''}")


def main():
    # 1. The second difference of the Gamma product is the finite block product.
    worst = 0.0
    for w in (math.sqrt(7), math.e):
        for (g, gp) in [(0, 0.5), (1, 1.5), (-1, 2.5)]:
            T = 6 * w + 1.5
            A = [w + g, 3 * w + gp, 4 * w + 1, T]
            for t in (0.31 + 0.27j, 2.9 - 0.6j, 7.3 + 0.4j):
                # The truncation error is c1/M + c2/M^2 + ...; larger M is
                # limited by round-off in the sums of log-Gammas.
                v = [second_difference(t, A, T, M) for M in (250, 500, 1000)]
                e1, e2 = 2 * v[1] - v[0], 2 * v[2] - v[1]
                ext = (4 * e2 - e1) / 3
                ref = breather_num(A, t, T)
                worst = max(worst, abs(ext / ref - 1))
    report("F(t)F(t+T-1)/(F(t+1)F(t+T)) = prod P(a)/P(a+1) from the Gamma product",
           worst < 1e-6, f"max rel. diff {worst:.1e} (w = sqrt7, e; three lifts; two Richardson steps in M)")

    # 2. The exact canonical form reproduces the numerical block products.
    worst = 0.0
    w = math.sqrt(7)
    for (g, gp, d) in [(0, HALF, Fr(3, 2)), (2, -HALF, Fr(9, 2)), (-3, Fr(7, 2), Fr(-3, 2))]:
        e = 2 * d / 3
        D = breather_div(g, gp, e, d)
        T = 6 * w + float(d)
        A = [w + g, 3 * w + float(gp), 4 * w + float(e), T]
        for t in (0.4 + 0.3j, 5.1 - 0.2j):
            val = D.sign
            for (p, r), n in D.c.items():
                val *= blk(float(p) * w + float(r), t, T) ** n
            worst = max(worst, abs(val / breather_num(A, t, T) - 1))
    report("exact canonical divisor agrees with direct evaluation", worst < 1e-12,
           f"max rel. diff {worst:.1e}")

    # 3. The scan.
    window = range(-WIN, WIN + 1)
    matches = []
    for d in (Fr(-3, 2), Fr(3, 2), Fr(9, 2)):
        e = 2 * d / 3
        for g in window:
            for gp in (HALF + k for k in window):
                Bd = breather_div(g, gp, e, d)
                raw = breather_raw(g, gp, e, d)
                for ab in CDS:
                    for s in candidate_s(ab, raw, d):
                        if cds_div(ab, s, d).key() == Bd.key():
                            matches.append((d, g, gp, ab, s))
                    # the inverse orientation S_BB(-t) = 1/S_BB(t)
                    inv = Div()
                    inv.c = Counter({k: -v for k, v in Bd.c.items()})
                    inv.sign = Bd.sign
                    for s in candidate_s(ab, raw, d):
                        if cds_div(ab, s, d).key() == inv.key():
                            matches.append((d, g, gp, ab, s, "inverse"))
    n_cases = 3 * len(window) ** 2
    print(f"     scanned d in {{-3/2, 3/2, 9/2}}, g, g'-1/2 in [-{WIN}, {WIN}]: {n_cases} lift choices,"
          f" 10 CDS amplitudes, both orientations, every candidate s")
    for m in matches:
        print("     match:", m)
    expected = [(Fr(3, 2), 0, HALF, (2, 2), HALF)]
    report("the breathers alone select d = 3/2, zeros at w and 3w+1/2, target S_22, H = 2T/(w+1/2)",
           matches == expected, f"{len(matches)} match(es)")

    # 4. The minimal amplitude (g, g') = (1, 3/2) matches nothing, for any H.
    report("minimal lifts (w+1, 3w+3/2) match no CDS amplitude at any H",
           not any(m[1] == 1 and m[2] == Fr(3, 2) for m in matches))

    # 5. Numerical cross-check of the selected match, with CDS evaluated
    #    directly in theta (independent of the y = xT/H conversion).
    worst = 0.0
    for w in (math.sqrt(7), math.e, 3.3166247903554):
        T = 6 * w + 1.5
        H = 2 * T / (w + 0.5)
        A = [w, 3 * w + 0.5, 4 * w + 1, T]
        for t in (0.37 + 0.21j, 3.1 - 0.5j, 9.7 + 0.15j, 14.2 - 0.3j):
            worst = max(worst, abs(breather_num(A, t, T) / cds_num((2, 2), H, t, T) - 1))
    report("S_BB = CDS S_22 at H_b, evaluated numerically", worst < 1e-12,
           f"max rel. diff {worst:.1e}")

    # 6. What the breathers cannot fix.  Replacing w by w+j maps T = 6w+3/2 to
    #    6w+3/2+6j and the zeros to w+j, 3w+1/2+3j, 4w+1+4j; the breather then
    #    matches S_22 at H = 2T/(w+j+1/2).  The breathers fix the amplitude as a
    #    function of the combination w+j, that is up to the coupling map; the
    #    gradation formula of ch. 21 (2T = 4 pi h/beta^2 - h^vee) fixes j = 0.
    ok = all(breather_div(j, HALF + 3 * j, 1 + 4 * j, Fr(3, 2) + 6 * j).key()
             == cds_div((2, 2), HALF + j, Fr(3, 2) + 6 * j).key()
             for j in (-2, -1, 1, 2))
    report("w -> w+j (j = +-1, +-2) gives the same match: the gradation, not the breathers, fixes j = 0", ok)


if __name__ == "__main__":
    main()
