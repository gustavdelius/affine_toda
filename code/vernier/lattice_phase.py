"""The a_{2n-1}^(2) spinor scalar factor from the VJS lattice (sec-a2n-lattice).

Regime I of the staggered U_q(a_{2n-1}^(2)) vertex model of Vernier, Jacobsen and
Saleur (arXiv:1601.01559), with the bare thermodynamic equations (37) in Fourier
space, rho + rho^h = r e_1 + K rho, the last entry of row n-1 corrected to rho_n
as (38), (52) and (87) require.  Write u = gamma*nu (nu the Fourier frequency),
w = pi/(2 gamma) - 1 (the omega of ch. 25), T = (2n-1)w + n - 1 and
  g = u/2,  b = (w+1/2)u,  c = (w+1)u/2,  L = n b - c = T u/2.
Inverting, the coefficient of -rho_n^h in the physical equation of sea n is
D(u) = ((1-K)^{-1})_{nn} - 1.  Checks:
  1. D(u) equals sinh(c) sinh(nb) / (2 sinh(g) sinh(b) cosh(L)) - 1, and the
     dressed source is 1/(2 cosh L), whose pole fixes theta = pi*lambda/(T gamma);
  2. D(0) = n(w+1)/2 - 1;
  3. at n = 2, D is the kernel of VJS (61) and twice the rho_2^h coefficient of (58);
  4. 2 int_0^oo cos(y u) D(u) du equals d log F/dt at t = i y, where F = c f is the
     scalar factor of sec-scalar-factor with the lifts a_j = (2j-1)w + j - 1 of
     sec-parameters-bound-states-masses, computed from digamma functions;
  5. the integral does not change when its cutoff is lowered from u = 80 to u = 60;
  6. shifting a_j (j < n) by +1 or -1, or a_n = T up to T + 1, spoils the agreement, so the
     kernel selects these lifts; lowering a_n to T - 1 multiplies F by the block (T)(0) = -1 of
     sec-integer-lifts, a constant, and leaves the kernel unchanged.
"""
import mpmath as mp

mp.mp.dps = 25
S, C = mp.sinh, mp.cosh


def one_minus_K(n, nu, gam):
    """1 - K from VJS (37), with the last term of row n-1 equal to rho_n."""
    r = S(nu*gam/2)/S(nu*mp.pi/2)
    s = S(nu*gam/2)/S(nu*mp.pi/4)
    A = mp.eye(n)
    for j in range(n - 1):
        A[j, j] -= S(nu*(mp.pi/2 - gam))/S(nu*mp.pi/2)
    A[n-1, n-1] -= S(nu*(mp.pi/4 - gam))/S(nu*mp.pi/4)
    for j in range(n - 2):
        A[j, j+1] -= r
        A[j+1, j] -= r
    A[n-2, n-1] -= s
    A[n-1, n-2] -= s
    return A, r


def D_lattice(n, u, w):
    gam = mp.pi/(2*(w + 1))
    A, r = one_minus_K(n, u/gam, gam)
    Ainv = A**-1
    return Ainv[n-1, n-1] - 1, (Ainv*r)[n-1, 0]


def D_closed(n, u, w):
    g, b, c = u/2, (w + mp.mpf(1)/2)*u, (w + 1)*u/2
    L = n*b - c
    return S(c)*S(n*b)/(2*S(g)*S(b)*C(L)) - 1, 1/(2*C(L))


def T_of(n, w):
    return (2*n - 1)*w + n - 1


def dlogF_product(n, w, t, shift=None):
    """d log F/dt for F = c f of sec-scalar-factor, lifts a_j=(2j-1)w+j-1.
    shift = (j, k) raises the j-th lift (1-based) by the integer k."""
    T = T_of(n, w)
    a = [(2*j - 1)*w + j - 1 for j in range(1, n + 1)]
    if shift:
        a[shift[0] - 1] += shift[1]
    f1p = lambda z: mp.fsum(mp.digamma(z - aj) + mp.digamma(1 + z + aj) for aj in a)
    dc = mp.fsum(mp.pi*mp.cot(mp.pi*(t - aj)) for aj in a)
    term = lambda m: (f1p(t + 2*T*(m - 1)) - f1p(-t + 2*T*(m - mp.mpf(1)/2))
                      - f1p(t + 2*T*(m - mp.mpf(1)/2)) + f1p(-t + 2*T*m))
    return dc + mp.nsum(term, [1, mp.inf])


def dlogF_lattice(n, w, y, cut=80):
    # D(u) decays like exp(-u); beyond u = 80 the closed form only adds rounding noise
    f = lambda u: 2*mp.cos(y*u)*D_closed(n, u, w)[0]
    return mp.quad(f, mp.linspace(0, cut, cut//2 + 1))


ok_all = True


def report(name, err, tol):
    global ok_all
    ok = err < tol
    ok_all &= ok
    print(f"{'PASS' if ok else 'FAIL'} {name}: max error {mp.nstr(err, 3)}")


WS = [mp.sqrt(2), mp.e/2, 1/mp.sqrt(3), mp.mpf(7)/mp.sqrt(5)]
US = [mp.mpf('0.013'), mp.mpf('0.2'), mp.mpf('0.7'), 1, mp.mpf('2.3'), 5]

for n in [2, 3, 4, 5, 8]:
    err = 0
    for w in WS:
        for u in US:
            Dl, sl = D_lattice(n, u, w)
            Dc, sc = D_closed(n, u, w)
            err = max(err, abs(Dl - Dc)/abs(1 + Dc), abs(sl - sc)/abs(sc))
    report(f"n={n} lattice D and dressed source equal the closed form (24 points)", err, mp.mpf('1e-18'))

for n in [2, 3, 4, 6]:
    err = max(abs(D_closed(n, mp.mpf('1e-12'), w)[0] - (n*(w + 1)/2 - 1)) for w in WS)
    report(f"n={n} zero-frequency limit D(0) = n(w+1)/2 - 1", err, mp.mpf('1e-9'))

# pole of the dressed source nearest the real axis: cosh(Tu/2) = 0 at u = i pi/T
err = 0
for n in [2, 3, 5]:
    for w in WS:
        err = max(err, abs(1/D_closed(n, 1j*mp.pi/T_of(n, w), w)[1]))
report("dressed source has its nearest pole at u = i pi/T", err, mp.mpf('1e-18'))

# n = 2 against VJS (58) and (61)
err = 0
for w in WS:
    gam = mp.pi/(2*(w + 1))
    for u in US:
        nu = u/gam
        D2 = D_closed(2, u, w)[0]
        vjs61 = S(w*u/2)*C(w*u)/(S(u/2)*C((3*w + 1)*u/2))
        vjs58 = S(nu*(mp.pi/4 - gam/2))*C(nu*(mp.pi/2 - gam))/(S(nu*gam/2)*2*C(nu*(3*mp.pi/4 - gam)))
        err = max(err, abs(D2 - vjs61), abs(D2 - 2*vjs58))
report("n=2 D equals the VJS (61) kernel and twice the rho_2^h coefficient of (58)", err, mp.mpf('1e-18'))

for n in [2, 3, 4, 5, 8]:
    err = 0
    for w in [mp.sqrt(2), 1/mp.sqrt(3)]:
        for yfrac in [mp.mpf('0.31'), mp.mpf('1.7')]:
            y = yfrac*T_of(n, w)/mp.pi
            lat = dlogF_lattice(n, w, y)
            prod = dlogF_product(n, w, 1j*y)
            err = max(err, abs(lat - prod)/abs(prod))
    report(f"n={n} lattice phase 2 int cos(yu) D du equals d log F/dt of the Gamma product", err, mp.mpf('1e-12'))

err = 0
for n in [2, 3, 5]:
    w = mp.sqrt(2)
    y = mp.mpf('0.31')*T_of(n, w)/mp.pi
    err = max(err, abs(dlogF_lattice(n, w, y, 80) - dlogF_lattice(n, w, y, 60)))
report("n=2,3,5 integral unchanged when the cutoff is lowered from u=80 to u=60", err, mp.mpf('1e-22'))

worst, same = mp.inf, 0
for n in [2, 3, 4]:
    w = mp.sqrt(2)
    for yfrac in [mp.mpf('0.31'), mp.mpf('1.7')]:
        y = yfrac*T_of(n, w)/mp.pi
        lat = dlogF_lattice(n, w, y)
        for j in range(1, n + 1):
            for k in (1, -1):
                d = abs(lat - dlogF_product(n, w, 1j*y, (j, k)))/abs(lat)
                if (j, k) == (n, -1):
                    same = max(same, d)
                else:
                    worst = min(worst, d)
ok = worst > mp.mpf('1e-2')
ok_all &= ok
print(f"{'PASS' if ok else 'FAIL'} n=2,3,4 shifting a_j (j<n) by +-1 or a_n by +1 disagrees with the lattice: "
      f"smallest relative difference {mp.nstr(worst, 3)}")
report("n=2,3,4 lowering a_n = T to T-1 leaves d log F/dt unchanged", same, mp.mpf('1e-20'))

print("PASS all" if ok_all else "FAIL some")
