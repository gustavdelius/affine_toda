"""f_4^(1) solitons: the 27 amplitude with the lifts fixed by the one-loop soliton masses, and its lowest breather.

Amplitude S = F(t) R(x) (book, sec-amplitude-and-gradation, sec-scalar-factor) with T = 6w + 3/2 and the
zeros of c at a = (w, 3w + 1/2, 4w + 1, T).  The scalar factor F = c f is coded here from its definition;
the R-matrix is the U_q(e_6^(2)) R-matrix on 27 = 26 + 1 of e6R.py.

Checks:
  1. F is unitary and f(T - t) = f(t).  It equals the F of the unlifted zeros (w + 1, 3w + 3/2, 4w + 1, T)
     times a finite CDD factor that obeys the bootstrap of the self-fusion 27 + 27 -> 27 at 2 pi/3.
  2. S is unitary, and at t = w, 3w + 1/2, 4w + 1, T - 1 it has simple poles of residue rank 378, 79, 27, 1.
  3. The lowest breather B (the singlet at t = T - 1) scatters with itself as the CDS particle-2 amplitude
     S_22 at H_b = 2T/(w + 1/2).  S_BB is computed by brute force: four soliton amplitudes act on the
     fourfold tensor product, and the result is projected on B x B with the invariant covector of
     V(x_c) x V(1), read off the rank-one residue of R at t = T - 1.  The other CDS amplitudes S_aa, at
     H_b, at 2T/w and at 2T/(w + 1), do not match.

Run f4rep.py and e6tw.py first with the same OMEGA (default sqrt(7), not a root of unity).
The script runs in about two minutes at the default; S_BB depends on q only through q^2.
"""
import os
import numpy as np
os.environ.setdefault('OMEGA', repr(float(np.sqrt(7))))
from scipy.special import loggamma
exec(open('e6R.py').read().split("u, res = solve_R(0.83+0.29j)")[0])

w = omega
T = 6*w + 1.5
A = np.array([w, 3*w + 0.5, 4*w + 1, T])
print(f"omega = {w:.10f}, T = 6 omega + 3/2 = {T:.10f}, zeros of c at {np.round(A, 6)}")


def report(ok, msg):
    print(("PASS" if ok else "FAIL") + ": " + msg)


# --- the scalar factor F = c f of sec-scalar-factor
def make_F(Avec):
    def c_of(t):
        return np.prod([np.sin(np.pi*(t - a)) for a in Avec])

    def lf1(z):
        return sum(loggamma(z - a) + loggamma(1 + z + a) for a in Avec)

    def logf_partial(t, M, tref=0.2371):
        m = np.arange(1, M + 1)
        def one(tt):
            return (lf1(tt + 2*T*(m - 1)) + lf1(-tt + 2*T*(m - 0.5))
                    - lf1(tt + 2*T*(m - 0.5)) - lf1(-tt + 2*T*m))
        return np.sum(one(t + 0j) - one(tref + 0j))

    def logf(t, M=20000):
        """log f up to a constant; the O(1/M) truncation error is removed by Richardson extrapolation"""
        return 2*logf_partial(t, 2*M) - logf_partial(t, M)

    def g(t):
        return c_of(t)*np.exp(logf(t))

    C = 1/np.sqrt(g(0.31 + 0.07j)*g(-0.31 - 0.07j))
    sg = -np.sign((C*g(1e-7)).real)                  # F(0) = -1
    return (lambda t: sg*C*g(t)), c_of


Fs, c_of = make_F(A)
t1, t2 = 0.83 + 0.4j, 0.61 + 0.2j
u1 = abs(Fs(t1)*Fs(-t1) - 1)
c1 = abs((Fs(T - t2)/c_of(T - t2))/(Fs(t2)/c_of(t2)) - 1)
report(u1 < 1e-4 and c1 < 1e-4, f"scalar factor: |F(t)F(-t) - 1| = {u1:.1e}, |f(T-t)/f(t) - 1| = {c1:.1e}")


# lifting: F of the unlifted zeros (w+1, 3w+3/2) times a finite CDD factor Z, which obeys the
# self-fusion bootstrap Z(theta + i pi/3) Z(theta - i pi/3) = Z(theta) of 27 + 27 -> 27 at 2 pi/3
def blk(x, H, th_):
    return np.sinh(th_/2 + 1j*np.pi*x/(2*H))/np.sinh(th_/2 - 1j*np.pi*x/(2*H))


def Zlift(th_):
    return 1/np.prod([blk(a, T, th_)*blk(T - a, T, th_) for a in (w + 1, 3*w + 1.5)])


F0, _ = make_F(np.array([w + 1, 3*w + 1.5, 4*w + 1, T]))
zr = max(abs(Fs(T*th_/(1j*np.pi))/(F0(T*th_/(1j*np.pi))*Zlift(th_)) - 1) for th_ in (0.3 + 0.2j, -0.5 + 1.1j))
zb = max(abs(Zlift(th_ + 1j*np.pi/3)*Zlift(th_ - 1j*np.pi/3)/Zlift(th_) - 1) for th_ in (0.3 + 0.2j, -0.5 + 1.1j))
report(zr < 1e-4 and zb < 1e-12, f"F = F_unlifted * Z with Z = 1/[(w+1)(T-w-1)(3w+3/2)(T-3w-3/2)] ({zr:.0e}); Z obeys the 27 self-fusion bootstrap ({zb:.0e})")


# --- the soliton amplitude
def Rc(t):
    return Rmatrix(solve_R(np.exp(2j*np.pi*t))[0])


def S(theta):
    t = T*theta/(1j*np.pi)
    return Fs(t)*Rc(t)


th = 0.21 + 0.13j
un = np.abs(S(th) @ S(-th) - np.eye(N2)).max()
report(un < 1e-4, f"unitarity S(theta) S(-theta) = 1 to {un:.1e}")

ok_all = True
for t0, rank_exp, lab in ((A[0], 378, "27 + 27 -> 378"), (A[1], 79, "27 + 27 -> 79"),
                          (A[2], 27, "27 + 27 -> 27"), (T - 1, 1, "lowest breather")):
    th0 = 1j*np.pi*t0/T
    n1, n2 = (np.linalg.norm(S(1j*np.pi*(t0 + d)/T)) for d in (1e-4, 1e-6))
    order = np.log10(n2/n1)/2
    sv = np.linalg.svd(1e-6*S(1j*np.pi*(t0 + 1e-6)/T), compute_uv=False)
    rk = int(np.sum(sv > 1e-4*sv[0]))
    ok = abs(order - 1) < 0.02 and rk == rank_exp
    ok_all &= ok
    print(f"   t = {t0:9.5f} ({lab}): pole order {order:.3f}, residue rank {rk}")
report(ok_all, "simple poles with residue ranks 378, 79, 27, 1 at t = w, 3w + 1/2, 4w + 1, T - 1")

# --- the lowest breather: invariant covector of V(x_c) x V(1)
tB = T - 1
d = 1e-7
Uw, sv, Vh = np.linalg.svd(d*Rc(tB + d))
eta = Vh[0]                                      # residue = |sigma><eta|
xc = np.exp(2j*np.pi*tB)
e0a = np.kron(xc*E[0], I) + np.kron(Kd[0], E[0])  # e_0 on V(x_c) x V(1)
inv = max(np.abs(eta @ e0a).max(), max(np.abs(eta @ dE[i]).max() for i in range(1, 5)))
report(sv[1]/sv[0] < 1e-5 and inv < 1e-5,
       f"R residue at t = T-1 has rank one (sv1/sv0 = {sv[1]/sv[0]:.0e}); its covector is invariant ({inv:.0e})")


def apply2(Mat, psi, pos):
    psi = np.moveaxis(psi, [pos, pos + 1], [0, 1])
    sh = psi.shape
    psi = (Mat @ psi.reshape(N2, -1)).reshape(sh)
    return np.moveaxis(psi, [0, 1], [pos, pos + 1])


ubar = np.pi*tB/T
rng = np.random.default_rng(3)
win = rng.normal(size=N2) + 1j*rng.normal(size=N2)   # any vector with <eta|win> != 0
ee = np.kron(eta, eta)


def SBB(Th, v=win):
    """B(Th) B(0) -> B(0) B(Th): constituents at Th +- i ubar/2 and +- i ubar/2"""
    th_ = [Th + 1j*ubar/2, Th - 1j*ubar/2, 1j*ubar/2, -1j*ubar/2]
    psi = np.kron(v, v).reshape(n, n, n, n)
    psi = apply2(S(th_[1] - th_[2]), psi, 1)
    psi = apply2(S(th_[0] - th_[2]), psi, 0)
    psi = apply2(S(th_[1] - th_[3]), psi, 2)
    psi = apply2(S(th_[0] - th_[3]), psi, 1)
    return (ee @ psi.ravel())/(eta @ v)**2


# --- CDS f_4^(1) particle S-matrix, expanded form (Corrigan, Dorey and Sasaki 1993, section 4)
def curly(x, H, B, th_):
    return blk(x - 1, H, th_)*blk(x + 1, H, th_)/(blk(x - 1 + B, H, th_)*blk(x + 1 - B, H, th_))


def sq(x, H, B, th_):
    return curly(x, H, B, th_)*curly(H - x, H, B, th_)


CDS = {1: lambda H: [1, H/3 + 1],
       2: lambda H: [1, H/3 - 3, H/3 + 1, H/3 + 3],
       3: lambda H: [1, 3, H/3 - 1, H/3 + 1, H/3 + 1, H/3 + 3],
       4: lambda H: [1, 3, 5, H/3 - 3, H/3 - 1, H/3 - 1, H/3 + 1, H/3 + 1, H/3 + 1, H/3 + 3, H/3 + 3, H/3 + 5]}


def cds(a, H, th_):
    return np.prod([sq(x, H, (H - 12)/3, th_) for x in CDS[a](H)])


Hb = 2*T/(w + 0.5)
alts = {f"S_{a}{a} at {nm}": (a, H) for a in (1, 2, 3, 4)
        for H, nm in ((Hb, "H_b"), (2*T/w, "2T/w"), (2*T/(w + 1), "2T/(w+1)")) if not (a == 2 and nm == "H_b")}
pts = (0.37 + 0.21j, 0.05 + 0.6j, -0.2 + 1.9j, 0.15 - 0.7j, 0.3 + 2.8j, -0.1 + 0.15j, 0.25 + 1.2j)
dev, alt_min = [], np.inf
v2 = np.conj(eta)
for Th in pts:
    s = SBB(Th)
    dev.append(abs(s/cds(2, Hb, Th) - 1))
    alt_min = min(alt_min, min(abs(s/cds(a, H, Th) - 1) for a, H in alts.values()))
    print(f"   Theta = {Th:.2f}: S_BB = {s:.8f}, CDS S_22(H_b) = {cds(2, Hb, Th):.8f}")
indep = abs(SBB(pts[0], v2)/SBB(pts[0]) - 1)
report(indep < 1e-8, f"S_BB does not depend on the vector projected on B x B ({indep:.0e})")
report(max(dev) < 1e-4, f"S_BB = CDS S_22 at H_b = 2T/(w+1/2) = {Hb:.8f}: max relative deviation {max(dev):.1e} at {len(pts)} rapidities")
report(alt_min > 1e-2, f"no other CDS S_aa at H_b, 2T/w or 2T/(w+1) matches (closest relative deviation {alt_min:.2f})")
Hp = 1/(1/6 - 1/Hb)
report(abs(Hp - 2*T/w) < 1e-12, f"CDS's H' with 1/H_b + 1/H' = 1/6 is 2T/w = H_s = {2*T/w:.10f}")
