"""f_4^(1) solitons: the lowest breathers of the 27, 79 and 378 against the CDS particle S-matrix.

Amplitude S = F(t) R(x) of f4lifted.py (T = 6w + 3/2, zeros of c at w, 3w + 1/2, 4w + 1, T).
The 79 (U) and 378 (Y) are bound states of two 27s (V) at t = 3w + 1/2 and t = w.  Each is represented by the
covectors eta of the rank-79 or rank-378 residue of R on V(x) x V(1), which intertwine onto the bound state.

Checks:
  1. The residues have ranks 79 and 378, and eta intertwines U_q(e_6^(2)) onto a representation of that size.
  2. Singlet positions.  U x U has an invariant covector at relative position t = T - 1/2 and none at T - 1;
     Y x Y has one at T - 1 and none at T - 1/2; V x V has one at T - 1 (it agrees with the residue covector).
     The 79 has a second singlet at T - 1 (its second breather).  Invariant covectors are found among the pairs of
     opposite weight.
  3. Breather scalars.  For B_X = V, U, Y the amplitude of B_X with a spectator 27 is a scalar times the identity;
     it is computed by brute force on V^(n+1) (n = 2 or 4 constituents).
  4. Breather-breather amplitudes S_{B_i B_j}(Theta) = prod over the constituents of B_j of the scalar of B_i,
     compared with the expanded CDS list at H_b = 2T/(w + 1/2), with CDS labels 1 = U, 2 = V, 3 = Z, 4 = Y.
     Z = 3732 is the U U bound state at t = w + 1/2 and its lowest breather sits at T - 1/2; it enters only as a
     second argument (eight constituents), so S_33 is not tested.  S_ij = S_ji is checked for i, j in {1, 2, 4}.

Run f4rep.py and e6tw.py first with the same OMEGA (default sqrt(7)).  About 5 GB and 20 minutes with 4 cores; run on Viking.
"""
import os
import time
import numpy as np
os.environ.setdefault('OMEGA', repr(float(np.sqrt(7))))
import scipy.sparse as sp
exec(open('e6R.py').read().split("u, res = solve_R(0.83+0.29j)")[0])

t_start = time.time()
w = omega
T = 6*w + 1.5
A = np.array([w, 3*w + 0.5, 4*w + 1, T])
NPTS = int(os.environ.get('NPTS', '4'))
print(f"omega = {w:.10f}, T = {T:.10f}", flush=True)


def report(ok, msg):
    print(("PASS" if ok else "FAIL") + ": " + msg, flush=True)


# ---------------------------------------------------------------- scalar factor F = c f (sec-scalar-factor)
# Evaluated with mpmath at 30 digits: M = 50 terms of the Gamma-product and five levels of Richardson
# extrapolation in 1/M give F(t)F(-t) = 1 to about 1e-14 (double precision loses ~1e-5 to cancellations).
import mpmath as mp
mp.mp.dps = 30
_wm = mp.mpf(os.environ['OMEGA'])
_Tm = 6*_wm + mp.mpf(3)/2
_Am = [_wm, 3*_wm + mp.mpf(1)/2, 4*_wm + 1, _Tm]


def _lf1(z):
    return mp.fsum(mp.loggamma(z - a) + mp.loggamma(1 + z + a) for a in _Am)


def _term(t, m):
    h = mp.mpf(1)/2
    return _lf1(t + 2*_Tm*(m - 1)) + _lf1(-t + 2*_Tm*(m - h)) - _lf1(t + 2*_Tm*(m - h)) - _lf1(-t + 2*_Tm*m)


def logf(t, M=50, lev=5):
    t = mp.mpc(t)
    tr = mp.mpf('0.2371')
    parts, s_, m = [], mp.mpc(0), 0
    for k in range(lev):
        while m < M*2**k:
            m += 1
            s_ += _term(t, m) - _term(tr, m)
        parts.append(s_)
    for j in range(1, lev):
        parts = [(2**j*parts[k + 1] - parts[k])/(2**j - 1) for k in range(len(parts) - 1)]
    return parts[0]


def g(t):
    t = mp.mpc(t)
    return mp.fprod(mp.sin(mp.pi*(t - a)) for a in _Am)*mp.exp(logf(t))


_C = 1/mp.sqrt(g(0.31 + 0.07j)*g(-0.31 - 0.07j))
_sg = -1 if mp.re(_C*g(1e-7)) > 0 else 1


def Fs(t):
    return complex(_sg*_C*g(complex(t)))


t1 = 0.83 + 0.4j
report(abs(Fs(t1)*Fs(-t1) - 1) < 1e-12, f"scalar factor unitary to {abs(Fs(t1)*Fs(-t1) - 1):.1e}")


def Rc(t):
    return Rmatrix(solve_R(np.exp(2j*np.pi*t))[0])


_Scache = {}


def S(theta):
    key = complex(np.round(theta, 13))
    if key not in _Scache:
        t = T*theta/(1j*np.pi)
        _Scache[key] = Fs(t)*Rc(t)
    return _Scache[key]


# ---------------------------------------------------------------- generators on V(y1) x V(y2)
Kinv = {i: np.linalg.inv(Kd[i]) for i in range(5)}


def gens_pair(y1, y2):
    """Delta(e_i), Delta(f_i), Delta(K_i) on V(y1) x V(y2) (coproduct of e6R.py)"""
    out = {}
    for i in range(5):
        s1, s2 = (y1, y2) if i == 0 else (1, 1)
        out[('e', i)] = np.kron(s1*E[i], I) + np.kron(Kd[i], s2*E[i])
        out[('f', i)] = np.kron(F[i]/s1, Kinv[i]) + np.kron(I, F[i]/s2)
        out[('K', i)] = np.kron(Kd[i], Kd[i])
    return out


def gens_V():
    out = {}
    for i in range(5):
        out[('e', i)] = E[i].copy(); out[('f', i)] = F[i].copy(); out[('K', i)] = Kd[i].copy()
    return out


def residue(t0, d=1e-5):
    """residue of R at the simple pole t0: Richardson on symmetric differences (intertwines to ~1e-14)"""
    A = lambda h: h*(Rc(t0 + h) - Rc(t0 - h))/2
    return (4*A(d) - A(2*d))/3


def bound_state(tX, rank, name):
    """eta (rank x 729): covectors of the residue of R at t = tX; generators of X(1) from V(r) x V(1/r)"""
    _, sv, Vh = np.linalg.svd(residue(tX))
    ok_rank = sv[rank - 1]/sv[0] > 1e-4 and sv[rank]/sv[0] < 1e-8
    eta = Vh[:rank]
    etap = np.linalg.pinv(eta)
    r = np.exp(1j*np.pi*tX)
    G2 = gens_pair(r, 1/r)
    GX, res = {}, 0.0
    for k, M in G2.items():
        GX[k] = eta @ M @ etap
        res = max(res, np.abs(eta @ M - GX[k] @ eta).max()/max(1, np.abs(M).max()))
    report(ok_rank and res < 1e-11, f"{name}: residue at t = {tX:.6f} has rank {rank} "
           f"(sv[{rank}]/sv[0] = {sv[rank]/sv[0]:.0e}); eta intertwines to {res:.0e}")
    return eta, GX


def scale_y(GX, y):
    """generators of X(y): e_0 -> y e_0, f_0 -> f_0/y"""
    out = dict(GX)
    out[('e', 0)] = y*GX[('e', 0)]
    out[('f', 0)] = GX[('f', 0)]/y
    return out


def singlet(GX, rel_t):
    """invariant covectors kappa on X(ya) x X(yb), ya/yb = exp(2 pi i rel_t), among pairs of opposite weight.
    Returns (null dimension, kappa in the original coordinates as an n x n matrix, smallest eigenvalues)."""
    n = GX[('K', 1)].shape[0]
    rng = np.random.default_rng(7)
    Kc = sum(rng.normal()*GX[('K', i)] for i in range(5))
    lam, P = np.linalg.eig(Kc)
    Pi = np.linalg.inv(P)
    Kw = np.array([[(Pi @ GX[('K', i)] @ P)[a, a] for a in range(n)] for i in range(5)])   # 5 x n
    prod = Kw[:, :, None]*Kw[:, None, :]
    allowed = np.argwhere(np.all(np.abs(prod - 1) < 1e-6, axis=0))
    nu = len(allowed)
    ya, yb = np.exp(1j*np.pi*rel_t), np.exp(-1j*np.pi*rel_t)
    Ga, Gb = scale_y(GX, ya), scale_y(GX, yb)
    Gram = np.zeros((nu, nu), complex)
    for i in range(5):
        for kind in ('e', 'f'):
            ga = Pi @ Ga[(kind, i)] @ P
            gb = Pi @ Gb[(kind, i)] @ P
            tol = 1e-12*max(np.abs(ga).max(), np.abs(gb).max())
            ga[np.abs(ga) < tol] = 0
            gb[np.abs(gb) < tol] = 0
            rows, cols, vals = [], [], []
            for r_, (a, b) in enumerate(allowed):
                if kind == 'e':      # kappa (g x 1 + K x g)
                    ca, cb = ga[a, :], Kw[i, a]*gb[b, :]
                    nz = np.nonzero(ca)[0]; rows += [r_]*len(nz); cols += list(nz*n + b); vals += list(ca[nz])
                    nz = np.nonzero(cb)[0]; rows += [r_]*len(nz); cols += list(a*n + nz); vals += list(cb[nz])
                else:                # kappa (g x K^-1 + 1 x g)
                    ca, cb = ga[a, :]/Kw[i, b], gb[b, :]
                    nz = np.nonzero(ca)[0]; rows += [r_]*len(nz); cols += list(nz*n + b); vals += list(ca[nz])
                    nz = np.nonzero(cb)[0]; rows += [r_]*len(nz); cols += list(a*n + nz); vals += list(cb[nz])
            Rm = sp.csr_matrix((vals, (rows, cols)), shape=(nu, n*n))
            Gram += (Rm @ Rm.conj().T).toarray()
    ev, V_ = np.linalg.eigh(Gram)
    ev = ev/ev[-1]
    null = int(np.sum(ev < 1e-12))
    kw = np.zeros((n, n), complex)
    for r_, (a, b) in enumerate(allowed):
        kw[a, b] = V_[r_, 0].conj()      # Gram = Rm Rm^H, so the null vector is conj(kappa)
    kappa = Pi.T @ kw @ Pi            # kappa(c) = sum kw_ab (Pi c Pi^T)_ab for coordinates c
    return null, kappa, ev[:3], nu


# ---------------------------------------------------------------- species and their lowest breathers
uU = np.pi*(3*w + 0.5)/T      # U = V V at t = 3w + 1/2
uY = np.pi*w/T                # Y = V V at t = w
uZ = np.pi*(w + 0.5)/T        # Z = U U at t = w + 1/2
bar = {'V': np.pi*(T - 1)/T, 'U': np.pi*(T - 0.5)/T, 'Y': np.pi*(T - 1)/T, 'Z': np.pi*(T - 0.5)/T}

GV = gens_V()
etaU, GU = bound_state(3*w + 0.5, 79, "27 + 27 -> 79")
etaY, GY = bound_state(w, 378, "27 + 27 -> 378")

kap = {}
# lowest singlet at `good`; `bad` must have none, except for U, whose second breather sits at T - 1
for name, GX, good, bad in (('V', GV, T - 1, T - 0.5), ('U', GU, T - 0.5, T - 1), ('Y', GY, T - 1, T - 0.5)):
    n_good, kappa, evg, nu = singlet(GX, good)
    n_bad, _, evb, _ = singlet(GX, bad)
    ok = n_good == 1 and (n_bad == 0 or name == 'U')
    report(ok, f"{name} x {name}: {n_good} singlet at T - {T - good:.1f} (eigenvalues {evg[0]:.0e}, {evg[1]:.0e}), "
               f"{n_bad} at T - {T - bad:.1f} (eigenvalues {evb[0]:.0e}, {evb[1]:.0e}); {nu} opposite-weight pairs"
               f"  [{time.time()-t_start:.0f}s]")
    kap[name] = kappa
n_mid, _, evm, _ = singlet(GU, T - 0.25)
report(n_mid == 0, f"U x U: no singlet at T - 1/4 (smallest eigenvalue {evm[0]:.0e})")

# compare the V x V singlet with the residue covector of R at T - 1
_, sv, Vh = np.linalg.svd(residue(T - 1))
kv = kap['V'].ravel()
ov = abs(np.vdot(Vh[0], kv))/(np.linalg.norm(Vh[0])*np.linalg.norm(kv))
report(abs(ov - 1) < 1e-6, f"V x V singlet covector = residue covector of R at T - 1 (overlap {ov:.8f})")


def zeta(name, v):
    """the B_name covector applied to v in V^n (n = 2 for V, 4 for U and Y)"""
    if name == 'V':
        return np.sum(kap['V']*v.reshape(n, n))
    eta = etaU if name == 'U' else etaY
    C = eta @ v.reshape(N2, N2) @ eta.T
    return np.sum(kap[name]*C)


def constituents(name):
    """imaginary rapidity offsets of the V constituents of B_name at rest, in in-state order"""
    b = bar[name]
    if name == 'V':
        return [1j*b/2, -1j*b/2]
    if name in ('U', 'Y'):
        u = uU if name == 'U' else uY
        return [1j*(s1*b/2 + s2*u/2) for s1 in (1, -1) for s2 in (1, -1)]
    # Z: two U's at +-bar/2, each U = two Z-constituent U's at +- uZ/2, each U = two V's at +- uU/2
    return [1j*(s1*b/2 + s2*uZ/2 + s3*uU/2) for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1)]


def apply2(Mat, psi, pos):
    psi = np.moveaxis(psi, [pos, pos + 1], [0, 1])
    sh = psi.shape
    psi = (Mat @ psi.reshape(N2, -1)).reshape(sh)
    return np.moveaxis(psi, [0, 1], [pos, pos + 1])


rng = np.random.default_rng(11)
w_in = {nm: rng.normal(size=n**k) + 1j*rng.normal(size=n**k) for nm, k in (('V', 2), ('U', 4), ('Y', 4))}
spec = 5
_scal = {}


def scal(name, Th, check=False):
    """S_{B_name(Th), V(0)}: scalar; brute force on V^(k+1)"""
    key = (name, complex(np.round(Th, 13)))
    if key in _scal and not check:
        return _scal[key]
    offs = constituents(name)
    k = len(offs)
    psi = np.kron(w_in[name], np.eye(n)[spec]).reshape((n,)*(k + 1))
    for p in range(k - 1, -1, -1):           # the spectator passes constituent p
        psi = apply2(S(Th + offs[p]), psi, p)
    out = np.array([zeta(name, psi[a]) for a in range(n)])
    lam = out[spec]/zeta(name, w_in[name])
    _scal[key] = lam
    if check:
        return lam, np.linalg.norm(np.delete(out, spec))/abs(out[spec])
    return lam


# ---------------------------------------------------------------- CDS f_4^(1), expanded form
def blk(x, H, th_):
    return np.sinh(th_/2 + 1j*np.pi*x/(2*H))/np.sinh(th_/2 - 1j*np.pi*x/(2*H))


def curly(x, H, B, th_):
    return blk(x - 1, H, th_)*blk(x + 1, H, th_)/(blk(x - 1 + B, H, th_)*blk(x + 1 - B, H, th_))


def sq(x, H, B, th_):
    return curly(x, H, B, th_)*curly(H - x, H, B, th_)


CDS = {(1, 1): lambda H: [1, H/3 + 1],
       (1, 2): lambda H: [H/6 + 2, H/2 + 2],
       (1, 3): lambda H: [2, H/3, H/3 + 2],
       (1, 4): lambda H: [3, H/3 - 1, H/3 + 1, H/3 + 3],
       (2, 2): lambda H: [1, H/3 - 3, H/3 + 1, H/3 + 3],
       (2, 3): lambda H: [H/6 + 1, H/6 + 3, H/2 + 1, H/2 + 3],
       (2, 4): lambda H: [H/6, H/6 + 2, H/6 + 4, H/2, H/2 + 2, H/2 + 4],
       (3, 3): lambda H: [1, 3, H/3 - 1, H/3 + 1, H/3 + 1, H/3 + 3],
       (3, 4): lambda H: [2, 4, H/3 - 2, H/3, H/3, H/3 + 2, H/3 + 2, H/3 + 4],
       (4, 4): lambda H: [1, 3, 5, H/3 - 3, H/3 - 1, H/3 - 1, H/3 + 1, H/3 + 1, H/3 + 1, H/3 + 3, H/3 + 3, H/3 + 5]}


def cds(a, b, H, th_):
    return np.prod([sq(x, H, (H - 12)/3, th_) for x in CDS[(min(a, b), max(a, b))](H)])


Hb = 2*T/(w + 0.5)
label = {'U': 1, 'V': 2, 'Z': 3, 'Y': 4}

# scalar times identity
for nm in ('V', 'U', 'Y'):
    lam, off = scal(nm, 0.21 + 0.13j, check=True)
    report(off < 1e-8, f"S(B_{nm}, 27) is a scalar times the identity (off-diagonal {off:.0e})  [{time.time()-t_start:.0f}s]")


def SBB(i, j, Th):
    return np.prod([scal(i, Th - dlt) for dlt in constituents(j)])


pts = [0.37 + 0.21j, 0.05 + 0.6j, -0.2 + 1.9j, 0.15 - 0.7j, 0.3 + 2.8j, -0.1 + 0.15j][:NPTS]
for i in ('U', 'V', 'Y'):
    for j in ('U', 'V', 'Y', 'Z'):
        a, b = label[i], label[j]
        dev, alt = [], []
        for Th in pts:
            s = SBB(i, j, Th)
            dev.append(abs(s/cds(a, b, Hb, Th) - 1))
            alt.append(min(abs(s/cds(c1, c2, Hb, Th) - 1) for (c1, c2) in CDS if (c1, c2) != (min(a, b), max(a, b))))
        report(max(dev) < 1e-7 and min(alt) > 1e-2,
               f"S(B_{i}, B_{j}) = CDS S_{a}{b} at H_b: max deviation {max(dev):.1e} at {len(pts)} rapidities; "
               f"closest other CDS amplitude {min(alt):.2f}  [{time.time()-t_start:.0f}s]")
for i, j in (('U', 'V'), ('U', 'Y'), ('V', 'Y')):
    dv = max(abs(SBB(i, j, Th)/SBB(j, i, Th) - 1) for Th in pts)
    report(dv < 1e-8, f"bootstrap symmetry S(B_{i}, B_{j}) = S(B_{j}, B_{i}) to {dv:.1e}")

# masses: m(B_X) = 2 M_X cos(bar_X/2), soliton masses from the fusion angles
M = {'V': 1.0, 'U': 2*np.cos(uU/2), 'Y': 2*np.cos(uY/2)}
M['Z'] = 2*M['U']*np.cos(uZ/2)
m = {k: 2*M[k]*np.cos(bar[k]/2) for k in M}
Hp = 1/(1/6 - 1/Hb)
cm = {1: np.sin(np.pi/Hb)*np.sin(2*np.pi/Hp), 2: np.sin(3*np.pi/Hb)*np.sin(np.pi/Hp),
      3: np.sin(2*np.pi/Hb)*np.sin(2*np.pi/Hp), 4: np.sin(3*np.pi/Hb)*np.sin(2*np.pi/Hp)}
dm = max(abs(m[k]/m['V'] - cm[label[k]]/cm[2]) for k in m)
report(dm < 1e-12, f"breather masses of 79, 27, 3732, 378 = CDS m_1, m_2, m_3, m_4 at (H_b, H') to {dm:.0e}")
print(f"done [{time.time()-t_start:.0f}s]")
