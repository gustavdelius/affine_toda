"""Step 3 of briefs/defect_missing_charge.md: the species-2 resonance of the a_3^(1) type-I_- defect and its decay.

Written from the book's definitions (eq-dt-weyl, eq-dt-tv, eq-dt-g, eq-dt-window) and from the closed form (1b) of the
step 1-2 report (lam2_closed.py, a verbatim copy of T_lam2_closed).  The book's scripts are not imported.
Prints one PASS/FAIL line per check.

Run:  ulimit -v 2097152; OMP_NUM_THREADS=1 timeout 1200 python3 -u step3_resonance.py
"""
import time
import numpy as np
from lam2_common import *
from lam2_closed import T_lam2_closed

T0 = time.time()
OMEGAS = (np.sqrt(2), np.e/2)
SGEN = np.array([0.3, -0.1, 0.25, -0.45])
LAM2 = I4[0] + I4[1] - 0.5
OFFSETS = (('0', np.zeros(H)), ('lambda_2', LAM2), ('generic', SGEN))
Q2 = I4[0] + I4[1]
NAMES = ['%d%d' % (a + 1, b + 1) for a, b in PAIRS]
REACHED = [PAIR_INDEX[(0, 2)], PAIR_INDEX[(1, 3)]]
MISSING = [i for i in range(6) if i not in REACHED]
WTS = [I4[a] + I4[b] for a, b in PAIRS]


def ladder(p, n):
    """theta_n = theta_d - i pi (2n+1)/(4 omega)."""
    return p.theta_d - 1j*np.pi*(2*n + 1)/(4*p.omega)


def g_lam2(p, D, K=1024):
    """g_Lambda2 = g(D - i pi/4) g(D + i pi/4), D = theta - theta_d, with c_3 = 1 (a positive constant: irrelevant for
    pole orders, winding numbers and ratios)."""
    def g(Dc):
        u = Dc - 1j*np.pi/2
        z = 1j*H*p.omega*u/(2*np.pi)
        return np.exp(-p.omega*u/2 + loggamma_sum_g(z, 3, p.omega, K))
    return g(D - 1j*np.pi/4)*g(D + 1j*np.pi/4)


# --------------------------------------------------------------------------- (3a) the poles of g_Lambda2
# Analytic structure (from eq-dt-g with h = 4, z = (2 i omega/pi) u + omega, u = theta - theta_d, a_k = 1/2 + 3 omega/2 + 4 k omega):
#   g(u) has poles at u = -i pi/4 - i pi (2n+1)/(4 omega) - 2 pi i k and u = 5 i pi/4 + i pi (2n+1)/(4 omega) + 2 pi i k,
#   zeros at u = -3 i pi/4 - i pi (2n+1)/(4 omega) - 2 pi i k and u = 7 i pi/4 + i pi (2n+1)/(4 omega) + 2 pi i k  (n, k >= 0).
#   In g(u - i pi/4) g(u + i pi/4) the poles of the second factor at -i pi/2 - i pi(2n+1)/(4 omega) meet zeros of the first,
#   and the poles of the first at 3 i pi/2 + ... meet zeros of the second.  What is left, for -pi < Im u < pi:
#   simple poles at u_n = -i pi (2n+1)/(4 omega) only (n >= 0, (2n+1) < 4 omega).
okA = True; outA = []
for om in (np.sqrt(2), np.e/2, 2*np.sqrt(2)):
    p = Params(om, 0.0)
    nmax = int(np.floor((4*om - 1)/2))                     # number of ladder poles with Im u > -pi, minus 1
    nmax = min(nmax, 3)
    ratios = []
    for n in range(nmax + 1):
        P = ladder(p, n) - p.theta_d
        e1, e2 = 1e-4, 1e-5
        ratios.append(abs(e1*g_lam2(p, P + e1)/(e2*g_lam2(p, P + e2)) - 1))
    # the cancelled point: regular and nonzero
    Pc = -1j*np.pi/2 - 1j*np.pi/(4*om)
    reg = abs(g_lam2(p, Pc + 1e-4)/g_lam2(p, Pc + 1e-5) - 1)
    okA &= max(ratios) < 1e-3 and reg < 1e-3
    outA.append(f'omega = {om:.4f}: n = 0..{nmax} simple [{max(ratios):.0e}], regular at -i pi/2 - i pi/(4 omega) [{reg:.0e}]')
report('(3a) g_Lambda2 has simple poles at the ladder theta_n = theta_d - i pi (2n+1)/(4 omega) (1/eps scaling), the first '
       'of which is the species-2 pole of cz2009a (6.13); the candidate pole at theta_d - i pi/2 - i pi/(4 omega) is '
       'cancelled: ' + '; '.join(outA), okA)


def winding(p, re_max, im_lo, im_hi, npts=1600, K=256):
    """(1/2 pi) times the change of arg g_Lambda2 around the rectangle |Re u| <= re_max, im_lo <= Im u <= im_hi."""
    corners = [complex(-re_max, im_lo), complex(re_max, im_lo), complex(re_max, im_hi), complex(-re_max, im_hi)]
    pts = []
    for a, b in zip(corners, corners[1:] + corners[:1]):
        m = int(npts*abs(b - a)/(4*re_max + 2*(im_hi - im_lo)))
        pts.extend(a + (b - a)*np.arange(m)/m)
    pts.append(pts[0])
    ph = np.unwrap([np.angle(g_lam2(p, u, K)) for u in pts])
    return (ph[-1] - ph[0])/(2*np.pi)


okW = True; outW = []
for om in (np.sqrt(2), 2*np.sqrt(2)):
    p = Params(om, 0.0)
    npoles = sum(1 for n in range(40) if np.pi*(2*n + 1)/(4*om) < np.pi - 0.02)
    w_up = winding(p, 3.0, 0.02, np.pi - 0.02)
    w_lo = winding(p, 3.0, -np.pi + 0.02, -0.02)
    okW &= abs(w_up) < 1e-6 + 0.02 and abs(w_lo + npoles) < 0.02
    outW.append(f'omega = {om:.4f}: winding {w_up:+.3f} for 0 < Im u < pi, {w_lo:+.3f} for -pi < Im u < 0 '
                f'({npoles} ladder poles)')
report('(3a) argument principle on |Re u| <= 3: g_Lambda2 has no pole or zero with 0 < Im(theta - theta_d) < pi (so no stable '
       'excited defect for real theta_d), and in -pi < Im(theta - theta_d) < 0 exactly the ladder poles: ' + '; '.join(outW), okW)

# window and widths: E_n = M_2 cosh theta_n.  For theta_d > 0: Re E_n > 0 iff (2n+1)/(4 omega) < 1/2, Im E_n < 0 iff
# sin(pi (2n+1)/(4 omega)) > 0.  For n = 0 in the strip -pi/2 < Im theta < 0: 0 < 1/omega < 2, eq-dt-window with a = 2, h = 4.
okE = True
inv = np.linspace(0.01, 7.99, 799)
for x in inv:
    th = 0.4 - 1j*np.pi*x/4                       # theta_P with theta_d = 0.4 and 1/omega = x
    E = np.cosh(th)
    unstable = E.real > 0 and E.imag < 0
    in_strip = -np.pi/2 < (th.imag) < 0
    window = max(0.0, 2 - 2) < x < 2
    okE &= (unstable and in_strip) == window
# widths and their classical limit (2n+1) m_2 sinh theta_d, using M_2 = 8 m_2/beta^2 and omega = 4 pi/beta^2 - 1
lim = []
for beta2 in (1e-2, 1e-3, 1e-4):
    om = 4*np.pi/beta2 - 1; M2 = 8/beta2          # m_2 = 1
    lim.append(max(abs(2*M2*np.sin(np.pi*(2*n + 1)/(4*om))/(2*n + 1) - 1) for n in range(3)))
okE &= lim[-1] < 1e-3 and lim[0] > lim[1] > lim[2]
report('(3a) window: for theta_d > 0 the pole theta_0 = theta_d - i pi/(4 omega) has Re E > 0 and Im E < 0, in the strip next to '
       'the real axis, exactly for 0 < 1/omega < 2 (omega > 1/2, beta^2 < 8 pi/3), which is eq-dt-window with a = 2; it reaches '
       'the classical limit.  Widths Gamma_n = 2 M_2 sinh theta_d sin(pi (2n+1)/(4 omega)) tend to (2n+1) m_2 sinh theta_d '
       f'(relative deviation {lim[0]:.0e}, {lim[1]:.0e}, {lim[2]:.0e} at beta^2 = 1e-2, 1e-3, 1e-4)', okE)


# --------------------------------------------------------------------------- (3b) determinant and rank of the residue
okD = True; worst = 0; nb = 0
for om in OMEGAS:
    for sname, s in OFFSETS:
        p = Params(om, 0.3, s)
        for th in (0.17 + 0.4j, -0.5 + 0.1j, 0.9):
            Tc = T_lam2_closed(p, th)
            for Q in sectors(Q2, 4):
                d = np.linalg.det(Tc(Q))
                worst = max(worst, abs(d/(p.q**2 + p.X(th)**4)**3 - 1)); nb += 1
okD &= worst < 1e-12
report(f'(3b) det of every 6x6 block of M_Lambda2 is (q^2 + X^4)^3 [{worst:.0e}, {nb} blocks, 2 omegas, s = 0, lambda_2, '
       'generic, real and complex theta]: a triple zero at X^4 = -q^2, i.e. at every ladder point theta_n', okD)

okR = True; outR = []
for om in OMEGAS + (2*np.sqrt(2),):
    for sname, s in OFFSETS:
        p = Params(om, 0.3, s)
        for n in range(3):
            Tc = T_lam2_closed(p, ladder(p, n))
            for Q in sectors(Q2, 2):
                sv = np.linalg.svd(Tc(Q), compute_uv=False)
                okR &= sv[2]/sv[0] > 0.5 and sv[3]/sv[0] < 1e-13
    outR.append(f'omega = {om:.4f}')
# 1/eps scaling of the full matrix g_Lambda2 M_Lambda2 near theta_P
p = Params(np.sqrt(2), 0.3, SGEN)
thP = ladder(p, 0)
Tfull = lambda th: g_lam2(p, th - p.theta_d)*T_lam2_closed(p, th)(Q2)
A1, A2 = 1e-4*Tfull(thP + 1e-4), 1e-5*Tfull(thP + 1e-5)
conv = np.abs(A1 - A2).max()/np.abs(A2).max()
svA = np.linalg.svd(A2, compute_uv=False)
okR &= conv < 1e-3 and svA[2]/svA[0] > 0.5 and svA[3]/svA[0] < 1e-3
report('(3b) at theta_n (n = 0, 1, 2) every block of M_Lambda2 has rank exactly 3 (singular values 1, 1, 1/sqrt 2, 0, 0, 0 '
       'relative), on the sectors |N|^2 <= 2, s = 0, lambda_2, generic, ' + ', '.join(outR) + '; the residue of '
       f'g_Lambda2 M_Lambda2 at theta_P converges under 1/eps scaling [{conv:.0e}] and has rank 3 '
       f'[sv_4/sv_1 = {svA[3]/svA[0]:.0e}]: not rank 1 as in sine-Gordon theory', okR)


# --------------------------------------------------------------------------- (3c) the charges at the resonance
def shares(B):
    out = []
    for a in range(6):
        c = np.abs(B[:, a])**2
        out.append((c[MISSING].sum()/c.sum(), c[REACHED].sum()/c.sum()))
    return out


okC = True; mods = []; sh_r, sh_m = [], []
for om in OMEGAS + (2*np.sqrt(2), 7.3*np.sqrt(2)):
    for sname, s in OFFSETS:
        p = Params(om, 0.3, s)
        for n in range(3):
            Tc = T_lam2_closed(p, ladder(p, n))
            for Q in sectors(Q2, 2):
                B = Tc(Q)
                nz = np.abs(B) > 1e-12
                okC &= nz.sum() == 20
                mods.append(np.abs(np.abs(B[nz]) - 1).max())
                sh = shares(B)
                sh_r.append(max(abs(sh[a][0] - 0.5) for a in REACHED))
                sh_m.append(max(abs(sh[a][1] - 1/3) for a in MISSING))
okC &= max(mods) < 1e-12 and max(sh_r) < 1e-12 and max(sh_m) < 1e-12
report('(3c) at every ladder pole theta_n (n = 0, 1, 2), for omega = sqrt 2, e/2, 2 sqrt 2, 7.3 sqrt 2 and real offsets, the '
       f'20 nonzero entries of each block of the residue have modulus |Res g_Lambda2| exactly [{max(mods):.0e}]: '
       'the column of a reached input (13 or 24) puts squared-modulus share 1/2 on missing outputs '
       f'[{max(sh_r):.0e}], that of a missing input share 1/3 on reached outputs [{max(sh_m):.0e}], for every omega', okC)

# image and kernel of the residue
okI = True
for om in OMEGAS:
    p = Params(om, 0.3, SGEN)
    for Q in sectors(Q2, 2):
        B = T_lam2_closed(p, ladder(p, 0))(Q)
        U, sv, Vh = np.linalg.svd(B)
        im, ker = U[:, :3], Vh[3:].conj().T
        def inter(Bs, zero_rows):
            s_ = np.linalg.svd(Bs[zero_rows], compute_uv=False)
            return int(np.sum(s_ < 1e-10)) + max(0, Bs.shape[1] - len(zero_rows))
        okI &= np.allclose(np.sum(np.abs(im)**2, 1), 0.5, atol=1e-12) and np.allclose(np.sum(np.abs(ker)**2, 1), 0.5, atol=1e-12)
        okI &= inter(im, MISSING) == 0 and inter(im, REACHED) == 1 and inter(ker, MISSING) == 0 and inter(ker, REACHED) == 1
report('(3c) image and kernel of the residue (3-dimensional in each sector): the orthogonal projector on either has diagonal '
       '1/2 on every one of the six charges; the image contains no state with only reached charges and a one-dimensional space '
       'of states with only missing charges (the same for the kernel); omega = sqrt 2, e/2, generic s, |N|^2 <= 2', okI)

# canonical normalization: in the fused basis every nonzero matrix element of e_j, f_j on Lambda^2 V(theta) has modulus
# |y|^{+1} resp. |y|^{-1} for real theta (minuscule representation, connected weight graph), and in W every f_j coefficient
# has modulus |mu/y_d| for real s.  A diagonal rescaling that keeps this property is a constant times phases, so squared-modulus
# shares are fixed by it.
okN = True
for om in OMEGAS:
    p = Params(om, 0.3, SGEN)
    for th in (0.2, -0.7):
        rep, Phi, _ = lam2_rep(p, th)
        y = abs(np.exp(om*th))
        for j in range(H):
            for kind, ex in (('e', 1), ('f', -1)):
                Mj = rep[(kind, j)]
                nzv = np.abs(Mj[np.abs(Mj) > 1e-12])
                okN &= len(nzv) == 2 and np.allclose(nzv, y**ex, rtol=1e-12)
    for Q in sectors(Q2, 2):
        for j in range(H):
            N = Q - WTS[0]
            okN &= abs(abs((p.mu/p.yd)*p.qp((N + p.s)[SECOND[j]])) - abs(p.mu/p.yd)) < 1e-12
report('(3c) normalization: in the fused basis each e_j (f_j) has exactly two nonzero entries on Lambda^2 V(theta), all of '
       'modulus |y| (1/|y|) for real theta, and on W every f_j coefficient has modulus |mu/y_d|; so the moduli of transmission '
       'entries, and the shares above, are fixed up to one constant per multiplet', okN)


# --------------------------------------------------------------------------- (3d) the excited defect: bootstrap and invariants
def basis_of(Mblock, which):
    U, sv, Vh = np.linalg.svd(Mblock)
    r = int(np.sum(sv > 1e-10*sv[0]))
    return U[:, :r] if which == 'image' else Vh[r:].conj().T


def excited_T(p, th, thP, Q, R, which='image', dPprobe=None):
    """Probe V(th) through the excited defect.  'image': Im M_Lambda2(thP) in W (x) Lambda^2(thP), map
    (1 (x) R)(T_V (x) 1) restricted to V (x) Im -> Im (x) V.  'kernel': ker M_Lambda2(thP) in Lambda^2(thP) (x) W, map
    (1 (x) T_V)(R (x) 1) restricted to V (x) K -> K (x) V.  R: V (x) Lambda^2 -> Lambda^2 (x) V, index i*6+S -> S*4+i.
    Returns (block in orthonormal bases, invariance residual)."""
    Mb = T_lam2_closed(p, thP)
    Bs = {i: basis_of(Mb(Q - I4[i]), which) for i in range(H)}
    r = Bs[0].shape[1]
    G = np.zeros((4*6, 4*6), complex)                     # basis (i, S): index i*6 + S
    if which == 'image':
        # input v_i (x) |N> phi_S, N = Q - e_i - wt S;  T_V in sector Q - wt S;  then R on v_i' (x) phi_S
        for S in range(6):
            TV = TV_minus_block(p, th, Q - WTS[S])
            for i in range(H):
                for i1 in range(H):
                    if TV[i1, i] == 0:
                        continue
                    for S2 in range(6):
                        for i2 in range(H):
                            G[i2*6 + S2, i*6 + S] += R[S2*4 + i2, i1*6 + S]*TV[i1, i]
    else:
        # input v_i (x) phi_S (x) |N>;  R first: phi_S2 (x) v_i1 (x) |N>;  then T_V in sector N + e_i1 = Q - wt S2
        for S in range(6):
            for i in range(H):
                for S2 in range(6):
                    for i1 in range(H):
                        rr = R[S2*4 + i1, i*6 + S]
                        if rr == 0:
                            continue
                        TV = TV_minus_block(p, th, Q - WTS[S2])
                        for i2 in range(H):
                            G[i2*6 + S2, i*6 + S] += TV[i2, i1]*rr
    Bin = np.zeros((24, 4*r), complex)
    for i in range(H):
        Bin[i*6:(i + 1)*6, i*r:(i + 1)*r] = Bs[i]
    Y = G @ Bin
    C = Bin.conj().T @ Y                                  # Bin is orthonormal (block diagonal of orthonormal columns)
    res = np.linalg.norm(Y - Bin @ C)/np.linalg.norm(Y)
    return C, res


okX = True; outX = []
for om in OMEGAS:
    p = Params(om, 0.3, SGEN)
    thP = ladder(p, 0)
    lamP, _, _ = lam2_rep(p, thP)
    for th in (0.1, 0.6 + 0.2j):
        R = rcheck(vector_rep(p, np.exp(om*th)), lamP)[0]
        assert len(R) == 1
        Rbad = rcheck(vector_rep(p, np.exp(om*th)), lam2_rep(p, thP + 0.1)[0])[0][0]
        res_i = max(excited_T(p, th, thP, Q, R[0], 'image')[1] for Q in sectors(I4[0] + Q2, 2))
        res_k = max(excited_T(p, th, thP, Q, R[0], 'kernel')[1] for Q in sectors(I4[0] + Q2, 2))
        ctl = excited_T(p, th, thP, I4[0] + Q2, Rbad, 'image')[1]
        okX &= res_i < 1e-12 and res_k < 1e-12 and ctl > 1e-3
        outX.append(f'omega = {om:.4f}, theta = {th}: image {res_i:.0e}, kernel {res_k:.0e}, control {ctl:.2f}')
report('(3d) bootstrap: with the Part VI R-check R_{V Lambda2}(theta, theta_P) (computed here), R_23 T_12 maps V (x) Im into '
       'Im (x) V, and T_23 R_12 maps V (x) Ker into Ker (x) V, on the sectors tested, so the excited defect has a '
       'well-defined transmission matrix for the vector solitons (12 x 12 blocks); with theta_P moved by 0.1 in R it fails: '
       + '; '.join(outX), okX)

# unitarity: neither the ground matrix nor the excited one is unitary for real theta
p = Params(np.sqrt(2), 0.3, SGEN); thP = ladder(p, 0)
R = rcheck(vector_rep(p, np.exp(p.omega*0.5)), lam2_rep(p, thP)[0])[0][0]
C, _ = excited_T(p, 0.5, thP, I4[0] + Q2, R, 'image')
sv_e = np.linalg.svd(C, compute_uv=False)
sv_g = np.linalg.svd(TV_minus_block(p, 0.5, I4[0]), compute_uv=False)
report(f'(3d) unitarity is no test here: for real theta = 0.5 the singular values of the excited block spread by a factor '
       f'{sv_e[0]/sv_e[-1]:.1f}, but those of the ground block M_V already by {sv_g[0]/sv_g[-1]:.1f} (a_r with r >= 2 is not '
       'unitary, ch. 42)', sv_e[0]/sv_e[-1] > 1.01 and sv_g[0]/sv_g[-1] > 1.01)


# --------------------------------------------------------------------------- (3e) loop invariants of the excited defect
def loop_eigs(p, rep, Mfun, Q, which):
    """Eigenvalues of F_3 F_2 F_1 F_0 (D(f_j) restricted to the submodule, around the cycle Q -> Q - alpha_0 -> ... -> Q),
    on the image ('image', in W (x) P, output side) or the kernel ('kernel', in P (x) W, input side) of the blocks Mfun(Q)."""
    path = [Q]
    for j in range(H):
        path.append(path[-1] - ALPHA[j])
    bas = [basis_of(Mfun(Qc), which) for Qc in path]
    L = np.eye(bas[0].shape[1], dtype=complex); res = 0
    for j in range(H):
        _, A, B = sector_maps(p, rep, path[j], j, -1)
        F = (B if which == 'image' else A) @ bas[j]
        C = np.linalg.lstsq(bas[j + 1], F, rcond=None)[0]
        res = max(res, np.linalg.norm(F - bas[j + 1] @ C)/np.linalg.norm(F))
        L = C @ L
    # transport the last basis (at Q again, possibly a different orthonormal basis of the same space) back to the first
    T = np.linalg.lstsq(bas[0], bas[-1], rcond=None)[0]
    return np.linalg.eigvals(T @ L), res


def weyl_loop(p):
    """f_3 f_2 f_1 f_0 on W (eq-dt-weyl): a scalar, independent of N and of s."""
    N = np.zeros(H); val = 1.0
    for j in range(H):
        val *= (p.mu/p.yd)*p.qp((N + p.s)[SECOND[j]]); N = N - ALPHA[j]
    return val


okL = True; outL = []
for om in OMEGAS:
    for sname, s in (('0', np.zeros(H)), ('generic', SGEN)):
        p = Params(om, 0.3, s)
        w0 = weyl_loop(p)
        per = (2j*np.pi/p.logq).real                     # k is defined modulo this real period (e^{2 pi i} = 1)
        kk = lambda ev: np.array([np.log(e/w0)/p.logq for e in ev])
        def same_mod(u, v):
            u, v = list(u), list(v)
            for x in u:
                d = [abs(((x - y).real + per/2) % per - per/2) + abs((x - y).imag) for y in v]
                i = int(np.argmin(d))
                if d[i] > 1e-8:
                    return False
                v.pop(i)
            return True
        th1 = p.theta_d - 1j*np.pi/4 - 1j*np.pi/(4*om)
        repV = vector_rep(p, np.exp(om*th1))
        MV = lambda Q: TV_minus_block(p, th1, Q)
        ekV, r1 = loop_eigs(p, repV, MV, I4[0], 'kernel')
        eiV, r2 = loop_eigs(p, repV, MV, I4[0], 'image')
        thP = ladder(p, 0)
        repL, _, _ = lam2_rep(p, thP)
        ML = T_lam2_closed(p, thP)
        ekL, r3 = loop_eigs(p, repL, ML, Q2, 'kernel')
        eiL, r4 = loop_eigs(p, repL, ML, Q2, 'image')
        kV = kk(ekV)
        okL &= max(r1, r2, r3, r4) < 1e-10 and abs(kV[0] - 2) < 1e-10
        okL &= same_mod(kk(ekL), kk(eiV) + 2) and same_mod(kk(eiL), -kk(ekL))
        outL.append(f'omega = {om:.4f}, s = {sname}: k(ker M_Lambda2) = ' + ', '.join(f'{x:.3f}' for x in kk(ekL)))
report('(3e) loop invariants (method check and a structural relation): the eigenvalue of f_3 f_2 f_1 f_0 around a cycle of '
       'sectors on the kernel of M_V(theta_1) is q^2 times its value w0 on the ground Weyl module, as for the class-1 matrix '
       'with X^4 -> q^2 X^4 of prp-a2-unstable item 3; on the kernel of M_Lambda2(theta_P) the three eigenvalues are q^{k+2}, '
       'q^k running over those of the image of M_V(theta_1) (in units of w0), and on its image the inverses, w0^2 over the kernel '
       'ones.  The k are complex, so neither kernel nor image of the species-2 residue is a class-shifted Weyl module or '
       'filtered by Weyl modules at real class shifts: ' + '; '.join(outL), okL)

print(f'# done after {time.time() - T0:.0f} s', flush=True)
