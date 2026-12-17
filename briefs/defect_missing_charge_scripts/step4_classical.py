"""Step 4 of briefs/defect_missing_charge.md: the classical side, a_3^(1), with complex-conjugate defect pairs.

Written from the book's definitions (ch. 39-40, ch. 10) through classical_common.py; m = beta = 1, so M_a = 8 m_a,
m_a = 2 sin(pi a/4), and the defect energy scale is Mhat = 8 (checked below).  Species-2 solitons carry the weights of
Lambda^2; the reached ones are 13 and 24 (1-based labels e_1..e_4), the missing ones 12, 23, 34, 14.

(4a) What a class-2 defect can emit.  (4b) The type-I_- / type-I_+ pair at complex-conjugate parameters with c = 2:
realizations, energies, jumps, field configuration.  (4c) Unfreezing the pair: Baecklund transformations from the vacuum,
the Bianchi superposition, the split species-2 configuration, its charges and its period action.  (4d) The exponents.
"""
import numpy as np
from classical_common import *

rng = np.random.default_rng(7)
PI = np.pi
m1, m2 = mass(1), mass(2)
results = []


def report(name, ok, detail=''):
    results.append(ok)
    print(('PASS' if ok else 'FAIL') + ': ' + name + ('   [' + detail + ']' if detail else ''))


# ---------------------------------------------------------------- vectorized helpers
def tau_vec(terms, X, T):
    tau = np.zeros((H,) + np.shape(X), complex); tx = np.zeros_like(tau); tt = np.zeros_like(tau)
    for c, k, exps in terms:
        ex = sum(m*(X*np.cosh(th) - T*np.sinh(th)) for m, th in exps) if exps else 0*X
        kx = sum(m*np.cosh(th) for m, th in exps) if exps else 0.0
        kt = sum(-m*np.sinh(th) for m, th in exps) if exps else 0.0
        val = c*np.exp(ex)
        for j in range(H):
            w = W4**(j*k)*val
            tau[j] += w; tx[j] += w*kx; tt[j] += w*kt
    return tau, tx, tt


def dfields(terms, X, T):
    """phi_x, phi_t (beta = 1, phi = i sum_j alpha_j ln tau_j) and the energy density 1/2 phi_t^2 + 1/2 phi_x^2 + V,
    V = -sum_j (e^{i alpha_j.phi} - 1), e^{i alpha_j.phi} = tau_{j-1} tau_{j+1}/tau_j^2."""
    tau, tx, tt = tau_vec(terms, X, T)
    A = np.array(ALPHA)
    phx = 1j*np.einsum('jk,j...->k...', A, tx/tau)
    pht = 1j*np.einsum('jk,j...->k...', A, tt/tau)
    e = np.array([tau[(j - 1) % H]*tau[(j + 1) % H]/tau[j]**2 for j in range(H)])
    eps = 0.5*np.sum(phx*phx, 0) + 0.5*np.sum(pht*pht, 0) - np.sum(e - 1, 0)
    return phx, pht, eps, tau


def energy(terms, t, L=40.0, n=160001):
    x = np.linspace(-L, L, n)
    return np.trapezoid(dfields(terms, x, 0*x + t)[2], x)


def charge_vec(terms, t, L=25.0, n=40001):
    """charge by continuation of arg tau_j along real x, and min_x min_j |tau_j|/max_j |tau_j|."""
    x = np.linspace(-L, L, n)
    tau = tau_vec(terms, x, 0*x + t)[0]
    d = np.array([np.unwrap(np.angle(tau[j]))[-1] - np.unwrap(np.angle(tau[j]))[0] for j in range(H)])
    ch = -sum(ALPHA[j]*d[j] for j in range(H))/(2*PI)
    reg = (np.abs(tau).min(0)/np.abs(tau).max(0)).min()
    return ch - ch.mean(), reg


def wname(ch):
    """name of a class-2 weight: the integer vector ch + 1/2 (Lambda^2 weights are 0/1 vectors with two 1s)."""
    v = ch + 0.5
    r = np.rint(v)
    if np.abs(v - r).max() > 1e-3:
        return '?'
    r = r.astype(int)
    if sorted(r) == [0, 0, 1, 1]:
        return ''.join(str(i + 1) for i in range(H) if r[i] == 1)
    return 'w' + ''.join('%+d' % k for k in r)


REACHED = {'13', '24'}
MISSING = {'12', '23', '34', '14'}


def Bd_static(lam, theta_d, kind='-'):
    """Own evaluation of the defect potential B_d = (m/b^2) sum_j [sigma (f_j - 1) + sigma^-1 (g_j - 1)] at phi = 0,
    psi = 2 pi lam (sigma -> 1/sigma for type I_+)."""
    b = 1j
    sigma = np.exp(-theta_d)
    if kind == '+':
        sigma = 1/sigma
    cj = 2j*PI*np.asarray(lam, float)
    f = np.array([np.exp(ALPHA[j] @ D @ cj/2) for j in range(H)])     # b alpha_j.(D^T 0 + D psi)/2
    g = np.array([np.exp(-ALPHA[j] @ D @ cj/2) for j in range(H)])    # b alpha_j.D (0 - psi)/2
    return (1/b**2)*np.sum(sigma*(f - 1) + (g - 1)/sigma)


LAM1 = [I4[a] - 0.25*ONE for a in range(H)]       # weights of the vector representation (class 1)

# ================================================================ (4a) classes, normalization, emission
print('--- (4a) classes, normalization, what a class-2 defect emits')
cls2 = [jump_class(w) for w in LAM2_WEIGHTS.values()]
cls1 = [jump_class(w) for w in LAM1]
DDt = D + D.T
inv = max(abs(np.exp(1j*PI*(ALPHA[j] @ DDt @ w)) - 1) for j in range(H) for w in list(LAM2_WEIGHTS.values()) + LAM1)
report('all six Lambda^2 weights have class 2, the four vector weights class 1; common weight shifts of phi and psi '
       'are invisible (exp(i pi alpha_j.(D+D^T).lambda) = 1)', set(cls2) == {2} and set(cls1) == {1} and inv < 1e-12,
       'classes %s %s, dev %.1e' % (cls2, cls1, inv))

E_sol = [energy(soliton(2, 0.0, xi), 0.0) for xi in (1j*PI/2, 0.3 + 1j*PI/3)]
E_mov = energy(soliton(2, 0.4, 1j*PI/2), 0.3)
M2 = 16.0
ok = max(abs(E - M2) for E in E_sol) < 1e-8 and abs(E_mov - M2*np.cosh(0.4)) < 1e-8
report('static species-2 soliton energy from the bulk energy density = 16 = M_2 (moving: M_2 cosh theta)', ok,
       'E = %s, moving %.10f vs %.10f' % (np.round(np.real(E_sol), 10), E_mov.real, M2*np.cosh(0.4)))

dev = 0
for kind, sgn in (('-', 1), ('+', -1)):
    for p in range(4):
        for thd in (0.37, -0.5 + 0.3j):
            own = Bd_static(LAM1[0]*0 + (I4[:p].sum(0) - p/4*ONE if p else 0*ONE), thd, kind)
            book = 8*(np.cosh(thd) - np.cosh(thd + sgn*2j*PI*p/H))
            dev = max(dev, abs(own - book))
report('own B_d at a class-p jump equals eq-ds-class-energy with Mhat = 8 = M_2/2, p = 0..3, both types, complex theta_d',
       dev < 1e-12, 'max dev %.1e' % dev)

# BT from the vacuum at real theta_d: the family that a class-2 defect emits
thd = 0.3
TH_minus = {a: thd - 1j*PI/2 + 1j*PI*a/H for a in (1, 2, 3)}       # poles of z^{I_-}_{a,0}
TH_plus = {a: thd + 1j*PI/2 - 1j*PI*a/H for a in (1, 2, 3)}        # poles of z^{I_+}_{a,0}
Avals = [A_int(1, 2, TH_minus[1] - TH_minus[2]), A_int(2, 3, TH_minus[2] - TH_minus[3]), A_int(1, 3, TH_minus[1] - TH_minus[3])]
report('pairwise interaction coefficients of the three emitted species vanish, so the emitted tau is linear',
       max(abs(a) for a in Avals) < 1e-14, 'A_12, A_23, A_13 = %s' % np.round(np.abs(Avals), 16))


def family(ths, cs):
    return [(1.0, 0, [])] + [(cs[a - 1], a, [(mass(a), ths[a])]) for a in (1, 2, 3) if cs[a - 1] != 0]


worst = 0; ctrl = 1e9; hir = 0
for trial in range(4):
    cs = rng.normal(size=3) + 1j*rng.normal(size=3)
    for kind, ths in (('-', TH_minus), ('+', TH_plus)):
        conf = family(ths, cs)
        worst = max(worst, max_residual([(1.0, 0, [])], conf, 0*ONE, thd, kind))
        hir = max(hir, hirota_residual(conf))
        bad = dict(ths); bad[1] = ths[1] + 0.05
        ctrl = min(ctrl, max_residual([(1.0, 0, [])], family(bad, cs), 0*ONE, thd, kind))
report('(vacuum | 1 + sum_a c_a omega^{ja} F_a) satisfies the I_-/I_+ conditions at every x for arbitrary c_a, '
       'F_a at theta_d -+ i(pi/2 - pi a/4); it solves the Hirota equations; control (rapidity +0.05) fails',
       worst < 1e-11 and hir < 1e-11 and ctrl > 1e-4, 'res %.1e, Hirota %.1e, control %.1e' % (worst, hir, ctrl))

E_fam = [energy(family(TH_minus, cs), t) for cs, t in (([0.4, 1.0, 0.0], 0.0), ([0.3 + 0.2j, -0.7, 0.2j], 0.5), ([0.0, 1j, 0.5], -0.8))]
report('every member has the energy of one species-2 soliton at theta_d: M_2 cosh theta_d (velocity tanh theta_d '
       'for all three envelopes)', max(abs(E - M2*np.cosh(thd)) for E in E_fam) < 1e-7,
       'E = %s vs %.8f' % (np.round(np.real(E_fam), 8), M2*np.cosh(thd)))

# the real member: the species-2 soliton, reached charges only
names = set()
for ph in np.linspace(0.05, 2*PI - 0.05, 24):
    if min(abs(ph - PI), abs(ph), abs(ph - 2*PI)) < 0.04:
        continue
    names.add(wname(charge_vec(soliton(2, 0.0, 1j*ph), 0.0)[0]))
report('with c_1 = c_3 = 0 the emitted object is the species-2 soliton at theta_d, the only real member; for every '
       'Im xi off the boundaries its charge is reached', names <= REACHED and len(names) == 2, 'charges %s' % sorted(names))


def scan(terms, nt=240, T=2*PI):
    seq = []; regs = []
    for t in np.linspace(0, T, nt + 1)[:-1]:
        ch, reg = charge_vec(terms, t)
        seq.append(wname(ch)); regs.append(reg)
    comp = [seq[0]] + [s for i, s in enumerate(seq[1:]) if s != seq[i]]
    return comp, set(seq), min(regs)


print('    charges of emitted configurations at theta_d = 0 over one period of the species-1 phase:')
TH0 = {a: -1j*PI/2 + 1j*PI*a/H for a in (1, 2, 3)}
emitted = {}
for cs in ([0.5, 1j, 0], [1.3, 1j, 0], [3.0, 1j, 0], [3.0, 0.7*np.exp(0.4j), 0], [2.0, -1.0 + 0.2j, 0],
           [1.5, 1j, 1.5j], [2.5, 0.5 + 0.5j, -1.0]):
    comp, s, reg = scan(family(TH0, cs))
    emitted[str(cs)] = s
    print('      c = %-40s sequence %s, min regularity %.1e' % (np.round(cs, 3), comp, reg))
allc = set().union(*emitted.values())
report('emitted configurations with c_1 or c_3 nonzero reach missing weights on some time slices, and also weights '
       '2e_a - 1/2 of Sym^2 (not in Lambda^2), only through singular instants; regular members keep one reached charge',
       bool(allc & MISSING) and any(n.startswith('w') for n in allc) and emitted[str([0.5, 1j, 0])] <= REACHED
       and emitted[str([1.3, 1j, 0])] <= REACHED, 'all charges seen: %s' % sorted(allc))

# confirm a Sym^2 weight on a finer grid
ts_ = np.linspace(0, 2*PI, 241)[:-1]
found = None
for t in ts_:
    nm = wname(charge_vec(family(TH0, [3.0, 1j, 0]), t)[0])
    if nm.startswith('w'):
        found = t; break
ch_f, reg_f = charge_vec(family(TH0, [3.0, 1j, 0]), found, L=30.0, n=600001)
report('a Sym^2 charge confirmed on a 15x finer grid (c = (3, i, 0), t = %.4f)' % found, wname(ch_f) == nm,
       'charge %s, regularity %.1e' % (wname(ch_f), reg_f))

# ================================================================ (4b) the complex-conjugate pair, c = 2
print('--- (4b) the type-I_- / type-I_+ pair with c = 2')
thc = 0.35
vth = thc + 1j*PI          # vartheta = theta_c + i(pi/2 + gamma_2), gamma_2 = pi/2
vthb = np.conj(vth)
dev = 0
for b in (1, 2, 3):
    for th in thc + rng.normal(size=6) + 1j*rng.normal(size=6):
        lhs = z_delay(b, th - vth)*z_delay(b, vthb - th)
        rhs = W4**b*A_int(2, b, th - thc)
        dev = max(dev, abs(lhs/rhs - 1))
report('z_b(theta - vartheta) z_b(vartheta-bar - theta) = omega^b A_2b(theta - theta_c), b = 1, 2, 3, complex theta',
       dev < 1e-12, 'max rel dev %.1e' % dev)

print('    realizations with both classes equal to p: actual parameters theta_d^-+ = theta_c +- i pi (1 - p/2)')
Epairs = {}
for p in range(4):
    tdm = thc + 1j*PI*(1 - p/2); tdp = thc - 1j*PI*(1 - p/2)
    effm = tdm + 2j*PI*p/H; effp = tdp - 2j*PI*p/H
    eff_ok = abs(np.exp(effm - vth) - 1) < 1e-12 and abs(np.exp(effp - vthb) - 1) < 1e-12
    lamp = I4[:p].sum(0) - p/4*ONE if p else 0*ONE
    Em = Bd_static(lamp, tdm, '-'); Ep = Bd_static(lamp, tdp, '+')
    Epairs[p] = (Em, Ep, eff_ok)
    print('      p = %d: theta_d^- = %s, theta_d^+ = %s, effective ok %s, B_- = %s, B_+ = %s, total %s, total class %d'
          % (p, np.round(tdm, 4), np.round(tdp, 4), eff_ok, np.round(Em, 4), np.round(Ep, 4), np.round(Em + Ep, 6),
             (2*p) % H))
target = {0: 0, 1: M2*np.cosh(thc), 2: 2*M2*np.cosh(thc), 3: M2*np.cosh(thc)}
ok = all(v[2] for v in Epairs.values()) and all(abs(Epairs[p][0] + Epairs[p][1] - target[p]) < 1e-10 for p in range(4))
report('pair energies (book normalization B_d(0,0) = 0) are 0, M_2 cosh, 2 M_2 cosh, M_2 cosh theta_c for p = 0..3; '
       'p = 1, 3 are complex-conjugate parameters theta_c +- i pi/2 with total jump of class 2', ok)

# general h (algebra with eq-ds-class-shift and eq-ds-class-energy, Mhat = 1): both classes p with 2p = c mod h, actual
# parameters theta_c +- i pi (1/2 + (c - 2p)/h), i.e. theta_c +- i pi/2 up to the sign (-1)^k, k = (c - 2p)/h
ok = True; nreal = 0
for h in range(3, 9):
    for c in range(1, h):
        gam = PI*c/h
        vt = thc + 1j*(PI/2 + gam)
        for p in range(h):
            tdm = vt - 2j*PI*p/h; tdp = np.conj(tdm)
            effm, effp = tdm + 2j*PI*p/h, tdp - 2j*PI*p/h
            Et = (np.cosh(tdm) - np.cosh(effm)) + (np.cosh(tdp) - np.cosh(effp))
            Pt = (np.sinh(tdm) - np.sinh(effm)) + (np.sinh(tdp) - np.sinh(effp))
            Mc = 2*np.sin(gam)
            exact = abs(Et - Mc*np.cosh(thc)) < 1e-12 and abs(Pt - Mc*np.sinh(thc)) < 1e-12
            if (2*p - c) % h == 0:
                nreal += 1
                ok &= exact and abs(np.exp(1j*abs(tdm.imag)) - 1j) < 1e-12 and abs(np.exp(effp - np.conj(vt)) - 1) < 1e-12
            else:
                ok &= not exact
report('general h = 3..8: the pair with both classes p carries exactly M_c (cosh, sinh) theta_c (book normalization) iff '
       '2p = c mod h; then its actual parameters are theta_c +- i pi/2 (complex conjugate) and its total class is c',
       ok, '%d realizations (none for h even and c odd)' % nreal)

# field configuration with both defects, p = 1: total jump a missing and a reached weight
pts = [(-1.3, -0.7), (0.0, 0.0), (0.4, 1.1), (1.7, -0.2), (-0.6, 2.3), (2.2, 0.9)]
tdm, tdp = thc + 1j*PI/2, thc - 1j*PI/2
worst = 0; ctrl = 1e9; ddev = 0
for lam_m, lam_p, tag in ((LAM1[0], LAM1[1], '12'), (LAM1[0], LAM1[2], '13'), (LAM1[3], LAM1[2], '34')):
    tot = name_weight(lam_m + lam_p)
    for b in (1, 2, 3):
        for th, xi in ((0.6 + 0.2j, 0.3 + 0.5j), (-0.4 + 0.1j, -0.2 + 1.9j)):
            zm = z_delay(b, th - vth); zp = z_delay(b, vthb - th)
            phi = soliton(b, th, xi)
            chi = soliton(b, th, xi + np.log(zm))
            psi = soliton(b, th, xi + np.log(zm) + np.log(zp))
            r1 = max_residual(phi, chi, lam_m, tdm, '-', pts)
            # second defect: chi carries the constant 2 pi lam_m, psi the constant 2 pi (lam_m + lam_p); only the
            # relative jump lam_p matters (checked above)
            r2 = max_residual(chi, psi, lam_p, tdp, '+', pts)
            worst = max(worst, r1, r2)
            ddev = max(ddev, abs(zm*zp/(W4**b*A_int(2, b, th - thc)) - 1))
            ctrl = min(ctrl, max_residual(chi, psi, lam_p, thc, '+', pts))   # the p = 2 parameter with a class-1 jump
    print('      class-1 jumps e_%d - 1/4 and e_%d - 1/4: total weight %s (%s)'
          % (int(np.argmax(lam_m)) + 1, int(np.argmax(lam_p)) + 1, tot, 'missing' if tot in MISSING else 'reached'))
report('two-defect field configuration, p = 1 (I_- at theta_c + i pi/2, I_+ at theta_c - i pi/2, class-1 jumps), '
       'total jump 12, 13 or 34: both conditions hold at every x for species 1-3, total delay omega^b A_2b; '
       'control fails', worst < 1e-11 and ddev < 1e-12 and ctrl > 1e-3,
       'res %.1e, delay dev %.1e, control %.1e' % (worst, ddev, ctrl))

# ================================================================ (4c) unfreezing
print('--- (4c) unfreezing the pair')
THm = {a: thc + 1j*PI/2 + 1j*PI*a/H for a in (1, 2, 3)}     # BT_-(vartheta) from the vacuum
THp = {a: thc - 1j*PI/2 - 1j*PI*a/H for a in (1, 2, 3)}     # BT_+(vartheta-bar) from the vacuum
worst = 0
for trial in range(3):
    cs = rng.normal(size=3) + 1j*rng.normal(size=3)
    worst = max(worst, max_residual([(1.0, 0, [])], family(THm, cs), 0*ONE, vth, '-'),
                max_residual([(1.0, 0, [])], family(THm, cs), LAM1[0], tdm, '-'),
                max_residual([(1.0, 0, [])], family(THp, cs), 0*ONE, vthb, '+'),
                max_residual([(1.0, 0, [])], family(THp, cs), LAM1[1], tdp, '+'))
report('BT_-(vartheta) and BT_+(vartheta-bar) from the vacuum are the linear families at theta_c + i pi/2 + i pi a/4 '
       'and theta_c - i pi/2 - i pi a/4, with effective (jump 0) and actual (theta_c +- i pi/2, class-1 jump) parameters',
       worst < 1e-11, 'res %.1e' % worst)

thA, thB = THm[3], THp[3]          # theta_c + 5 i pi/4 and theta_c - 5 i pi/4, species 3
zA = z_delay(3, vthb - thA)
worst = 0; ctrl = 1e9
for c, cp in ((0.7 + 0.2j, 1.3), (1.0, -0.4 + 0.9j), (0.3j, 2.0)):
    chi = [(1.0, 0, []), (c, 3, [(mass(3), thA)])]
    psi = [(1.0, 0, []), (zA*c, 3, [(mass(3), thA)]), (cp, 2, [(mass(3), thA), (mass(3), thB)])]
    worst = max(worst, max_residual(chi, psi, 0*ONE, vthb, '+'))
    psi_bad = [(1.0, 0, []), (zA*c, 3, [(mass(3), thA)]), (cp, 0, [(mass(3), thA), (mass(3), thB)])]
    ctrl = min(ctrl, max_residual(chi, psi_bad, 0*ONE, vthb, '+'))
report('Bianchi: BT_+(vartheta-bar) maps S_3(theta_c + 5i pi/4) to 1 + z c omega^{3j} F_A + c\' omega^{2j} F_A F_B for '
       'every c\', z = z_3(-i pi/4) = sqrt2 e^{-i pi/4}; control (omega^{0j}) fails',
       worst < 1e-11 and abs(zA - np.sqrt(2)*np.exp(-1j*PI/4)) < 1e-12 and ctrl > 1e-3,
       'res %.1e, z = %s, control %.1e' % (worst, np.round(zA, 12), ctrl))


def split(tc, c, cp):
    return [(1.0, 0, []), (c, 1, [(m1, tc - 1j*PI/4)]), (cp, 2, [(m1, tc + 1j*PI/4), (m1, tc - 1j*PI/4)])]


# psi equals the split configuration with c~ = z c/c', c~' = 1/c' (compare the derivative fields)
xs = np.array([-1.1, 0.2, 0.9, 1.6]); ts = np.array([0.3, -0.8, 1.4, 2.0])
dev = 0
for c, cp in ((0.7 + 0.2j, 1.3), (1.0, -0.4 + 0.9j)):
    psi = [(1.0, 0, []), (zA*c, 3, [(mass(3), thA)]), (cp, 2, [(mass(3), thA), (mass(3), thB)])]
    a1, a2, _, _ = dfields(psi, xs, ts)
    b1, b2, _, _ = dfields(split(thc, zA*c/cp, 1/cp), xs, ts)
    dev = max(dev, np.abs(a1 - b1).max(), np.abs(a2 - b2).max())
report('the Bianchi configuration is the split species-2 configuration 1 + c~ omega^j G_- + c~\' (-1)^j G_+ G_-, '
       'G_pm = E_1(theta_c pm i pi/4): two species-1 solitons at the fusing angle i pi/2', dev < 1e-11, 'dev %.1e' % dev)

hir = max(hirota_residual(split(tc, c, cp)) for tc in (0.0, 0.4) for c, cp in ((0.5, 1j), (3.0, 0.7*np.exp(0.4j))))
gen = hirota_residual([(1.0, 0, []), (0.8, 1, [(m1, thc - 1j*PI/4)]), (0.5, 1, [(m1, thc + 1j*PI/4)]),
                       (1.7, 2, [(m1, thc + 1j*PI/4), (m1, thc - 1j*PI/4)])])
Es = [energy(split(tc, c, cp), t) for tc in (0.0, 0.4) for c, cp in ((0.5, 1j), (3.0, 1j), (2.0, 0.7*np.exp(0.4j)))
      for t in (0.0, 0.7)]
Et = [M2*np.cosh(tc) for tc in (0.0, 0.4) for _ in range(3) for _ in range(2)]
report('split configuration: Hirota holds (and fails with both linear terms, the non-degenerate form at A = infinity); '
       'its energy is M_2 cosh theta_c at every time and for every c, c\'',
       hir < 1e-11 and gen > 1e-2 and max(abs(np.array(Es) - np.array(Et))) < 1e-7,
       'Hirota %.1e, generic %.2f, energy dev %.1e' % (hir, gen, max(abs(np.array(Es) - np.array(Et)))))

# regularity criterion at theta_c = 0: tau_j = 1 + c omega^j e^{it} w + c' (-1)^j w^2, w = e^x
rmin = lambda cp: min(min(abs(1 + cp*(-1)**j*w**2)/w for w in np.exp(np.linspace(-6, 6, 24001))) for j in range(2))
print('    regular on all real (x, t) iff |c| < min_j min_w |1 + c\'(-1)^j w^2|/w;  for c\' = i this is sqrt 2 = %.6f'
      % rmin(1j))
report('time translation t -> t + i eps maps the split configuration (c, c\') to (c e^{-eps}, c\'); the regular '
       'region is |c| < r(c\'), r(i) = sqrt 2, r(c\') > 0 for c\' off the real axis: there every singular one is a '
       'complex-time translate of a regular one', abs(rmin(1j) - np.sqrt(2)) < 1e-4 and rmin(0.7*np.exp(0.4j)) > 0.1
       and rmin(1.0 + 0j) < 1e-3, 'r(0.7 e^{0.4i}) = %.3f, r(1) = %.1e' % (rmin(0.7*np.exp(0.4j)), rmin(1.0 + 0j)))


# period action W = int_0^{2pi} dt int dx phi_t.phi_t at theta_c = 0, x-integral exactly by residues
CM = 2*np.eye(H) - np.roll(np.eye(H), 1, 0) - np.roll(np.eye(H), -1, 0)


def I_of_t(c, cp, t):
    a = c*W4**np.arange(H)*np.exp(1j*t); b = cp*(-1.0)**np.arange(H)
    tot = 0
    for j in range(H):
        for k in range(H):
            if CM[j, k] == 0:
                continue
            if j != k:
                P = np.polymul([b[j], a[j], 1], [b[k], a[k], 1]); dP = np.polyder(P)
                s = sum(r/np.polyval(dP, r)*np.log(-r) for r in np.roots(P))
            else:
                rr = np.roots([b[j], a[j], 1]); s = 0
                for i, r in enumerate(rr):
                    o = rr[1 - i]
                    f = lambda w: w*np.log(-w)/(b[j]**2*(w - o)**2)
                    hh = 1e-6*max(1, abs(r)); s += (f(r + hh) - f(r - hh))/(2*hh)
            tot += CM[j, k]*a[j]*a[k]*(-s)
    return tot


xq = np.linspace(-30, 30, 60001)
qdev = max(abs(I_of_t(c, cp, t) - np.trapezoid(np.sum(dfields(split(0.0, c, cp), xq, 0*xq + t)[1]**2, 0), xq))
           for c, cp, t in ((0.5, 1j, 0.3), (3.0, 1j, 0.3), (3.0, 1j, 2.0)))


def Wper(c, cp, eps=0.0, nt=4001):
    ts = np.linspace(0, 2*PI, nt) + 1j*eps
    return np.trapezoid(np.array([I_of_t(c, cp, t) for t in ts]), ts.real)


Wreg = [Wper(0.5, 1j), Wper(1.0 + 0.5j, 1j), Wper(3.0, 1j, eps=1.0)]
Wsing = Wper(3.0, 1j, nt=20001)
report('period action W = int dt int dx phi_t.phi_t vanishes on every contour where the split configuration is regular '
       '(so its action equals that of the static soliton, -M_2 T); on the real contour of a singular one it is not zero '
       'and depends on the contour', qdev < 1e-6 and max(abs(w) for w in Wreg) < 1e-8 and abs(Wsing) > 1,
       'residue vs quadrature %.1e; W regular %s; W(c=3, real t) = %.3f' % (qdev, np.round(np.abs(Wreg), 10), Wsing.real))

# ================================================================ (4d) exponents
print('--- (4d) the exponents')
# quantum (step 2): |hop/diag| = e^{-omega |u|}, |pi/diag| = e^{2 omega u}.  Classical branch argument: d delta/d theta =
# (M_2/m_2) log z_2(u), and the two reached outcomes differ by pi in arg z: |pi/diag| = e^{(M_2/m_2) pi u}, M_2/m_2 = 8/beta^2.
ok = True
for omega in (5.0, 50.0, 500.0):
    beta2 = 4*PI/(omega + 1)
    ratio = (8/beta2*PI)/(2*omega)
    ok &= abs(ratio - 1) <= 1.0/omega + 1e-12
    print('      omega = %6.1f: classical exponent (M_2/m_2) pi = %.4f, quantum 2 omega = %.4f, ratio %.5f'
          % (omega, 8/beta2*PI, 2*omega, ratio))
report('the classical branch exponent (M_2/m_2) pi |u| equals the quantum 2 omega |u| up to O(1/omega)', ok)
# Kemble (inverted oscillator): |pi/diag|^2 = e^{2 pi dE/Gamma_0}, dE = M_2 (cosh(theta_d+u) - cosh theta_d),
# Gamma_0 = 2 M_2 sinh theta_d sin(pi/(4 omega)) (step 3): compare 4 omega u.
ok = True
for omega, u in ((50.0, 0.01), (500.0, 0.001), (500.0, 0.01)):
    th_d = 0.8
    dE = M2*(np.cosh(th_d + u) - np.cosh(th_d)); G0 = 2*M2*np.sinh(th_d)*np.sin(PI/(4*omega))
    r = (2*PI*dE/G0)/(4*omega*u)
    ok &= abs(r - 1) < 2*u + 1/omega**2
    print('      omega = %6.1f, u = %.3f: Kemble 2 pi dE/Gamma_0 = %.5f, quantum 4 omega u = %.5f, ratio %.6f'
          % (omega, u, 2*PI*dE/G0, 4*omega*u, r))
report('Kemble exponent 2 pi dE/Gamma_0 of the class-2 resonance equals 4 omega u to first order in u; the hop '
       'exponent omega |u| is a quarter of it (half the amplitude exponent)', ok)

import time
print('%d checks: %d PASS, %d FAIL' % (len(results), sum(results), len(results) - sum(results)))
