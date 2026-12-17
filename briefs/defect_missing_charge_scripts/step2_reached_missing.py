"""Step 2 of briefs/defect_missing_charge.md: which charges of the species-2 multiplet of a_3^(1) a classical soliton
reaches, and which entries of the Lambda^2 transmission matrix connect reached and missing charges, with their size
as omega -> oo.  Prints one PASS/FAIL line per check.

Run:  OMP_NUM_THREADS=1 python3 -u step2_reached_missing.py     (about 1 minute)
"""
import time
import numpy as np
from lam2_common import *

T0 = time.time()
SGEN = np.array([0.3, -0.1, 0.25, -0.45])
Q2 = I4[0] + I4[1]
WTS = [I4[a] + I4[b] for a, b in PAIRS]
NAME = {n: '{%d,%d}' % (a + 1, b + 1) for n, (a, b) in enumerate(PAIRS)}          # 1-based labels

# --------------------------------------------------------------------------- (2a) classical charges of species 2
def charge_by_continuation(a, im_xi, npts=40001):
    """Topological charge of the species-a soliton tau_j = 1 + w^{ja} E, E = e^{x + i im_xi}, phi = (i/beta) sum_j
    alpha_j ln tau_j: continue ln tau_j along real x from -oo (tau = 1) to +oo and return (beta/2pi)(phi(+oo) - phi(-oo))
    with the common real part ln|E| removed (it multiplies sum_j alpha_j = 0).  Weight vector in R^4 (sum 0)."""
    x = np.linspace(-40, 40, npts)
    tot = np.zeros(H)
    for j in range(H):
        tau = 1 + np.exp(2j*np.pi*j*a/H)*np.exp(x + 1j*im_xi)
        ph = np.unwrap(np.angle(tau))
        tot += ALPHA[j]*(ph[-1] - ph[0])
    # phi(+oo) - phi(-oo) = (i/beta) sum alpha_j (Delta ln|tau_j| + i Delta arg tau_j); the ln|tau| parts cancel
    return -tot/(2*np.pi)


def as_subset(w):
    v = w - w.min()
    v = np.round(v).astype(int)
    v = v - (v.sum() - 2)//H if v.sum() != 2 else v
    return tuple(int(i) for i in np.nonzero(v)[0]) if set(v) <= {0, 1} and v.sum() == 2 else None


reached = set(); bad = 0
for im in np.linspace(-np.pi + 0.013, np.pi - 0.013, 721):
    w = charge_by_continuation(2, im)
    S = as_subset(w)
    if S is None:
        bad += 1
    else:
        reached.add(S)
formula = {tuple(int(i) for i in np.nonzero(np.array(v))[0]) for v in classical_orbit_charges(2)}
pi_orbit = {(0, 2), (1, 3)}
# the rotation pi of M_V, e_i -> e_{i-1}, on pairs
rot = lambda S: tuple(sorted(((S[0] - 1) % H, (S[1] - 1) % H)))
orb = {(0, 2)}; S = (0, 2)
for _ in range(4):
    S = rot(S); orb.add(S)
missing = [S for S in PAIRS if S not in reached]
report(f'(2a) classical charges of a species-2 soliton of a_3^(1), by continuing ln tau_j along x for 721 values of Im xi: '
       f'{sorted(NAME[PAIR_INDEX[S]] for S in reached)}, i.e. e_1 + e_3 and e_2 + e_4 (projected to sum 0: '
       f'+-(alpha_1 + alpha_3)/2); the same set from the formula of prp-stored-charge and as the orbit of e_1 + e_3 under the '
       f'rotation pi (e_i -> e_{{i-1}}, the off-diagonal entry of eq-dt-tv); missing: '
       f'{", ".join(NAME[PAIR_INDEX[S]] for S in missing)} (the four pairs of cyclically adjacent indices)',
       bad == 0 and reached == pi_orbit and formula == pi_orbit and orb == pi_orbit and len(missing) == 4)

# --------------------------------------------------------------------------- (2b) the entries, sector by sector
def project_exact(F, Phi):
    """Coefficients on phi_S' read off from the v_a v_b (a < b) component, where phi_S' has coefficient 1; and the
    residual of the reconstruction (no least squares, so small entries keep their relative precision)."""
    rows = [a*H + b for a, b in PAIRS]
    A = F @ Phi
    C = A[rows]
    res = np.abs(Phi @ C - A).max()/np.abs(A).max()
    return C, res


def T_fused_exact(p, theta, Phi):
    wV = [I4[i] for i in range(H)]
    def block(Q):
        F = fuse_blocks(lambda Qq: TV_minus_block(p, theta - 1j*np.pi/4, Qq),
                        lambda Qq: TV_minus_block(p, theta + 1j*np.pi/4, Qq), Q, wV, wV)
        C, r = project_exact(F, Phi)
        assert r < 1e-12, r
        return C
    return block


def kind(Sin, Sout):
    """0 = diagonal, 2 = rotation pi (both indices lowered), 1 = one index lowered (a hop), None otherwise."""
    if Sin == Sout:
        return 0
    if rot(Sin) == Sout:
        return 2
    a, b = Sin
    if tuple(sorted(((a - 1) % H, b))) == Sout or tuple(sorted((a, (b - 1) % H))) == Sout:
        return 1
    return None


pattern = set(); okb = True; nsec = 0
for om in (np.sqrt(2), np.e/2):
    for s in (np.zeros(H), SGEN, I4[0] + I4[1] - 0.5):
        p = Params(om, 0.3, s)
        for th in (0.11, -0.7 + 0.2j):
            Phi = lam2_rep(p, th)[1]
            T = T_fused_exact(p, th, Phi)
            X = p.X(th)
            for Q in sectors(Q2, 6):
                B = T(Q); nsec += 1
                for a in range(6):
                    for b in range(6):
                        k = kind(PAIRS[a], PAIRS[b])
                        nz = abs(B[b, a]) > 1e-13
                        if k is None:
                            okb &= not nz
                        else:
                            okb &= nz and abs(abs(B[b, a]) - abs(X)**k) < 1e-12*max(1, abs(X)**k)
                            if nz:
                                pattern.add((a, b, k))
hops = sorted((a, b) for a, b, k in pattern if k == 1)
r2m = sorted((NAME[a], NAME[b]) for a, b in hops if PAIRS[a] in pi_orbit and PAIRS[b] not in pi_orbit)
m2r = sorted((NAME[a], NAME[b]) for a, b in hops if PAIRS[a] not in pi_orbit and PAIRS[b] in pi_orbit)
other = [(a, b) for a, b in hops if (PAIRS[a] in pi_orbit) == (PAIRS[b] in pi_orbit)]
pis = sorted((NAME[a], NAME[b]) for a, b, k in pattern if k == 2)
okb &= len(other) == 0 and len(r2m) == 4 and len(m2r) == 4
report(f'(2b) entries of the fused matrix (exact read-off, no least squares) on {nsec} sector blocks (2 omegas, s = 0, generic, '
       f'lambda_2, real and complex theta): the nonzero entries are exactly the diagonal (modulus 1), the rotation pi '
       f'(both indices lowered, |X|^2) and the one-index hops (|X|), in every sector; every hop connects the two pi-orbits. '
       f'Reached -> missing: {", ".join(f"{x}->{y}" for x, y in r2m)}; missing -> reached: '
       f'{", ".join(f"{x}->{y}" for x, y in m2r)}; none vanishes. pi: {", ".join(f"{x}->{y}" for x, y in pis)}', okb)


# --------------------------------------------------------------------------- (2c) omega -> oo
def rel_size(p, th, a_in, b_out):
    """|entry| / max |entry| over the outputs of the same input (the block's column), fused matrix, real s."""
    Phi = lam2_rep(p, th)[1]
    B = T_fused_exact(p, th, Phi)(Q2)
    col = np.abs(B[:, a_in])
    return col[b_out]/col.max(), np.abs(B).max()


r13, r12, r24, r34 = (PAIR_INDEX[(0, 2)], PAIR_INDEX[(0, 1)], PAIR_INDEX[(1, 3)], PAIR_INDEX[(2, 3)])
oms = np.array([2.0, 3.0, 5.0, 8.0, 13.0, 20.0, 30.0]) + np.sqrt(2) - 1         # irrational
fits = []; okc = True
for D in (-0.8, -0.3, 0.25, 0.6):
    lr = []
    for om in oms:
        p = Params(om, 0.3, SGEN)
        rr, _ = rel_size(p, 0.3 + D, r13, r12)               # reached {1,3} -> missing {1,2}
        rr2, _ = rel_size(p, 0.3 + D, r12, r24)              # missing {1,2} -> reached {2,4}
        lr.append((np.log(rr), np.log(rr2)))
    lr = np.array(lr)
    S1 = -np.polyfit(oms, lr[:, 0], 1)[0]; S2 = -np.polyfit(oms, lr[:, 1], 1)[0]
    exact = max(np.abs(lr[:, 0] + oms*abs(D)).max(), np.abs(lr[:, 1] + oms*abs(D)).max())
    fits.append((D, S1, S2, exact))
    okc &= abs(S1 - abs(D)) < 1e-10 and abs(S2 - abs(D)) < 1e-10 and exact < 1e-9
at_d = []
for om in oms:
    p = Params(om, 0.3, SGEN)
    at_d.append(min(rel_size(p, 0.3, a, b)[0] for a, b in ((r13, r12), (r13, r34), (r12, r24))))
okc &= abs(min(at_d) - 1) < 1e-10
report('(2c) relative size of the reached <-> missing entries (entry / largest entry of its column), omega = '
       + ', '.join(f'{o:.3f}' for o in oms) + ' (irrational): fitted to e^{-omega S}, ' +
       '; '.join(f'theta - theta_d = {D:+.2f}: S = {S1:.12f} ({{1,3}}->{{1,2}}), {S2:.12f} ({{1,2}}->{{2,4}}), '
                 f'max |ln ratio + omega |theta - theta_d|| = {e:.0e}' for D, S1, S2, e in fits) +
       f'; so S(theta - theta_d) = |theta - theta_d| exactly; at theta = theta_d the ratio is {min(at_d):.12f} for every omega',
       okc)

# --------------------------------------------------------------------------- (2d) independent check by the direct solve
outd = []; okd = True
for om in (3.0 + np.sqrt(2) - 1, 5.0 + np.sqrt(2) - 1):
    p = Params(om, 0.3, SGEN)
    th = 0.3 - 0.35
    rep = lam2_rep(p, th)[0]
    Qs, nul, rel, bl = solve_on_window(p, rep, Q2, 4, -1)
    B = bl[tuple(Q2)]
    col = np.abs(B[:, r13]); rr = col[r12]/col.max()
    col2 = np.abs(B[:, r12]); rr2 = col2[r24]/col2.max()
    okd &= nul == 1 and abs(np.log(rr) + om*0.35) < 1e-6 and abs(np.log(rr2) + om*0.35) < 1e-6
    outd.append(f'omega = {om:.3f}: nullity {nul}, ln ratios + omega|theta - theta_d| = {np.log(rr) + om*0.35:.1e}, '
                f'{np.log(rr2) + om*0.35:.1e}')
report('(2d) the same ratios from the direct solve of the intertwining equations (no fusion): ' + '; '.join(outd), okd)

# --------------------------------------------------------------------------- (2e) type I_+
oke = True; oute = []
for om in (np.sqrt(2), 5.0 + np.sqrt(2) - 1):
    p = Params(om, 0.3, SGEN)
    for D in (-0.35, 0.3):
        th = 0.3 + D
        rep = lam2_rep(p, th)[0]
        Qs, nul, rel, bl = solve_on_window(p, rep, Q2, 4, +1)
        B = bl[tuple(Q2)]/bl[tuple(Q2)][0, 0]
        kinds = set()
        for a in range(6):
            for b in range(6):
                if abs(B[b, a]) > 1e-9*np.abs(B).max():
                    # the rotation pi (both indices lowered) and one-index raises (from Vbar (x) Vbar: a hop of a
                    # constituent -e_i -> -e_{i-1} raises an index of the complementary pair)
                    Sa, Sb = PAIRS[a], PAIRS[b]
                    if Sa == Sb:
                        kinds.add(0)
                    elif rot(Sa) == Sb:
                        kinds.add(2)
                    elif Sb in (tuple(sorted(((Sa[0] + 1) % H, Sa[1]))), tuple(sorted((Sa[0], (Sa[1] + 1) % H)))):
                        kinds.add(1 if ((Sa in pi_orbit) != (Sb in pi_orbit)) else 'hop within an orbit')
                    else:
                        kinds.add(None)
        col = np.abs(B[:, r13]); rr = col[PAIR_INDEX[(1, 2)]]/col.max()        # {1,3} -> {2,3}: raise 1 -> 2
        oke &= nul == 1 and kinds == {0, 1, 2} and abs(np.log(rr) + om*abs(D)) < 1e-6
        oute.append(f'omega = {om:.3f}, theta - theta_d = {D:+.2f}: ln ratio + omega|theta - theta_d| = '
                    f'{np.log(rr) + om*abs(D):.0e}')
report('(2e) type I_+ (direct solve, U_q(b^+)): nonzero entries only on the diagonal (modulus 1), the rotation pi '
       '(|X_+|^2) and the one-index raises (|X_+|), which again connect the two pi-orbits; reached -> missing relative size e^{-omega |theta - theta_d|}: '
       + '; '.join(oute), oke)

# --------------------------------------------------------------------------- (2f) the sign of q does not show here
p = Params(np.sqrt(2), 0.3, SGEN)
pm = Params(np.sqrt(2), 0.3, SGEN)
pm.q = -p.q; pm.logq = p.logq + 1j*np.pi; pm.mu = -p.mu          # X = -(q - 1/q) mu y/y_d is unchanged
th = 0.05
Bp = T_fused_exact(p, th, lam2_rep(p, th)[1])(Q2)
Bm = T_fused_exact(pm, th, lam2_rep(pm, th)[1])(Q2)
same = np.array_equal(np.abs(Bp) > 1e-13, np.abs(Bm) > 1e-13) and np.allclose(np.abs(Bp), np.abs(Bm), atol=1e-13)
repm = lam2_rep(pm, th)[0]
rint = intertwining_residual(pm, repm, T_fused_exact(pm, th, lam2_rep(pm, th)[1]), sectors(Q2, 4), -1)
report(f'(2f) at -q (same X) the Lambda^2 fusion, the intertwiner [{rint:.0e}], the zero pattern and all moduli are '
       f'the same: step 2 does not test the sign of q (it is fixed by crossing, as for V in prp-transmission-crossing)',
       same and rint < 1e-12)

# --------------------------------------------------------------------------- (2g) context: the bulk S-matrix of the 6 does it too
# R-check of Lambda^2 V(theta_1) (x) Lambda^2 V(theta_2), input phi_{13} (x) phi_{24}: the outputs with missing charges.
r13_, r24_ = PAIR_INDEX[(0, 2)], PAIR_INDEX[(1, 3)]
TARGETS = {'{1,4}{2,3}': [(PAIR_INDEX[(0, 3)], PAIR_INDEX[(1, 2)]), (PAIR_INDEX[(1, 2)], PAIR_INDEX[(0, 3)])],
           '{1,3}{2,4} (exchanged)': [(r13_, r24_)],
           '{1,2}{3,4}': [(PAIR_INDEX[(0, 1)], PAIR_INDEX[(2, 3)]), (PAIR_INDEX[(2, 3)], PAIR_INDEX[(0, 1)])]}
okg = True; outg = []
oms_b = np.sqrt(2) + np.arange(4, 11)
for th12 in (0.7, 0.4):
    L = {k: [] for k in TARGETS}
    for om in oms_b:
        p = Params(om)
        sols, _ = rcheck(lam2_rep(p, th12)[0], lam2_rep(p, 0.0)[0])
        okg &= len(sols) == 1
        col = np.abs(sols[0][:, r13_*6 + r24_])
        okg &= np.argmax(col) == r24_*6 + r13_                    # the dominant output: charges kept (transmission)
        for k, outs in TARGETS.items():
            L[k].append(np.log(max(col[b*6 + a] for b, a in outs)/col.max()))
    for n, k in enumerate(TARGETS):
        sl = -np.diff(np.array(L[k]))[-3:]
        okg &= np.abs(sl - (n + 1)*th12).max() < 2e-3
        outg.append(f'theta_12 = {th12}: {k} rate {sl[-1]:.4f} = {n + 1} theta_12')
report('(2g) context, no defect: the bulk R-check of two species-2 solitons (unique, Part VI) takes {1,3}{2,4} to the '
       'missing pairs {1,4}{2,3} and {1,2}{3,4} with nonzero amplitudes, relative to the dominant (charge-keeping) one '
       'suppressed like e^{-k omega theta_12} (local slopes over omega = sqrt 2 + 4..10): ' + '; '.join(outg), okg)
print(f'# step 2 done after {time.time() - T0:.0f} s', flush=True)
