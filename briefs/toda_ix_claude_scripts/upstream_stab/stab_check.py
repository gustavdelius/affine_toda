#!/usr/bin/env python3
"""Independent check of the trace identity, the stability chain and the
short-time (Schwarz) comparison of ch. 48, 'Fixed time circumference',
'Uniform stability at small coupling', 'Uniform comparison at short times'.

Written from the definitions in ch. 46/47/48 (one field component):
  lattice: N time slices (periodic), Ws interior spatial sites (Dirichlet walls),
  action S0 = 1/2 sum over links (phi_u - phi_v)^2  (N=2: double time link, N=1: none),
  Wick fugacity z_j(u) = z_j exp(q_j^2 C(u,u)/2), C = inverse lattice Laplacian,
  row multiplier M(x) = exp( 1/2 sum_{i,j} b_ij (e^{i q_j x_i} - 1) ), b_ij = a^2 z_j(u),
  T = M K M on L^2(nu), nu = N(0, spatial Dirichlet Laplacian^-1), K(x,y)=exp(-|x-y|^2/2),
  Xi = sum_n 1/n! sum_{labels} prod(a^2 z) exp(-1/2 sum_{k != l} q_k q_l C(u_k,u_l)).
The rows are discretised by tensor Gauss-Hermite quadrature (Nystrom).
"""
import itertools, math, sys
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.special import iv, gammaln

np.set_printoptions(precision=12)
ok_all = True
def report(name, cond, detail=""):
    global ok_all
    ok_all &= bool(cond)
    print(("PASS" if cond else "FAIL"), name, detail, flush=True)

# ---------- lattice ----------
def gradient(N, Ws):
    """rows: temporal bonds (t,i)->(t+1 mod N,i); spatial bonds incl. both walls."""
    idx = lambda t, i: t * Ws + i
    rows = []
    for t in range(N):
        for i in range(Ws):
            r = np.zeros(N * Ws); r[idx((t + 1) % N, i)] += 1; r[idx(t, i)] -= 1
            rows.append(r)
    for t in range(N):
        r = np.zeros(N * Ws); r[idx(t, 0)] = 1; rows.append(r)          # left wall
        for i in range(1, Ws):
            r = np.zeros(N * Ws); r[idx(t, i)] = 1; r[idx(t, i - 1)] = -1; rows.append(r)
        r = np.zeros(N * Ws); r[idx(t, Ws - 1)] = 1; rows.append(r)     # right wall
    return np.array(rows)

def laplacian(N, Ws):
    D = gradient(N, Ws)
    return D.T @ D

# ---------- gas sums ----------
def grid_sum(coefs, vals, chvec, G, n_outer):
    """sum over integer tuples (k_l) of prod_l coefs[l][k_l] exp(-1/2 Q G Q),
    Q = sum_l vals[l][k_l] * chvec[l]."""
    nl = len(coefs)
    inner = list(range(n_outer, nl)); outer = list(range(n_outer))
    grids = np.meshgrid(*[np.arange(len(vals[l])) for l in inner], indexing="ij")
    grids = [g.ravel() for g in grids]
    Qin = np.zeros((grids[0].size, G.shape[0])); cin = np.ones(grids[0].size)
    for g, l in zip(grids, inner):
        Qin += np.outer(vals[l][g], chvec[l]); cin *= coefs[l][g]
    Ein = 0.5 * np.einsum("ni,ij,nj->n", Qin, G, Qin)
    base = cin * np.exp(-Ein)
    QinG = Qin @ G
    tot = 0.0
    for ks in itertools.product(*[range(len(vals[l])) for l in outer]):
        Qo = np.zeros(G.shape[0]); co = 1.0
        for k, l in zip(ks, outer):
            Qo += vals[l][k] * chvec[l]; co *= coefs[l][k]
        if n_outer == 0:
            tot += base.sum()
        else:
            tot += co * math.exp(-0.5 * Qo @ G @ Qo) * np.dot(base, np.exp(-QinG @ Qo))
    return tot

def xi_occupation(beta_bare, qs, sites, G, K, n_outer=0):
    """Xi regrouped by occupation numbers m_l<=K of each label (site,species):
    prod beta^m/m! * exp(-1/2 Q G Q + 1/2 sum_l m_l q_l^2 G_uu)   (diagonal k=l removed)."""
    coefs, vals, chvec = [], [], []
    for be, q, u in zip(beta_bare, qs, sites):
        m = np.arange(K + 1)
        coefs.append(np.exp(m * math.log(be) - gammaln(m + 1) + 0.5 * m * q * q * G[u, u]))
        vals.append(m.astype(float))
        e = np.zeros(G.shape[0]); e[u] = q; chvec.append(e)
    return grid_sum(coefs, vals, chvec, G, n_outer)

def xi_ordered(beta_bare, qs, sites, G, nmax):
    """Direct definition: sum_{n<=nmax} 1/n! sum over ordered words, pairs k != l only."""
    nl = len(beta_bare); out = []
    for n in range(nmax + 1):
        s = 0.0
        for w in itertools.product(range(nl), repeat=n):
            e = 0.0
            for k in range(n):
                for l in range(n):
                    if k != l:
                        e += qs[w[k]] * qs[w[l]] * G[sites[w[k]], sites[w[l]]]
            p = 1.0
            for k in w: p *= beta_bare[k]
            s += p * math.exp(-0.5 * e)
        out.append(s / math.factorial(n))
    return out

def xi_split_bessel(b_wick, qs, sites, G, K, n_outer=0):
    """split gas (each charge q and -q with half the Wick activity): net charge n per label,
    sum_{m+-m-=n} (b/2)^(m+ + m-)/(m+! m-!) = I_n(b)."""
    coefs, vals, chvec = [], [], []
    for b, q, u in zip(b_wick, qs, sites):
        n = np.arange(-K, K + 1)
        coefs.append(iv(np.abs(n), b)); vals.append(n.astype(float))
        e = np.zeros(G.shape[0]); e[u] = q; chvec.append(e)
    return grid_sum(coefs, vals, chvec, G, n_outer)

# ---------- one case ----------
def run(tag, N, Ws, P, qs_species, zw, nq, Rs, do_split_direct, K_occ, K_bes, K_besR, outer_occ=0, outer_bes=0):
    print(f"--- case {tag}: N={N} slices, {Ws} interior sites, P={P}, charges={qs_species}, z*w={zw}, quad {nq}^{Ws}")
    a = P / N
    Lf = laplacian(N, Ws); G = np.linalg.inv(Lf)
    Ls = laplacian(1, Ws); Cs = np.linalg.inv(Ls)
    nsp = len(qs_species)
    # diagonal Green function independent of lattice time
    diag = np.array([[G[t * Ws + i, t * Ws + i] for i in range(Ws)] for t in range(N)])
    report(f"[{tag}] diagonal Green function independent of lattice time",
           np.max(np.abs(diag - diag[0])) < 1e-13, f"max dev {np.max(np.abs(diag - diag[0])):.1e}")
    # labels of the whole cylinder and of one row
    sites, qs, bare = [], [], []
    for t in range(N):
        for i in range(Ws):
            for j in range(nsp):
                sites.append(t * Ws + i); qs.append(qs_species[j]); bare.append(a * a * zw[j])
    bw = np.array([be * math.exp(0.5 * q * q * G[u, u]) for be, q, u in zip(bare, qs, sites)])
    B = bw.sum()
    brow = np.array([[a * a * zw[j] * math.exp(0.5 * qs_species[j] ** 2 * G[i, i]) for j in range(nsp)] for i in range(Ws)])
    b = brow.sum()
    report(f"[{tag}] B = N*b (same Wick multiplier on every slice)", abs(B - N * b) < 1e-13, f"B={B:.10f}")

    # gas sums from the definition
    Xi = xi_occupation(bare, qs, sites, G, K_occ, outer_occ)
    Xi_lo = xi_occupation(bare, qs, sites, G, K_occ - 1, outer_occ)
    nmax = 4 if len(bare) > 6 else 5
    ordd = xi_ordered(bare, qs, sites, G, nmax)
    # compare the regrouping order by order: occupation sum restricted to |m| = n
    def occ_order(n):
        s = 0.0
        for m in itertools.product(range(n + 1), repeat=len(bare)):
            if sum(m) != n: continue
            Q = np.zeros(G.shape[0]); c = 1.0
            for ml, be, q, u in zip(m, bare, qs, sites):
                Q[u] += ml * q; c *= be ** ml / math.factorial(ml) * math.exp(0.5 * ml * q * q * G[u, u])
            s += c * math.exp(-0.5 * Q @ G @ Q)
        return s
    nchk = 3
    dev = max(abs(occ_order(n) - ordd[n]) / ordd[n] for n in range(nchk + 1))
    report(f"[{tag}] ordered-word series (pairs k!=l) = occupation regrouping, orders 0..{nchk}", dev < 1e-12, f"rel dev {dev:.1e}")
    print(f"      Xi (occupation<= {K_occ}) = {Xi:.12f}; change from K-1: {Xi - Xi_lo:.1e}; ordered partial sum to n={nmax}: {sum(ordd):.10f}")
    report(f"[{tag}] Xi >= 1 with all terms positive", Xi >= 1 and min(ordd) > 0 and abs(ordd[0] - 1) < 1e-15)

    # quadrature for one row
    xi1, w1 = hermegauss(nq); w1 = w1 / math.sqrt(2 * math.pi)
    grids = np.meshgrid(*([xi1] * Ws), indexing="ij"); wg = np.meshgrid(*([w1] * Ws), indexing="ij")
    xi = np.stack([g.ravel() for g in grids], axis=1); w = np.prod(np.stack([g.ravel() for g in wg], axis=1), axis=1)
    Lc = np.linalg.cholesky(Cs); x = xi @ Lc.T
    sw = np.sqrt(w)
    d2 = ((x[:, None, :] - x[None, :, :]) ** 2).sum(-1)
    Km = sw[:, None] * np.exp(-0.5 * d2) * sw[None, :]
    X = np.zeros(len(x), dtype=complex)
    for i in range(Ws):
        for j in range(nsp):
            X += brow[i, j] * np.exp(1j * qs_species[j] * x[:, i])
    Mh = np.exp(0.5 * (X - b))
    Tm = Mh[:, None] * Km * Mh[None, :]
    Mabs = np.exp(0.5 * (X.real - b))               # split gas: half activity on q and on -q
    Am = Mabs[:, None] * Km * Mabs[None, :]
    report(f"[{tag}] |half multiplier| of T equals the split-gas half multiplier",
           np.max(np.abs(np.abs(Mh) - Mabs)) < 1e-14)
    trK = np.trace(np.linalg.matrix_power(Km, N))
    trK_exact = np.linalg.det(Ls) ** (N / 2) / math.sqrt(np.linalg.det(Lf))
    report(f"[{tag}] quadrature Tr K^N vs Gaussian determinant", abs(trK / trK_exact - 1) < 1e-9, f"{trK:.12f} vs {trK_exact:.12f}")
    trT = np.trace(np.linalg.matrix_power(Tm, N))
    Xi_tr = math.exp(B) * trT / trK
    report(f"[{tag}] (i) e^B Tr T^N / Tr K^N = Xi_a (series)", abs(Xi_tr - Xi) < 5e-8 * Xi and abs(Xi_tr.imag) < 1e-9,
           f"trace side {Xi_tr.real:.12f}{Xi_tr.imag:+.1e}i, series {Xi:.12f}")

    # split gas sum
    Xipm = xi_split_bessel(bw, qs, sites, G, K_bes, outer_bes)
    if do_split_direct:
        s2 = sites + sites; q2 = qs + [-q for q in qs]; b2 = [be / 2 for be in bare] * 2
        Xipm_dir = xi_occupation(b2, q2, s2, G, K_occ, outer_occ)
        report(f"[{tag}] split-gas sum: direct occupation sum = Bessel resummation", abs(Xipm_dir / Xipm - 1) < 1e-7,
               f"{Xipm_dir:.12f} vs {Xipm:.12f}")
    trA = np.trace(np.linalg.matrix_power(Am, N))
    Xipm_tr = math.exp(B) * trA / trK
    report(f"[{tag}] e^B Tr A^N / Tr K^N = Xi^pm (split gas, same total activity)", abs(Xipm_tr / Xipm - 1) < 2e-6,
           f"{Xipm_tr:.12f} vs {Xipm:.12f}")

    # chain of inequalities
    rhoK = np.max(np.abs(np.linalg.eigvalsh(Km)))
    evT = np.linalg.eigvals(Tm); rhoT = np.max(np.abs(evT)); top = evT[np.argmax(np.abs(evT))]
    nT = np.linalg.norm(Tm, 2); evA = np.linalg.eigvalsh(Am); nA = evA[-1]
    scale = math.exp(B) / trK.real
    c1 = rhoK ** N / trK.real; c2 = scale * rhoT ** N; c3 = scale * nT ** N; c4 = Xipm
    print(f"      rho(K)^N/TrK^N = {c1:.10f}; rho(V)^N = {c2:.10f}; ||V||^N = {c3:.10f}; Xi^pm = {c4:.10f}; Xi = {Xi:.10f}")
    print(f"      top eigenvalue of T: {top:.10f}")
    report(f"[{tag}] (ii) rho(K)^N/TrK^N <= rho(V)^N <= ||V||^N <= Xi^pm", c1 <= c2 * (1 + 1e-12) and c2 <= c3 * (1 + 1e-12) and c3 <= c4 * (1 + 1e-9))
    report(f"[{tag}] (ii) lower bound rho(T) >= e^-b rho(K)", rhoT >= math.exp(-b) * rhoK * (1 - 1e-12), f"{rhoT:.10f} >= {math.exp(-b) * rhoK:.10f}")
    report(f"[{tag}] (ii) ||T|| <= ||A||, A >= 0, ||A||^N <= Tr A^N", nT <= nA * (1 + 1e-12) and evA[0] > -1e-12 and nA ** N <= trA.real * (1 + 1e-12),
           f"||T||={nT:.10f} ||A||={nA:.10f} min eig A={evA[0]:.1e}")
    report(f"[{tag}] top eigenvalue of T is real positive (thm-vacuum-energy)", abs(top.imag) < 1e-9 and top.real > 0)
    # pointwise overlaps g(p,q) = int e^{i(q-p)x} M^2 dnu >= e^-b exp(-1/2 (q-p)C(q-p)) > 0
    rng = np.random.default_rng(7); worst = np.inf; im = 0.0
    for _ in range(40):
        dv = rng.normal(size=Ws) * 1.5
        g = np.sum(w * np.exp(1j * x @ dv) * Mh ** 2)
        g0 = math.exp(-b) * math.exp(-0.5 * dv @ Cs @ dv)
        worst = min(worst, g.real / g0); im = max(im, abs(g.imag))
    report(f"[{tag}] overlaps <v_p,u_q> real and >= e^-b <v0_p,u0_q> (40 random p-q)", worst >= 1 - 1e-9 and im < 1e-10, f"min ratio {worst:.8f}")

    # short-time comparison
    V0 = Km / trK.real ** (1.0 / N)
    Va = scale ** (1.0 / N) * Tm
    def D(z, R):
        e = np.exp(0.5 * z * R * X)
        return e[:, None] * V0 * e[None, :]
    for R, Kb, ob in Rs:
        report(f"[{tag}] R={R}: D(1/R) = V_a and D(0) = V_a,0", np.max(np.abs(D(1.0 / R, R) - Va)) < 1e-12 and np.max(np.abs(D(0, R) - V0)) == 0)
        # split gas with activities multiplied by R
        MR = np.exp(0.5 * R * (X.real - b)); AR = MR[:, None] * Km * MR[None, :]
        VR = (math.exp(R * B) / trK.real) ** (1.0 / N) * AR
        nVR = np.linalg.eigvalsh(VR)[-1]
        XiR = xi_split_bessel(R * bw, qs, sites, G, Kb, ob)
        zs = [np.exp(2j * np.pi * k / 16) for k in range(16)] + [0.6 * np.exp(1j * 0.7), 0.3j, -0.85]
        nD = [np.linalg.norm(D(z, R), 2) for z in zs]
        report(f"[{tag}] R={R}: sup_|z|<=1 ||D(z)|| <= ||V^pm_R|| and ||V^pm_R||^N <= Xi^pm_R",
               max(nD) <= nVR * (1 + 1e-12) and nVR ** N <= XiR * (1 + 1e-9),
               f"sup||D||={max(nD):.8f} ||V^pm_R||={nVR:.8f} ||V^pm_R||^N={nVR ** N:.8f} Xi^pm_R(trunc)={XiR:.8f}")
        for m in (1, 2, 2 * N + 1):
            lhs = np.linalg.norm(np.linalg.matrix_power(Va, m) - np.linalg.matrix_power(V0, m), 2)
            sup = max(np.linalg.norm(np.linalg.matrix_power(D(z, R), m), 2) for z in zs[:16])
            CR = math.log(XiR) / P
            report(f"[{tag}] (iii) R={R}, m={m}: ||V^m - V0^m|| <= (2/R) sup||D(z)^m|| <= (2/R) e^(C_R m a)",
                   lhs <= 2.0 / R * sup and sup <= math.exp(CR * m * a) * (1 + 1e-9),
                   f"lhs={lhs:.6e} (2/R)sup={2.0 / R * sup:.6e} (2/R)e^(C_R m a)={2.0 / R * math.exp(CR * m * a):.6e}")

if __name__ == "__main__":
    s2, s3, e = math.sqrt(2), math.sqrt(3), math.e
    nq = int(sys.argv[1]) if len(sys.argv) > 1 else 36
    # A: one slice (N=1), two species
    run("A", 1, 2, 1.0, [1.1 * s2, -0.83 * s3], [0.6 * e, 0.35 * s2], nq, [(2.0, 9, 0)], True, 9, 9, 9)
    # B: N=2, two species (generic charges of both signs, not opposite)
    run("B", 2, 2, 1.0, [1.1 * s2, -0.83 * s3], [0.6, 0.35 * s2], nq, [(2.0, 5, 2)], False, 6, 5, 5, outer_occ=2, outer_bes=2)
    # C: N=3, one species (a single complex charge)
    run("C", 3, 2, 1.0, [1.1 * s2], [0.9 * s2], nq, [(2.0, 7, 1), (5.0, 8, 1)], False, 7, 6, 8, outer_occ=0, outer_bes=1)
    print("ALL PASS" if ok_all else "SOME FAIL")
