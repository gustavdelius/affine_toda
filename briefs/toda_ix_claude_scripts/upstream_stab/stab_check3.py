#!/usr/bin/env python3
"""Independent re-check (upstream_stab) of ch. 48 'Fixed time circumference',
'Uniform stability at small coupling', 'Uniform comparison at short times'.

Model written from the Lean definitions (Cylinder.lean gradient/laplacian, SliceRatio.lean rowLaw,
Sites.lean activity/wickFugacity, Gas.lean weight/source, Waves.lean half, PeriodicTrace.lean):
  N = T+1 periodic time slices, Ws = W+1 interior sites, Dirichlet walls, field with nc components;
  C = (grad^T grad)^{-1} on the cylinder (N=1: no time bond; N=2: the time bond counted twice);
  rowLaw nu = N(0, C_row (x) 1), C_row the T=0 Green function;
  Wick activity b_{u,j} = a^2 z w_j exp(C_uu |q_j|^2 / 2); half multiplier M = exp(1/2 sum b (e^{i<q,x>} - 1));
  T = M K M with K(x,y) = exp(-|x-y|^2/2) on L^2(nu);
  Xi = sum_n 1/n! sum_words prod(a^2 z w) exp(-1/2 sum_{k != l} C <q_k,q_l>) (pairs of distinct indices).
Rows are discretized by Gauss-Hermite (Nystrom); convergence is checked by comparing two node counts.
"""
import itertools, math
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.special import iv, gammaln

ok_all = True
def report(name, cond, detail=""):
    global ok_all
    ok_all &= bool(cond)
    print(("PASS" if cond else "FAIL"), name, detail, flush=True)

def laplacian(N, Ws):
    idx = lambda t, i: t * Ws + i
    rows = []
    for t in range(N):
        for i in range(Ws):
            r = np.zeros(N * Ws); r[idx((t + 1) % N, i)] += 1; r[idx(t, i)] -= 1; rows.append(r)
        r = np.zeros(N * Ws); r[idx(t, 0)] = 1; rows.append(r)
        for i in range(1, Ws):
            r = np.zeros(N * Ws); r[idx(t, i)] = 1; r[idx(t, i - 1)] = -1; rows.append(r)
        r = np.zeros(N * Ws); r[idx(t, Ws - 1)] = 1; rows.append(r)
    D = np.array(rows)
    return D.T @ D

def lattice_sum(logc, chg, G, chunk=200000):
    """sum over tuples (k_l) of exp(sum_l logc[l][k_l]) * exp(-1/2 sum_{u,v} G_uv <Q_u,Q_v>),
    Q = sum_l chg[l][k_l] (each chg[l][k] an array over (site, component)).  Vectorised in chunks."""
    nl = len(logc); sizes = [len(c) for c in logc]
    # split labels: inner block of size <= chunk
    inner = []; prod = 1
    for l in reversed(range(nl)):
        if prod * sizes[l] > chunk: break
        inner.insert(0, l); prod *= sizes[l]
    outer = [l for l in range(nl) if l not in inner]
    grids = np.meshgrid(*[np.arange(sizes[l]) for l in inner], indexing="ij")
    grids = [g.ravel() for g in grids]
    dim = chg[0].shape[1]
    Qin = np.zeros((grids[0].size, dim)); cin = np.zeros(grids[0].size)
    for g, l in zip(grids, inner):
        Qin += chg[l][g]; cin += logc[l][g]
    tot = 0.0
    for ks in itertools.product(*[range(sizes[l]) for l in outer]):
        Q = Qin.copy(); c = cin.copy()
        for k, l in zip(ks, outer):
            Q += chg[l][k]; c += logc[l][k]
        E = 0.5 * np.einsum("ni,ij,nj->n", Q, G, Q)
        tot += np.exp(c - E).sum()
    return tot

def charge_table(G_sites, nc, site, qvec, ns):
    """rows: charge vector placed at 'site' times each n in ns, flattened (site, comp)."""
    out = np.zeros((len(ns), G_sites * nc))
    for r, n in enumerate(ns):
        out[r, site * nc:(site + 1) * nc] = n * qvec
    return out

def xi_occ(bare, qs, sites, Gfull, nsites, nc, K):
    """occupation-number regrouping of the Wick-ordered gas (distinct-index pairs)."""
    logc, chg = [], []
    for be, q, u in zip(bare, qs, sites):
        m = np.arange(K + 1)
        logc.append(m * math.log(be) - gammaln(m + 1) + 0.5 * m * (q @ q) * Gfull[u * nc, u * nc])
        chg.append(charge_table(nsites, nc, u, q, m))
    return lattice_sum(logc, chg, np.kron(Gfull[::nc, ::nc], np.eye(nc)) if nc > 1 else Gfull, )

def xi_bessel(bw, qs, sites, Gs, nsites, nc, K):
    """split gas (q and -q each with half the Wick activity), net charge n per label: weight I_n(b)."""
    logc, chg = [], []
    for b, q, u in zip(bw, qs, sites):
        n = np.arange(-K, K + 1)
        logc.append(np.log(iv(np.abs(n), b))); chg.append(charge_table(nsites, nc, u, q, n))
    return lattice_sum(logc, chg, Gs)

def xi_ordered(bare, qs, sites, Gs, nc, nmax):
    nl = len(bare); out = []
    for n in range(nmax + 1):
        s = 0.0
        for w in itertools.product(range(nl), repeat=n):
            e = sum(Gs[sites[w[k]], sites[w[l]]] * (qs[w[k]] @ qs[w[l]]) for k in range(n) for l in range(n) if k != l)
            s += np.prod([bare[k] for k in w]) * math.exp(-0.5 * e)
        out.append(s / math.factorial(n))
    return out

def rowquad(Cs, nc, nq):
    d = Cs.shape[0] * nc
    x1, w1 = hermegauss(nq); w1 = w1 / math.sqrt(2 * math.pi)
    g = np.meshgrid(*([x1] * d), indexing="ij"); wg = np.meshgrid(*([w1] * d), indexing="ij")
    xi = np.stack([a.ravel() for a in g], 1); w = np.prod(np.stack([a.ravel() for a in wg], 1), 1)
    Cf = np.kron(Cs, np.eye(nc)); x = xi @ np.linalg.cholesky(Cf).T
    return x, w  # x[:, site*nc + comp]

def build(N, Ws, nc, qsp, zw, a, nq):
    Ls = laplacian(1, Ws); Cs = np.linalg.inv(Ls)
    Gcyl = np.linalg.inv(laplacian(N, Ws))  # Wick factors use the diagonal of the N-slice cylinder Green function
    x, w = rowquad(Cs, nc, nq); sw = np.sqrt(w)
    d2 = ((x[:, None, :] - x[None, :, :]) ** 2).sum(-1)
    Km = sw[:, None] * np.exp(-0.5 * d2) * sw[None, :]
    brow = np.array([[a * a * zw[j] * math.exp(0.5 * (qsp[j] @ qsp[j]) * Gcyl[i, i]) for j in range(len(qsp))] for i in range(Ws)])
    X = np.zeros(len(x), complex)
    for i in range(Ws):
        for j in range(len(qsp)):
            X += brow[i, j] * np.exp(1j * (x[:, i * nc:(i + 1) * nc] @ qsp[j]))
    return dict(x=x, w=w, Km=Km, X=X, b=brow.sum(), brow=brow, Cs=Cs)

def run(tag, N, Ws, nc, qsp, zw, Lt, nq, Kocc, Kbes, Rs):
    print(f"--- case {tag}: N={N} slices, {Ws} interior sites, {nc} component(s), L_t={Lt}, quad {nq}^{Ws*nc}")
    a = Lt / N
    qsp = [np.atleast_1d(np.array(q, float)) for q in qsp]
    Lf = laplacian(N, Ws); G = np.linalg.inv(Lf)
    nsites = N * Ws
    Gs = np.kron(G, np.eye(nc))
    sites, qs, bare = [], [], []
    for u in range(nsites):
        for j in range(len(qsp)):
            sites.append(u); qs.append(qsp[j]); bare.append(a * a * zw[j])
    bw = np.array([be * math.exp(0.5 * (q @ q) * G[u, u]) for be, q, u in zip(bare, qs, sites)])
    B = bw.sum()
    diag = G.diagonal().reshape(N, Ws)
    report(f"[{tag}] diagonal Green function independent of time slice", np.ptp(diag, axis=0).max() < 1e-12)
    # gas sum: occupation regrouping vs direct ordered words
    Xi = xi_occ(bare, qs, sites, np.kron(G, np.eye(nc)) if nc > 1 else G, nsites, nc, Kocc) if nc == 1 else None
    if nc > 1:
        logc, chg = [], []
        for be, q, u in zip(bare, qs, sites):
            m = np.arange(Kocc + 1)
            logc.append(m * math.log(be) - gammaln(m + 1) + 0.5 * m * (q @ q) * G[u, u])
            chg.append(charge_table(nsites, nc, u, q, m))
        Xi = lattice_sum(logc, chg, Gs)
    logc, chg = [], []
    for be, q, u in zip(bare, qs, sites):
        m = np.arange(Kocc + 1 + 3)
        logc.append(m * math.log(be) - gammaln(m + 1) + 0.5 * m * (q @ q) * G[u, u])
        chg.append(charge_table(nsites, nc, u, q, m))
    Xi_hi = lattice_sum(logc, chg, Gs)
    report(f"[{tag}] occupation truncation converged", abs(Xi_hi / Xi - 1) < 1e-8, f"Xi={Xi_hi:.12f} rel change {Xi_hi/Xi-1:.1e}")
    Xi = Xi_hi
    nmax = 3
    ordd = xi_ordered(bare, qs, sites, G, nc, nmax)  # site-indexed Green function
    def occ_order(n):
        s = 0.0
        for m in itertools.product(range(n + 1), repeat=len(bare)):
            if sum(m) != n: continue
            Q = np.zeros(nsites * nc); lc = 0.0
            for ml, be, q, u in zip(m, bare, qs, sites):
                Q[u * nc:(u + 1) * nc] += ml * q; lc += ml * math.log(be) - math.lgamma(ml + 1) + 0.5 * ml * (q @ q) * G[u, u]
            s += math.exp(lc - 0.5 * Q @ Gs @ Q)
        return s
    dev = max(abs(occ_order(n) / ordd[n] - 1) for n in range(nmax + 1))
    report(f"[{tag}] definition (ordered words, distinct-index pairs) = occupation regrouping, orders 0..{nmax}", dev < 1e-12, f"{dev:.1e}")

    res = {}
    for nqq in (nq - 6, nq):
        S = build(N, Ws, nc, qsp, zw, a, nqq)
        Km, X, b = S["Km"], S["X"], S["b"]
        Mh = np.exp(0.5 * (X - b)); Tm = Mh[:, None] * Km * Mh[None, :]
        Ma = np.exp(0.5 * (X.real - b)); Am = Ma[:, None] * Km * Ma[None, :]
        trK = np.trace(np.linalg.matrix_power(Km, N)).real
        res[nqq] = (S, Tm, Am, trK, math.exp(B) * np.trace(np.linalg.matrix_power(Tm, N)) / trK,
                    math.exp(B) * np.trace(np.linalg.matrix_power(Am, N)).real / trK)
    S, Tm, Am, trK, xtr, xtrA = res[nq]
    xtr_lo = res[nq - 6][4]
    report(f"[{tag}] B = N * b_row", abs(B - N * S["b"]) < 1e-12, f"B={B:.10f}")
    trK_ex = np.linalg.det(laplacian(1, Ws)) ** (N * nc / 2) / np.linalg.det(Lf) ** (nc / 2)
    report(f"[{tag}] Tr K^N (quadrature) = Gaussian determinant ratio", abs(trK / trK_ex - 1) < 1e-8, f"{trK:.12f}")
    report(f"[{tag}] quadrature converged for trace side (nq-6 vs nq)", abs(xtr / xtr_lo - 1) < 1e-5, f"rel {abs(xtr/xtr_lo-1):.1e}")
    report(f"[{tag}] (i) e^B Tr T^N / Tr K^N = Xi_a", abs(xtr.real / Xi - 1) < 2e-8 and abs(xtr.imag) < 1e-10 * Xi,
           f"trace {xtr.real:.12f}{xtr.imag:+.1e}i  series {Xi:.12f}")
    # split gas
    Xipm = xi_bessel(bw, qs, sites, Gs, nsites, nc, Kbes)
    Xipm2 = xi_bessel(bw, qs, sites, Gs, nsites, nc, Kbes + 2)
    report(f"[{tag}] split-gas Bessel truncation converged", abs(Xipm2 / Xipm - 1) < 1e-8)
    Xipm = Xipm2
    if len(bare) <= 4:
        b2 = [be / 2 for be in bare] * 2; q2 = qs + [-q for q in qs]; s2 = sites + sites
        logc, chg = [], []
        for be, q, u in zip(b2, q2, s2):
            m = np.arange(Kocc + 4)
            logc.append(m * math.log(be) - gammaln(m + 1) + 0.5 * m * (q @ q) * G[u, u])
            chg.append(charge_table(nsites, nc, u, q, m))
        Xd = lattice_sum(logc, chg, Gs)
        report(f"[{tag}] split gas: direct sum over +/- labels = Bessel resummation", abs(Xd / Xipm - 1) < 1e-9, f"{Xd:.12f} vs {Xipm:.12f}")
    report(f"[{tag}] e^B Tr A^N / Tr K^N = Xi^pm (split gas, same total activity)", abs(xtrA / Xipm - 1) < 1e-8, f"{xtrA:.12f} vs {Xipm:.12f}")
    # chain
    Km = S["Km"]; X = S["X"]; b = S["b"]
    rhoK = np.linalg.eigvalsh(Km)[-1]
    evT = np.linalg.eigvals(Tm); rhoT = np.abs(evT).max(); top = evT[np.argmax(np.abs(evT))]
    nT = np.linalg.norm(Tm, 2); evA = np.linalg.eigvalsh(Am)
    sc = math.exp(B) / trK
    c1, c2, c3 = rhoK ** N / trK, sc * rhoT ** N, sc * nT ** N
    print(f"      rho(K)^N/TrK^N={c1:.10f} <= rho(V)^N={c2:.10f} <= ||V||^N={c3:.10f} <= Xi^pm={Xipm:.10f}  (Xi={Xi:.10f})")
    report(f"[{tag}] chain rho(K)^N/TrK^N <= rho(V_a)^N <= ||V_a||^N <= Xi^pm",
           c1 <= c2 * (1 + 1e-12) and c2 <= c3 * (1 + 1e-12) and c3 <= Xipm * (1 + 1e-9))
    report(f"[{tag}] rho(T_a) >= e^-b rho(K)", rhoT >= math.exp(-b) * rhoK * (1 - 1e-12), f"{rhoT:.10f} >= {math.exp(-b)*rhoK:.10f}")
    report(f"[{tag}] ||T|| <= ||A||, A >= 0, ||A||^N <= Tr A^N", nT <= evA[-1] * (1 + 1e-12) and evA[0] > -1e-12
           and evA[-1] ** N <= np.sum(evA ** N) * (1 + 1e-12), f"||T||={nT:.12f} ||A||={evA[-1]:.12f} gap {evA[-1]-nT:.2e}")
    # overlaps <v_p,u_q> = int e^{i<k,x>} M^2 dnu, real and >= e^-b exp(-k C k /2)
    rng = np.random.default_rng(11); worst = np.inf; im = 0.0
    Cf = np.kron(S["Cs"], np.eye(nc))
    for _ in range(30):
        k = rng.normal(size=Cf.shape[0]) * 1.2
        gk = np.sum(S["w"] * np.exp(1j * S["x"] @ k) * np.exp(X - b))
        g0 = math.exp(-b) * math.exp(-0.5 * k @ Cf @ k)
        worst = min(worst, gk.real / g0); im = max(im, abs(gk.imag))
    report(f"[{tag}] overlaps real and >= zero-particle term (30 random momenta)", worst >= 1 - 1e-9 and im < 1e-10, f"min ratio {worst:.6f}")
    # stability ||V^m|| <= exp(C m a), C = log Xi^pm / L_t
    Va = sc ** (1 / N) * Tm; V0 = Km / trK ** (1 / N)
    C = math.log(Xipm) / Lt
    worst = max(np.linalg.norm(np.linalg.matrix_power(Va, m), 2) / math.exp(C * m * a) for m in range(0, 3 * N + 2))
    report(f"[{tag}] ||V_a^m|| <= exp(C m a), C = log(Xi^pm)/L_t, m=0..{3*N+1}", worst <= 1 + 1e-9, f"max ratio {worst:.6f}, C={C:.6f}")
    # short-time comparison
    zc = [np.exp(2j * np.pi * k / 24) for k in range(24)]
    def D(z, R):
        e = np.exp(0.5 * z * R * X); return e[:, None] * V0 * e[None, :]
    for R, KbR in Rs:
        okD = np.abs(D(1 / R, R) - Va).max() < 1e-12 * np.abs(Va).max() and np.abs(D(0, R) - V0).max() == 0
        report(f"[{tag}] R={R}: D(0)=V_a0 and D(1/R)=V_a", okD)
        MR = np.exp(0.5 * R * (X.real - b)); AR = MR[:, None] * Km * MR[None, :]
        VR = (math.exp(R * B) / trK) ** (1 / N) * AR; nVR = np.linalg.eigvalsh(VR)[-1]
        XiR = xi_bessel(R * bw, qs, sites, Gs, nsites, nc, KbR)
        XiR2 = xi_bessel(R * bw, qs, sites, Gs, nsites, nc, KbR + 2)
        CR = math.log(XiR2) / Lt
        inner = [0.5 * np.exp(0.3j), 0.9j, -0.95, 0.2]
        nD = max(np.linalg.norm(D(z, R), 2) for z in zc + inner)
        report(f"[{tag}] R={R}: ||D(z)|| <= ||V^pm_R|| on the disc, ||V^pm_R||^N <= Xi^pm_R (trunc conv {abs(XiR2/XiR-1):.0e})",
               nD <= nVR * (1 + 1e-12) and nVR ** N <= XiR2 * (1 + 1e-9), f"sup||D||={nD:.6f} ||V^pm_R||={nVR:.6f} Xi^pm_R={XiR2:.6f}")
        for m in (1, 2, N, 2 * N + 1):
            Dm = {z: np.linalg.matrix_power(D(z, R), m) for z in zc}
            D0m = np.linalg.matrix_power(V0, m)
            Mmax = max(np.linalg.norm(Dm[z] - D0m, 2) for z in zc)   # max over circle of ||g||, g = D^m - D(0)^m
            # Schwarz for vector-valued g with g(0)=0: ||g(z)|| <= |z| max_{|w|=1} ||g(w)||
            sch = max(np.linalg.norm(np.linalg.matrix_power(D(z, R), m) - D0m, 2) / abs(z) - Mmax for z in inner)
            lhs = np.linalg.norm(np.linalg.matrix_power(Va, m) - D0m, 2)
            supm = max(np.linalg.norm(Dm[z], 2) for z in zc)
            report(f"[{tag}] R={R} m={m}: ||V_a^m - V_a0^m|| <= (2/R) sup||D^m|| <= (2/R) e^(C_R m a); Schwarz slack ok",
                   lhs <= Mmax / R * (1 + 1e-12) and Mmax <= 2 * supm * (1 + 1e-12) and supm <= math.exp(CR * m * a) * (1 + 1e-9) and sch <= 1e-9,
                   f"lhs={lhs:.4e} Mmax/R={Mmax/R:.4e} (2/R)e^(C_R m a)={2/R*math.exp(CR*m*a):.4e}")

if __name__ == "__main__":
    s2, s3, e = math.sqrt(2), math.sqrt(3), math.e
    # A': the old case A geometry (N=1, 2 sites, opposite-sign species), charges and activities reduced so 24 nodes converge
    import sys
    if "skipA" not in sys.argv:
        run("A'", 1, 2, 1, [0.6 * s2, -0.45 * s3], [0.3 * e, 0.2 * s2], 1.0, 24, 10, 9, [(2.0, 11)])
    # B: N=2 (doubled seam bond), 2 sites, 2 species
    run("B", 2, 2, 1, [0.6 * s2, -0.45 * s3], [0.6, 0.35 * s2], 1.0, 24, 5, 4, [(2.0, 5)])
    # C: N=3, 1 site, 2-component field, three generic charges
    run("C", 3, 1, 2, [[0.8, 0.3 * s2], [-0.5 * s3, 0.6]], [0.8 * e, 0.5], math.sqrt(2), 20, 7, 5, [(1.5, 6), (3.0, 8)])
    # D: N=4, 1 site, one component, one species (single complex vertex), larger charge
    run("D", 4, 1, 1, [1.3 * s2], [0.9 * s2], 1.0, 70, 9, 8, [(2.0, 10), (5.0, 14)])
    print("ALL PASS" if ok_all else "SOME FAIL")
