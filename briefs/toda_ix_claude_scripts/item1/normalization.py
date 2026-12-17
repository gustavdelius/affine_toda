#!/usr/bin/env python3
"""Item 1: the scalar multiplying a row, the trace identity and the energy, recomputed from the
unfolded Lean definitions (not from the book's scripts).

Definitions used (file:line in lean/toda_lattice):
  gradient/laplacian/green  Cylinder.lean:20-56  (one temporal bond t->t+1 mod N for every t, left wall,
                            interior differences, right wall);  green T W = laplacian^-1
  rowLaw W R = N(0, green 0 W)                    SliceRatio.lean:9
  transferStep W R m: (T f)(x) = m(x) int exp(-|x-y|^2/2) m(y) f(y) dnu(y)   Waves.lean, PlanePair.lean:24
  half multiplier m = weight(b/2,q), weight b q x = exp(sum_j b_j (e^{i q_j.x}-1))  Gas.lean:43, Waves.lean:37
  b(i,j) = activity a 1 fugacity = a^2 * z w_j * exp(G_cyl(u,u)|q_j|^2/2)    Sites.lean:60,86-90, WickSeries.lean:11
  rowStep  = transferStep(multiplier with fugacity at (0,i))                  Thermal.lean:17
  scaleFactor = exp(sum over ALL cylinder sites and species of activities) / Tr K^N   NormGas.lean:53
  rowScale = scaleFactor^(1/N), normalizedStep = rowScale * rowStep           StableSteps.lean:11-15
  scaledRadius = rowScale * rho(rowStep)                                      RadiusBounds.lean:13
  energy in full_hamiltonian = -(t+1) log scaledRadius,  N = t+1              FullHamiltonian.lean:25
  latticeXi (no insertions) = sum_n (a^2)^n sum_{u} density, density = (1/n!) sum_j prod(z w_j)
        exp(-sum_{i != l} G(u_i,u_l) q_i.q_l / 2)                             Correlations.lean:13, Species.lean:25-30
  balancedGas: species +q_j and -q_j, each with activity z w_j / 2            SignedGas.lean:10-19
One field component (R = Unit).  Generic parameters, no special values.
"""
import numpy as np, itertools, math
from numpy.polynomial.hermite_e import hermegauss

allok = True
def report(name, cond, detail=""):
    global allok
    allok &= bool(cond)
    print(f"{'PASS' if cond else 'FAIL'}  {name}: {detail}")

def gradient(N, W):
    """Lean Cylinder.gradient, sites (t,i), t in Fin N, i in Fin (W+1)."""
    S = N*(W+1); idx = lambda t, i: t*(W+1)+i
    rows = []
    for t in range(N):
        for i in range(W+1):                      # temporal bond (t+1,i)-(t,i), t+1 mod N
            r = np.zeros(S); r[idx((t+1) % N, i)] += 1; r[idx(t, i)] -= 1; rows.append(r)
    for t in range(N):
        r = np.zeros(S); r[idx(t, 0)] = 1; rows.append(r)          # left wall
        for i in range(W):
            r = np.zeros(S); r[idx(t, i+1)] = 1; r[idx(t, i)] = -1; rows.append(r)
        r = np.zeros(S); r[idx(t, W)] = 1; rows.append(r)          # right wall
    return np.array(rows)

def green(N, W):
    D = gradient(N, W)
    return np.linalg.inv(D.T @ D)

def nodes(W, nq):
    """Tensor Gauss-Hermite rule for nu = N(0, green 0 W) in site coordinates."""
    C = green(1, W)
    A = np.linalg.cholesky(C)
    z, w = hermegauss(nq); w = w/np.sqrt(2*np.pi)
    Z = np.array(list(itertools.product(z, repeat=W+1)))
    Wt = np.prod(np.array(list(itertools.product(w, repeat=W+1))), axis=1)
    return Z @ A.T, Wt

def setup(N, W, q, zw):
    a = 1.0/N
    G = green(N, W)
    diag = np.diag(G).reshape(N, W+1)
    # Wick-ordered activity per site and species: a^2 z w_j exp(G(u,u) q_j^2/2)
    act = a**2*np.array([[[zw[j]*math.exp(diag[t, i]*q[j]**2/2) for j in range(len(q))]
                          for i in range(W+1)] for t in range(N)])
    return a, G, diag, act

def transfer(W, q, b_row, nq):
    X, w = nodes(W, nq)
    # half multiplier m(x) = exp(sum_{i,j} (b_ij/2)(e^{i q_j x_i}-1))
    expo = np.zeros(len(X), dtype=complex)
    for i in range(W+1):
        for j in range(len(q)):
            expo += b_row[i, j]/2*(np.exp(1j*q[j]*X[:, i])-1)
    m = np.exp(expo)
    d2 = ((X[:, None, :]-X[None, :, :])**2).sum(-1)
    s = np.sqrt(w)
    K = s[:, None]*np.exp(-d2/2)*s[None, :]
    T = (s*m)[:, None]*np.exp(-d2/2)*(s*m)[None, :]
    return T, K

def xi_series(N, W, q, zw, G, mmax):
    """latticeXi from its definition, grouped by occupation numbers of the labels (site, species)."""
    a = 1.0/N
    labels = [(u, j) for u in range(N*(W+1)) for j in range(len(q))]
    c = np.array([a**2*zw[j] for (u, j) in labels])
    Q = np.array([q[j] for (u, j) in labels])
    Uu = [u for (u, j) in labels]
    Gl = np.array([[G[u, v] for v in Uu] for u in Uu])*np.outer(Q, Q)
    tot = 0.0
    for m in itertools.product(range(mmax+1), repeat=len(labels)):
        m = np.array(m)
        pair = m @ Gl @ m - np.sum(m*np.diag(Gl))       # sum over ordered pairs of distinct particles
        tot += np.prod(c**m/np.array([math.factorial(k) for k in m]))*math.exp(-pair/2)
    return tot

def xi_gauss(N, W, q, act, G, nq):
    """E_GFF[exp(sum_{u,j} act_uj e^{i q_j phi_u})]: the Coulomb-gas expectation form of latticeXi."""
    S = N*(W+1)
    A = np.linalg.cholesky(G)
    z, w = hermegauss(nq); w = w/np.sqrt(2*np.pi)
    Z = np.array(list(itertools.product(z, repeat=S)))
    Wt = np.prod(np.array(list(itertools.product(w, repeat=S))), axis=1)
    Phi = Z @ A.T
    ex = np.zeros(len(Phi), dtype=complex)
    actf = act.reshape(S, len(q))
    for u in range(S):
        for j in range(len(q)):
            ex += actf[u, j]*np.exp(1j*q[j]*Phi[:, u])
    return np.sum(Wt*np.exp(ex))

beta2 = 1.7                     # beta^2 < 2 pi, generic
alpha2 = [2.0, 1.3]             # |alpha_j|^2 <= 2
q = [math.sqrt(beta2*alpha2[0]), -math.sqrt(beta2*alpha2[1])]   # two species, not a +- pair: T not self-adjoint
zw = [0.83, 0.47]               # z w_j > 0
report("hypotheses give |q_j|^2 < 4 pi", all(x**2 < 4*math.pi for x in q), f"|q|^2={[round(x*x,4) for x in q]}")

for (N, W, nq, nqx, mmax) in [(1, 0, 160, 300, 18), (2, 0, 90, 40, 9), (3, 0, 90, 24, 6), (2, 1, 52, 26, 5)]:
    a, G, diag, act = setup(N, W, q, zw)
    report(f"N={N} W={W} Wick diagonal G(u,u) independent of time (mass_time)",
           np.allclose(diag, diag[0][None, :]), f"G(u,u) rows {np.round(diag,6).tolist()}")
    B = act.sum()
    b_row = act[0]
    report(f"N={N} W={W} sum of cylinder activities = N * row mass", abs(B-N*b_row.sum()) < 1e-14, f"B={B:.10f}")
    T, K = transfer(W, q, b_row, nq)
    trT = np.trace(np.linalg.matrix_power(T, N))
    trK = np.trace(np.linalg.matrix_power(K, N)).real
    scaleFactor = math.exp(B)/trK
    xi_tr = scaleFactor*trT
    xi_g = xi_gauss(N, W, q, act, G, nqx)
    xi_s = xi_series(N, W, q, zw, G, mmax) if N*(W+1)*len(q) <= 6 else xi_g.real
    report(f"N={N} W={W} scaleFactor*Tr(rowStep^N) = latticeXi (thermal_eq/scaled_trace)",
           abs(xi_tr-xi_s) < 2e-6*abs(xi_s) and abs(xi_g-xi_s) < 2e-6*abs(xi_s),
           f"trace {xi_tr.real:.10f}{xi_tr.imag:+.1e}i  series {xi_s:.10f}  gaussian {xi_g.real:.10f}"
           + ("" if N*(W+1)*len(q) <= 6 else " (series skipped: too many labels)"))
    # energy and radius bounds
    evT = np.linalg.eigvals(T); evK = np.linalg.eigvalsh(K)
    rhoT = np.max(np.abs(evT)); rhoK = np.max(evK)
    rowScale = scaleFactor**(1/N)
    scaled = rowScale*rhoT
    rhoV = np.max(np.abs(np.linalg.eigvals(rowScale*T)))
    E = -N*math.log(scaled)
    E2 = -B+math.log(trK)-N*math.log(rhoT)
    report(f"N={N} W={W} -N log scaledRadius = -N log rho(V_a) = -B + log Tr K^N - N log rho(T)",
           abs(scaled-rhoV) < 1e-12 and abs(E-E2) < 1e-10, f"E={E:.10f}")
    # balanced gas: +-q_j each with activity zw_j/2, same Wick factors
    qb = q+[-x for x in q]; zwb = [x/2 for x in zw]+[x/2 for x in zw]
    a_, G_, d_, actb = setup(N, W, qb, zwb)
    xi_pm = xi_gauss(N, W, qb, actb, G_, nqx).real
    freeShare = rhoK**N/trK
    nrm = np.linalg.norm(rowScale*T, 2)
    report(f"N={N} W={W} freeShare <= scaledRadius^N <= ||V_a||^N <= Xi^+- (radius_bounds, normalized_norm)",
           freeShare <= scaled**N*(1+1e-9) and scaled**N <= nrm**N*(1+1e-9) and nrm**N <= xi_pm*(1+1e-6),
           f"{freeShare:.6f} <= {scaled**N:.6f} <= {nrm**N:.6f} <= {xi_pm:.6f}")
    # the k-th power uses the same scalar: rho(V^k) = scaledRadius^k
    k = N+2
    rk = np.max(np.abs(np.linalg.eigvals(np.linalg.matrix_power(rowScale*T, k))))
    report(f"N={N} W={W} same reference scalar for every power k: rho(V^k)=scaledRadius^k (k={k})",
           abs(rk-scaled**k) < 1e-10*scaled**k, f"{rk:.10f} vs {scaled**k:.10f}")

# beta = 0 satisfies all hypotheses (beta^2 = 0 < 2 pi): exactly solvable test of the energy limit.
# rowStep = K, B = N (W+1) a^2 z sum w = (W+1) a z sum w.  E = -B - log F_a, F_a = prod_j (1-r_j^N).
def modes(M):
    th = np.arange(1, M)*np.pi/M
    return np.exp(-2*np.arcsinh(np.sin(th/2)))
zsum = 0.9
for (N, W, nq) in [(2, 0, 90), (3, 0, 90), (2, 1, 34)]:
    T, K = transfer(W, [0.0], np.zeros((W+1, 1)), nq)
    trK = np.trace(np.linalg.matrix_power(K, N)).real
    a = 1/N
    B = N*(W+1)*a**2*zsum
    E = -N*math.log((math.exp(B)/trK)**(1/N)*np.max(np.linalg.eigvalsh(K)))
    r = modes(W+2)
    Eform = -B-np.sum(np.log1p(-r**N))
    report(f"beta=0 N={N} W={W}: -N log scaledRadius = -(W+1)a z sum w - sum log(1-r_j^N)",
           abs(E-Eform) < 1e-7, f"quadrature {E:.10f} formula {Eform:.10f}")
for (p, qq) in [(3, 2), (2, 3), (7, 5)]:
    L = p/qq
    Elim = -L*zsum-sum(math.log(1-math.exp(-j*math.pi/L)) for j in range(1, 2000))
    errs = []
    for i in [0, 8, 64, 512, 4096]:
        N, M = qq*(i+2), p*(i+2)
        a = 1/N; W = M-2
        r = modes(M)
        E = -(W+1)*a*zsum-np.sum(np.log1p(-r**N))
        errs.append(abs(E-Elim))
    report(f"beta=0 L={p}/{qq}: lattice energies along Schedule.rational -> -L z sum w - sum log(1-e^(-j pi/L))",
           errs[-1] < 1e-3 and all(errs[k+1] < errs[k] for k in range(len(errs)-1)),
           f"E0={Elim:.8f}, errors {['%.1e' % e for e in errs]}")

# Schedule.rational (SubsequenceToda.lean:51-66): t i = q(i+2)-1, w i = p(i+2)-2, (w+2) dt(t) = L
from fractions import Fraction
ok = True
for p in range(1, 9):
    for qq in range(1, 9):
        for i in range(0, 40):
            t, w = qq*(i+2)-1, p*(i+2)-2
            ok &= (w >= 0 and t >= i and Fraction(w+2, t+1) == Fraction(p, qq))
report("Schedule.rational: natural subtraction never truncates, t i >= i, (w+2)/(t+1) = p/q", ok)
print("ALL PASS" if allok else "SOME FAIL")
