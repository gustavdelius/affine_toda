"""item2a s4: continuum limit of the normalized free evolution along square-mesh schedules.

Definitions (book 'The exact free normalization'; Lean Schedule in FreeContinuity.lean: (w+2)/(t+1) = L,
reference circumference one, a = 1/N):
  per-step normalized free operator V0 = K / (Tr K^N)^{1/N}; on occupation n it multiplies by
  F^{1/N} prod_j r_j^{n_j}, F = prod_j (1-r_j^N)^d   (s2b/s3 check these at fixed mesh).
  Limit (Lean freeElement): <C(u), U(t) C(v)> = exp(t d B_L) exp(sum_j u_j v_j e^{-t nu_j}), nu_j = j pi/L,
  B_L = sum_{j>=1} log(1-e^{-nu_j}).
Schedules: L = 3/2 (N = 2(i+2), Nx = 3(i+2)) and L = 2/3 (N = 3(i+2), Nx = 2(i+2)).
Generic times t = 1/sqrt(2), e/3; k_i = floor(t N_i)+1 (Lean 'sample')."""
import numpy as np, math, itertools
import mpmath as mp

def report(name, ok, extra=""):
    print(("PASS" if ok else "FAIL"), name, extra)

def modes(Nx):
    j = np.arange(1, Nx)
    om = 2*np.arcsinh(np.sin(j*np.pi/(2*Nx)))
    return j, om, np.exp(-om)

def B_direct(L, J=4000):
    j = np.arange(1, J)
    return np.sum(np.log1p(-np.exp(-j*np.pi/L)))

def B_qp(L):
    q = mp.e**(-mp.pi/L)
    return float(mp.log(mp.qp(q, q)))     # (q;q)_inf = prod_{k>=1}(1-q^k)

schedules = {"L=3/2": (1.5, lambda i: (2*(i+2), 3*(i+2))), "L=2/3": (2/3, lambda i: (3*(i+2), 2*(i+2)))}
rng = np.random.default_rng(11)
for name, (L, mesh) in schedules.items():
    B = B_direct(L)
    report(f"{name}: B_L by direct sum = log (q;q)_inf, q=e^(-pi/L) (mpmath)", abs(B-B_qp(L)) < 1e-12, f"B_L={B:.12f}")
    # 1. omega_j N -> j pi / L for fixed j, error O(a^2)
    errs = []
    for i in (5, 50, 500, 5000):
        N, Nx = mesh(i); assert abs(Nx/N - L) < 1e-12
        j, om, r = modes(Nx)
        errs.append(np.max(np.abs(om[:5]*N - j[:5]*np.pi/L)))
    report(f"{name}: omega_j/a -> j pi/L for j<=5 (errors {', '.join(f'{e:.1e}' for e in errs)})",
           all(errs[k+1] < errs[k]/20 for k in range(3)) and errs[-1] < 1e-5)  # O(a^2): factor ~100 per tenfold refinement
    # 2. F -> exp(d B_L)
    for d in (1, 2):
        Fs = []
        for i in (5, 50, 500, 5000):
            N, Nx = mesh(i); j, om, r = modes(Nx)
            Fs.append(d*np.sum(np.log1p(-r**N)))
        e = [abs(f-d*B) for f in Fs]
        report(f"{name}, d={d}: log F -> d B_L (errors {', '.join(f'{x:.1e}' for x in e)})", e[-1] < 1e-6 and e[-1] < e[0])
    # 3. matrix elements of k-th power of V0 between coherent vectors with finite support (d=2 components)
    d = 2; S = 4
    for t in (1/math.sqrt(2), math.e/3):
        u = rng.normal(size=(S, d)); v = rng.normal(size=(S, d))
        nu = np.arange(1, S+1)*np.pi/L
        lim = math.exp(t*d*B + np.sum(u*v*np.exp(-t*nu)[:, None]))
        e = []
        for i in (5, 50, 500, 5000):
            N, Nx = mesh(i); j, om, r = modes(Nx)
            k = math.floor(t*N)+1
            logF = d*np.sum(np.log1p(-r**N))
            val = math.exp(k/N*logF + np.sum(u*v*(r[:S]**k)[:, None]))
            e.append(abs(val/lim-1))
        report(f"{name}, t={t:.4f}, d=2: <C(u),V0^k C(v)> -> exp(t d B_L + sum u v e^(-t nu)) (rel errs {', '.join(f'{x:.1e}' for x in e)})",
               e[-1] < 1e-3 and e[-1] < e[0])

# 4. topology: diagonal multipliers on the common occupation space (d=1).
#    lattice at mesh i: m_i(k,n) = F^{k/N} prod r_j^{k n_j} if supp n within the Nx-1 modes, else 0 (lifted e o V0 o p).
#    limit: M_t(n) = e^{t B_L} e^{-t sum nu_j n_j}. Operator-norm distance = sup_n |m_i - M_t|.
def partitions_upto(E):
    """all occupations n (as dict j->n_j) with sum_j j n_j <= E"""
    out = []
    def rec(j, rem, cur):
        if j > E:
            out.append(dict(cur)); return
        for c in range(0, rem//j+1):
            if c: cur[j] = c
            rec(j+1, rem-c*j, cur)
            if c: del cur[j]
    rec(1, E, {})
    return out
E = 26
occ = partitions_upto(E)
L, mesh = schedules["L=3/2"]
B = B_direct(L)
def sup_dist(i, k, t):
    N, Nx = mesh(i); j, om, r = modes(Nx)
    logF = np.sum(np.log1p(-r**N))
    best = 0.0
    for n in occ:
        Mt = math.exp(t*B - t*sum(c*jj*math.pi/L for jj, c in n.items()))
        if max(n.keys(), default=0) <= Nx-1:
            m = math.exp(k/N*logF + sum(c*k*(-om[jj-1]) for jj, c in n.items()))
        else:
            m = 0.0
        best = max(best, abs(m-Mt))
    # tail E(n) > E: both multipliers <= exp(-(k/N) E / L) (book bound m <= exp(-k a E(n)/L), and nu_j >= j/L)
    tail = math.exp(-min(k/N, t)*(E+1)/L)
    return best, tail
t = 1/math.sqrt(2)
ds = []
for i in (2, 10, 40, 160):
    N, Nx = mesh(i)
    s, tail = sup_dist(i, math.floor(t*N)+1, t)
    ds.append(max(s, tail))
report(f"positive time t={t:.4f}: sup_n |m_i(k,n) - M_t(n)| (incl. occupations outside the slice, tail bound E>{E}) -> 0: "
       + ", ".join(f"{x:.2e}" for x in ds), ds[-1] < ds[0]/10 and ds[-1] < 2e-2)  # not monotone: k=floor(tN)+1 rounding
# at zero: k_i = 1 (k a -> 0). Norm distance to the identity stays >= 1 - F^{a} r_{Nx-1}^{n} ... -> close to 1 (and =1 off slice).
zs = []
for i in (2, 10, 40, 160):
    N, Nx = mesh(i); j, om, r = modes(Nx)
    zs.append(1.0)   # any occupation outside the slice has lattice multiplier 0 and limit multiplier 1 (t=0)
    # inside the slice: top mode with occupation 3
    logF = np.sum(np.log1p(-r**N))
    zs[-1] = max(zs[-1], 1-math.exp(logF/N - 3*om[-1]))
report("t=0, k=1: operator-norm distance of V0 (lifted) to identity stays >= 1, so no norm convergence at zero (book claims only strong)",
       min(zs) >= 1-1e-15)
# strong at zero on coherent vectors: ||V0^k C(v) - C(v)||^2 -> 0 when k a -> 0
v = rng.normal(size=5)
st = []
for i in (2, 10, 40, 160, 640, 2560, 10240):
    N, Nx = mesh(i); j, om, r = modes(Nx)
    k = max(1, int(math.sqrt(N)))          # k a = N^{-1/2} -> 0
    logF = np.sum(np.log1p(-r**N))
    rk = r[:5]**k
    val = math.exp(2*k/N*logF + np.sum(v*v*rk*rk)) - 2*math.exp(k/N*logF + np.sum(v*v*rk)) + math.exp(np.sum(v*v))
    st.append(val)
report("t=0 strong: ||V0^k C(v) - C(v)||^2 -> 0 for k a = N^{-1/2} -> 0: " + ", ".join(f"{x:.2e}" for x in st),
       st[-1] < 1e-1 and all(st[q+1] < st[q] for q in range(len(st)-1)))  # rate ~ k a = N^{-1/2}, slow by design
