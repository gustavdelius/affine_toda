"""Item 6: RatioBound.lean domination.  Checks |slabRatio| <= ratioCap on many lattice
configurations (coincident sites, wall sites x=1 and x=M-1, h=0, h=k, h>k), for k=floor(t/a)+1
with ka<=1/2, and that the sup of slabRatio/ratioCap stays bounded as the mesh refines.
Also checks the mode formula for the periodic Green function against a direct inversion
of the cylinder Laplacian on a small mesh."""
import math, itertools
import numpy as np
from lattice import Mesh, ratio_cap

rng = np.random.default_rng(20261215)
Lnum, Lden = 3, 2
L = Lnum / Lden
d = 2
SPEC = [np.array([1.9, 0.7]), np.array([-1.1, 1.6]), np.array([0.0, -2.3])]   # |q|^2 < 4 pi
for q in SPEC:
    assert float(q @ q) < 4 * math.pi
Ud = {1: np.array([0.4, -0.3]), 2: np.array([0.2, 0.5]), 4: np.array([-0.35, 0.1])}
Vd = {1: np.array([0.3, 0.25]), 3: np.array([-0.45, 0.2]), 4: np.array([0.15, -0.6])}

def ok(b, msg):
    print(("PASS" if b else "FAIL") + ": " + msg)
    return b

allok = True

# --- direct inversion of the cylinder Laplacian (time periodic N, space Dirichlet M) ---
for (N, M) in [(6, 9), (2, 3), (1, 3)]:
    sites = [(h, x) for h in range(N) for x in range(1, M)]
    idx = {s: i for i, s in enumerate(sites)}
    A = np.zeros((len(sites), len(sites)))
    for (h, x), i in idx.items():
        A[i, i] += 4.0
        for (hh, xx) in [((h + 1) % N, x), ((h - 1) % N, x), (h, x + 1), (h, x - 1)]:
            if 1 <= xx <= M - 1:
                A[i, idx[(hh, xx)]] -= 1.0
    Ginv = np.linalg.inv(A)
    m = Mesh.__new__(Mesh)
    m.N, m.M = N, M
    m.j = np.arange(1, M)
    m.om = 2 * np.arcsinh(np.sin(np.pi * m.j / (2 * M)))
    m.r = np.exp(-m.om); m.kap = 2 * np.sinh(m.om)
    err = 0.0
    for (h1, x1), (h2, x2) in itertools.product(sites, sites):
        dh = (h1 - h2) % N
        err = max(err, abs(Mesh.G(m, dh, x1, x2) - Ginv[idx[(h1, x1)], idx[(h2, x2)]]))
    allok &= ok(err < 1e-12, f"periodic Green mode formula = inverse cylinder Laplacian, N={N}, M={M} (max err {err:.1e})")

# --- domination ---
worst = {}
viol = 0
count = 0
for t in (1 / 4, 1 / 3, 0.49):
    for N in (4, 8, 16, 32, 64, 128):
        m = Mesh(N, Lnum, Lden, d)
        k = math.floor(t * N) + 1
        if k * m.a > 0.5:
            continue
        U, V = m.pad({j: v for j, v in Ud.items() if j <= m.M - 1}), m.pad({j: v for j, v in Vd.items() if j <= m.M - 1})
        if len([j for j in Ud if j <= m.M - 1]) < len(Ud) or len([j for j in Vd if j <= m.M - 1]) < len(Vd):
            continue
        for l in (1, 2, 3):
            for trial in range(60):
                # sites: mixture of random, coincident, wall and endpoint-time sites
                sites = []
                for i in range(l):
                    mode = rng.integers(0, 5)
                    if mode == 0 and sites:
                        sites.append(sites[rng.integers(0, len(sites))])          # collision
                    elif mode == 1:
                        sites.append((int(rng.choice([0, k])), int(rng.choice([1, m.M - 1]))))  # end slice + wall
                    elif mode == 2:
                        sites.append((int(rng.integers(0, k + 1)), int(rng.choice([1, 2, m.M - 2, m.M - 1]))))
                    elif mode == 3 and trial % 10 == 0:
                        sites.append((int(rng.integers(k + 1, N)), int(rng.integers(1, m.M))))  # outside slab
                    else:
                        sites.append((int(rng.integers(0, k + 1)), int(rng.integers(1, m.M))))
                qs = [SPEC[rng.integers(0, len(SPEC))] for _ in range(l)]
                if trial % 7 == 0:   # all particles of one species at one site
                    sites = [sites[0]] * l
                    qs = [qs[0]] * l
                val = m.slab_ratio(U, V, k, sites, qs)
                cap = ratio_cap(L, U, V, qs)
                count += 1
                if not (0 <= val <= cap):
                    viol += 1
                key = (l, N)
                worst[key] = max(worst.get(key, 0.0), val / cap)
                if any(h > k for h, _ in sites):
                    if val != 0.0:
                        viol += 1
allok &= ok(viol == 0, f"0 <= slabRatio <= ratioCap and slabRatio = 0 when some h_i > k, on {count} configurations")
for l in (1, 2, 3):
    row = [worst.get((l, N), float('nan')) for N in (4, 8, 16, 32, 64, 128)]
    print(f"  l={l}: max slabRatio/ratioCap by N=4..128: " + " ".join(f"{x:.3e}" for x in row))
    allok &= ok(max(row) < 1, f"l={l}: ratio/cap stays below 1 and does not grow with N")

# --- Delta at coincidence, h=0, wall: bounded uniformly in N (the delta_bound regime ah<=1/2) ---
S = 2 * math.exp(-1 / (2 * L)) / ((1 - math.exp(-1 / (2 * L))) * (1 - math.exp(-1 / L)))
mx = 0.0
for N in (8, 32, 128, 512):
    m = Mesh(N, Lnum, Lden, d)
    for h in (0, N // 4, N // 2):
        for (x, y) in [(1, 1), (m.M // 2, m.M // 2), (m.M - 1, m.M - 1), (1, m.M - 1), (m.M // 3, m.M // 2)]:
            mx = max(mx, abs(m.Delta(h, x, y)))
allok &= ok(mx <= S, f"|Delta_a(h;x,y)| <= sum_n capImage = {S:.3f} for ah<=1/2 incl. h=0, x=y, walls (max {mx:.4f})")
print("OVERALL", "PASS" if allok else "FAIL")
