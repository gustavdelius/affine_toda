"""Check 5: the Wick substitution of ImageWick.wick_open / the book display, with two and three
distinct particles at one site, G from inverting the Lean Laplacian, the open contraction from
shift vectors in an explicitly constructed orthonormal sine basis, Delta from the closed form."""
import numpy as np
from common import *
rng = np.random.default_rng(12345)

def shifts(M, x, q):
    j, om, r, kap = modes(M)
    B = np.array([[np.sqrt(2/M)*np.sin(np.pi*jj*xx/M) for xx in range(1, M)] for jj in j])
    assert np.allclose(B @ B.T, np.eye(M-1))
    # row charge q (d components) at site x: B applied to delta_x (x) q, divided by sqrt(kappa)
    return (B[:, x-1][:, None]*q[None, :])/np.sqrt(kap)[:, None], r

def run(N, M, sites, qs, label):
    Gm, Lap, idx = green_matrix(N, M)
    l = len(sites)
    Gz = lambda zi, zj: Gm[idx(*zi), idx(*zj)]
    P = []; r = None
    for (h, x), q in zip(sites, qs):
        p, r = shifts(M, x, q); P.append(p)
    open_e = sum(np.sum(P[i]*(r[:, None]**abs(sites[i][0]-sites[j][0]))*P[j]) for i in range(l) for j in range(l))
    lhs = sum(Gz(sites[i], sites[i])*qs[i]@qs[i]/2 for i in range(l)) - open_e/2
    inter = -0.5*sum(Gz(sites[i], sites[j])*qs[i]@qs[j] for i in range(l) for j in range(l) if i != j)
    image = 0.5*sum(Delta_book(N, M, abs(sites[i][0]-sites[j][0]), sites[i][1], sites[j][1])*qs[i]@qs[j]
                    for i in range(l) for j in range(l))
    rhs = inter + image
    # wrong bookkeeping: erase pairs at equal sites instead of equal indices
    inter_site = -0.5*sum(Gz(sites[i], sites[j])*qs[i]@qs[j] for i in range(l) for j in range(l) if sites[i] != sites[j])
    image_site = 0.5*sum(Delta_book(N, M, abs(sites[i][0]-sites[j][0]), sites[i][1], sites[j][1])*qs[i]@qs[j]
                         for i in range(l) for j in range(l) if sites[i] != sites[j] or i == j)
    report(f"{label}: log LHS = log RHS (index-erased)", abs(lhs - rhs) < 1e-10, f"lhs {lhs:.6f} rhs {rhs:.6f}")
    print(f"INFO {label}: site-erased bookkeeping would give {inter_site+image_site:.6f} (differs by {inter_site+image_site-lhs:+.4f})")
    # bound of imageLog when all a h_ij <= 1/2
    if all(abs(si[0]-sj[0])/N <= 0.5 for si in sites for sj in sites):
        L = M/N
        S = 2*np.exp(-1/(2*L))/((1-np.exp(-1/(2*L)))*(1-np.exp(-1/L)))
        bnd = 0.5*sum(S*abs(qs[i]@qs[j]) for i in range(l) for j in range(l))
        report(f"{label}: |imageLog| <= (1/2) sum_ij S |q_i.q_j|", abs(image) <= bnd, f"{abs(image):.4f} <= {bnd:.4f}")

q = lambda: rng.normal(size=2)
run(2, 3, [(0, 1), (0, 1), (1, 2)], [q(), q(), q()], "N=2 M=3, two particles at one site")
run(1, 4, [(0, 2), (0, 2), (0, 2), (0, 3)], [q(), q(), q(), q()], "N=1 M=4, three particles at one site")
run(6, 5, [(0, 1), (2, 3), (2, 3), (3, 4), (0, 1)], [q(), q(), q(), q(), q()], "N=6 M=5, two coincident pairs")
run(8, 6, [(0, 2), (4, 5), (4, 5), (6, 1)], [q(), q(), q(), q()], "N=8 M=6, separation 6 > N/2 (no bound claimed)")
