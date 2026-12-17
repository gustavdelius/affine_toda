"""Tree level of the real-coupling f_4^(1) Toda theory against the CDS particle S-matrix, and the coupling map
of the 27 soliton amplitude.

Lagrangian L = (d phi)^2/2 - (m^2/beta^2) sum_i n_i exp(beta alpha_i . phi), longest roots of squared length 2.
Tree amplitude M of a a -> a a from the quartic contact and the three cubic exchange channels, and
S_aa = 1 + i M/(4 m_a^2 sinh theta).  The normalisation is calibrated on sinh-Gordon, where it must give
CDS's B = beta^2/2pi + O(beta^4).

Checks:
  1. sinh-Gordon calibration.
  2. The f_4^(1) mass ratios are CDS's at H = H' = 12.
  3. For every particle a, the tree amplitude equals the first-order term of the CDS S_aa (expanded form,
     H = 12 + 3B) with the same B = beta^2/4pi.
  4. The 27 amplitude's lowest breather is S_22 at H_b = 2T/(w + 1/2), T = 6w + 3/2 (f4lifted.py), so
     B = -1/(w + 1/2).  With the gradation w = 4pi/beta^2 - 1 this is -beta^2/4pi + O(beta^4), the value of
     check 3 continued to imaginary coupling.
  5. The soliton fusions of that amplitude give the CDS mass ratios with H and H' exchanged, (H_s, H_b).
  6. To all orders, B = -1/(w + 1/2) is the B(beta/sqrt2) of tbl-floating-h continued to imaginary coupling.
"""
import numpy as np


def report(ok, msg):
    print(("PASS" if ok else "FAIL") + ": " + msg)


def toda_data(roots):
    roots = [np.array(r, float) for r in roots]
    Amat = np.array(roots).T
    ns = np.linalg.svd(Amat)[2][-1]
    ns = ns/ns[0]                                   # marks, n_0 = 1 for the affine root listed first
    assert np.allclose(Amat @ ns, 0) and np.all(ns > 0)
    M2 = sum(n_*np.outer(r, r) for n_, r in zip(ns, roots))
    ev, V = np.linalg.eigh(M2)
    keep = ev > 1e-9
    ev, V = ev[keep], V[:, keep]
    P = np.array([[r @ V[:, a] for a in range(len(ev))] for r in roots])
    C3 = np.einsum('i,ia,ib,ic->abc', ns, P, P, P)
    C4 = np.einsum('i,ia,ib,ic,id->abcd', ns, P, P, P, P)
    return ns, ev, C3, C4


def A_tree(ev, C3, C4, a, th):
    """S_aa = 1 + i beta^2 A(theta)/sinh(theta) at real coupling, m = 1"""
    ma2 = ev[a]
    X = np.cosh(th)
    s, t, u = 2*ma2*(1 + X), 2*ma2*(1 - X), 0.0
    M = -C4[a, a, a, a] - sum(C3[a, a, k]**2*(1/(s - ev[k]) + 1/(t - ev[k]) + 1/(u - ev[k])) for k in range(len(ev)))
    return M/(4*ma2)


def blk(x, H, th):
    return np.sinh(th/2 + 1j*np.pi*x/(2*H))/np.sinh(th/2 - 1j*np.pi*x/(2*H))


def curly(x, H, B, th):
    return blk(x - 1, H, th)*blk(x + 1, H, th)/(blk(x - 1 + B, H, th)*blk(x + 1 - B, H, th))


def sq(x, H, B, th):
    return curly(x, H, B, th)*curly(H - x, H, B, th)


eps = 1e-6
ths = (0.7 + 0.3j, 1.3 - 0.2j, -0.4 + 0.9j, 2.1 + 0.05j)

# 1. sinh-Gordon: h = 2, S = {1}
ns, ev, C3, C4 = toda_data([[-np.sqrt(2)], [np.sqrt(2)]])
k = [(1j*A_tree(ev, C3, C4, 0, th)/np.sinh(th))/((curly(1, 2, eps, th) - curly(1, 2, -eps, th))/(2*eps)) for th in ths]
report(np.allclose(k, 1/(2*np.pi), rtol=1e-6), f"sinh-Gordon calibration: B/beta^2 = {np.real(k[0]):.8f}, 1/2pi = {1/(2*np.pi):.8f}")

# 2. f_4^(1)
e = np.eye(4)
roots = [-e[0] - e[1], e[1] - e[2], e[2] - e[3], e[3], 0.5*(e[0] - e[1] - e[2] - e[3])]
ns, ev, C3, C4 = toda_data(roots)
H = Hp = 12.0
cdsm = np.array([np.sin(np.pi/H)*np.sin(2*np.pi/Hp), np.sin(3*np.pi/H)*np.sin(np.pi/Hp),
                 np.sin(2*np.pi/H)*np.sin(2*np.pi/Hp), np.sin(3*np.pi/H)*np.sin(2*np.pi/Hp)])
r = np.sqrt(ev/ev[0])
report(np.allclose(ns, [1, 2, 3, 4, 2]) and np.allclose(r, cdsm/cdsm[0]),
       f"f4 marks {np.round(ns).astype(int)}; mass ratios {np.round(r, 6)} = CDS at H = 12")

# 3. tree amplitudes against CDS (expanded form of Corrigan, Dorey and Sasaki 1993, section 4)
TAB = {1: lambda H: [1, H/3 + 1],
       2: lambda H: [1, H/3 - 3, H/3 + 1, H/3 + 3],
       3: lambda H: [1, 3, H/3 - 1, H/3 + 1, H/3 + 1, H/3 + 3],
       4: lambda H: [1, 3, 5, H/3 - 3, H/3 - 1, H/3 - 1, H/3 + 1, H/3 + 1, H/3 + 1, H/3 + 3, H/3 + 3, H/3 + 5]}


def cds(a, H, th):
    return np.prod([sq(x, H, (H - 12)/3, th) for x in TAB[a](H)])


for a in (1, 2, 3, 4):
    k = np.array([(1j*A_tree(ev, C3, C4, a - 1, th)/np.sinh(th))/((cds(a, 12 + 3*eps, th) - cds(a, 12 - 3*eps, th))/(2*eps))
                  for th in ths])
    report(np.allclose(k, 1/(4*np.pi), rtol=1e-6),
           f"S_{a}{a}: Lagrangian tree term = CDS first-order term with B/beta^2 = {k.real.mean():.8f} (1/4pi = {1/(4*np.pi):.8f})")

# 4. coupling map of the 27 amplitude: B = (H_b - 12)/3 with H_b = 2T/(w + 1/2)
for beta2 in (1e-2, 1e-3, 1e-4):
    w = 4*np.pi/beta2 - 1
    T = 6*w + 1.5
    B = (2*T/(w + 0.5) - 12)/3
    rel = abs(B/(-beta2/(4*np.pi)) - 1)
    report(abs(B + 1/(w + 0.5)) < 1e-12 and rel < beta2,
           f"beta^2 = {beta2:g}: B = {B:.10f} = -1/(w+1/2); B/(-beta^2/4pi) - 1 = {rel:.1e} = O(beta^2)")

# 5. soliton masses of the 27 amplitude: 27 + 27 -> 378 at t = w and 27 + 27 -> 79 at t = 3w + 1/2 give
#    M_378/M_27 = 2cos(pi w/2T), M_79/M_27 = 2cos(pi(3w + 1/2)/2T).  These are CDS's m_3/m_1 and m_2/m_1 with
#    H and H' exchanged: (H, H') = (H_s, H_b), H_s = 2T/w, H_b = 2T/(w + 1/2), and 1/H_s + 1/H_b = 1/6.
def cds_m(H, Hp):
    return np.array([np.sin(np.pi/H)*np.sin(2*np.pi/Hp), np.sin(3*np.pi/H)*np.sin(np.pi/Hp),
                     np.sin(2*np.pi/H)*np.sin(2*np.pi/Hp), np.sin(3*np.pi/H)*np.sin(2*np.pi/Hp)])


for w in (np.sqrt(7), np.e, 7.1):
    T = 6*w + 1.5
    Hs, Hb = 2*T/w, 2*T/(w + 0.5)
    m = cds_m(Hs, Hb)
    r79, r378 = 2*np.cos(np.pi*(3*w + 0.5)/(2*T)), 2*np.cos(np.pi*w/(2*T))
    report(abs(1/Hs + 1/Hb - 1/6) < 1e-14 and abs(r79 - m[1]/m[0]) < 1e-12 and abs(r378 - m[2]/m[0]) < 1e-12,
           f"w = {w:.4f}: M_79/M_27 = {r79:.12f}, M_378/M_27 = {r378:.12f} = CDS m_2/m_1, m_3/m_1 at (H_s, H_b)")

# 6. all orders: B(x) = (x^2/2pi)/(1 + x^2/4pi) of eq-b-of-beta at x^2 = -beta^2/2 (B(beta/sqrt2) of tbl-floating-h,
#    continued to imaginary coupling) equals -1/(w + 1/2) with w = 4pi/beta^2 - 1.
for beta2 in (0.3, 1.7, 5.0):
    x2 = -beta2/2
    Bfun = (x2/(2*np.pi))/(1 + x2/(4*np.pi))
    w = 4*np.pi/beta2 - 1
    report(abs(Bfun + 1/(w + 0.5)) < 1e-14, f"beta^2 = {beta2}: B(i beta/sqrt2) = {Bfun:.14f} = -1/(w + 1/2)")
