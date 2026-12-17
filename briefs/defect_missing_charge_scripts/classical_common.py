"""Classical a_3^(1) defect at imaginary coupling, written from the book's definitions (ch. 39 and 40):
  eq-defect-conditions, eq-d-matrix (D = 2 sum_i (lambda_i - lambda_{i+1}) lambda_i^T, E = F = 1 - D),
  eq-defect-potential (B_d = (m/b^2) sum_j [sigma (f_j - 1) + sigma^-1 (g_j - 1)], f_j = e^{b alpha_j.(D^T phi + D psi)/2},
  g_j = e^{b alpha_j.D(phi - psi)/2}, b = i beta, sigma = e^{-theta_d}); type I_+: (D, E) -> (-D, -E) in the kinetic terms and
  sigma <-> 1/sigma in B_d, D unchanged in f_j, g_j;
  Hirota fields phi = (i/beta) sum_j alpha_j ln tau_j (eq-hirota-ansatz, alpha^2 = 2), solitons eq-an-soliton, eq-n-soliton,
  eq-interaction-coefficient.  beta = m = 1 throughout.  Indices 0..3, alpha_j = e_j - e_{j+1} cyclically (book labels:
  alpha_0 = e_h - e_1), as in lam2_common.
A configuration is a list of terms (c, k, [(mass, theta), ...]): tau_j = sum c omega^{j k} exp(sum mass (x cosh theta - t sinh theta)).
"""
import numpy as np

H = 4
W4 = np.exp(2j*np.pi/H)                       # the root of unity omega of Part III
I4 = np.eye(H)
ALPHA = [I4[(j - 1) % H] - I4[j % H] for j in range(H)]
ONE = np.ones(H)
LAMF = [np.zeros(H)] + [I4[:i].sum(0) - i/H*ONE for i in range(1, H)] + [np.zeros(H)]   # lambda_0..lambda_h (lambda_0 = lambda_h = 0)
D = 2*sum(np.outer(LAMF[i] - LAMF[i + 1], LAMF[i]) for i in range(1, H))
E = np.eye(H) - D
P0 = np.eye(H) - np.outer(ONE, ONE)/H          # projector on the hyperplane sum = 0


def mass(a):
    return 2*np.sin(np.pi*a/H)


def soliton(a, theta, xi=0.0):
    """tau_j = 1 + omega^{j a} e^{m_a(x cosh theta - t sinh theta) + xi}."""
    return [(1.0, 0, []), (np.exp(xi), a, [(mass(a), theta)])]


def A_int(a, b, th):
    return (np.cosh(th) - np.cos(np.pi*(a - b)/H))/(np.cosh(th) - np.cos(np.pi*(a + b)/H))


def z_delay(a, u):
    """eq-an-defect-delay: z_a(u) = (e^{-u} - i e^{i gamma_a})/(e^{-u} - i e^{-i gamma_a})."""
    g = np.pi*a/H
    return (np.exp(-u) - 1j*np.exp(1j*g))/(np.exp(-u) - 1j*np.exp(-1j*g))


def tau_eval(conf, x, t):
    """Arrays tau[j], dtau_x[j], dtau_t[j], j = 0..3."""
    tau = np.zeros(H, complex); tx = np.zeros(H, complex); tt = np.zeros(H, complex)
    for c, k, exps in conf:
        ex = sum(m*(x*np.cosh(th) - t*np.sinh(th)) for m, th in exps) if exps else 0.0
        dx = sum(m*np.cosh(th) for m, th in exps) if exps else 0.0
        dt = sum(-m*np.sinh(th) for m, th in exps) if exps else 0.0
        val = c*np.exp(ex)
        for j in range(H):
            w = W4**(j*k)
            tau[j] += w*val; tx[j] += w*val*dx; tt[j] += w*val*dt
    return tau, tx, tt


# integer exponent matrices: f_j = prod_k tau_k^{-CF[j,k]} tau'_k^{-CFp[j,k]} * const,  g_j similarly
def _intmat(M):
    R = np.rint(M)
    assert np.abs(M - R).max() < 1e-12
    return R.astype(int)


CF = _intmat(np.array([[ALPHA[j] @ D.T @ ALPHA[k]/2 for k in range(H)] for j in range(H)]))   # from b phi = -sum alpha_k ln tau_k
CFp = _intmat(np.array([[ALPHA[j] @ D @ ALPHA[k]/2 for k in range(H)] for j in range(H)]))
CG = _intmat(np.array([[ALPHA[j] @ D @ ALPHA[k]/2 for k in range(H)] for j in range(H)]))


def fields(conf, cvec, x, t):
    """phi, d_x phi, d_t phi (vectors in R^h, projected), with phi = i sum_j alpha_j ln tau_j + cvec (beta = 1)."""
    tau, tx, tt = tau_eval(conf, x, t)
    dx = 1j*sum(ALPHA[j]*tx[j]/tau[j] for j in range(H))
    dt = 1j*sum(ALPHA[j]*tt[j]/tau[j] for j in range(H))
    return tau, P0 @ dx, P0 @ dt


def residual(conf_l, conf_r, jump, theta_d, x, t, kind='-'):
    """Residual of the type-I_kind defect conditions for phi = conf_l (on the left) and psi = conf_r + 2 pi jump (on the right),
    evaluated at the point (x, t) (a Baecklund pair satisfies them at every x).  jump: a vector of R^h (a weight for a jump of
    class p).  Returns max |residual| / scale."""
    b = 1j
    sigma = np.exp(-theta_d)
    if kind == '+':
        sigma = 1/sigma
    tl, phx, pht = fields(conf_l, None, x, t)
    tr, psx, pst = fields(conf_r, None, x, t)
    # b phi = -sum_k alpha_k ln tau_k ;  b psi = -sum_k alpha_k ln tau'_k + 2 pi i jump
    cj = 2j*np.pi*np.asarray(jump, float)
    f = np.zeros(H, complex); g = np.zeros(H, complex)
    for j in range(H):
        f[j] = np.prod(tl**(-CF[j])*tr**(-CFp[j]))*np.exp(ALPHA[j] @ D @ cj/2)
        g[j] = np.prod(tl**(-CG[j])*tr**(CG[j]))*np.exp(-ALPHA[j] @ D @ cj/2)
    gphi = (1/b**2)*sum(sigma*f[j]*(b/2)*(D @ ALPHA[j]) + (1/sigma)*g[j]*(b/2)*(D.T @ ALPHA[j]) for j in range(H))
    gpsi = (1/b**2)*sum(sigma*f[j]*(b/2)*(D.T @ ALPHA[j]) - (1/sigma)*g[j]*(b/2)*(D.T @ ALPHA[j]) for j in range(H))
    s = 1 if kind == '-' else -1
    R1 = phx - s*(E @ pht) - s*(D @ pst) + gphi
    R2 = psx - s*(D.T @ pht) + s*(E @ pst) - gpsi
    scale = max(1.0, np.abs(phx).max(), np.abs(psx).max(), np.abs(gphi).max(), np.abs(gpsi).max())
    return max(np.abs(P0 @ R1).max(), np.abs(P0 @ R2).max())/scale


def max_residual(conf_l, conf_r, jump, theta_d, kind='-', pts=None):
    if pts is None:
        pts = [(-1.3, -0.7), (0.0, 0.0), (0.4, 1.1), (1.7, -0.2), (-0.6, 2.3), (2.2, 0.9)]
    return max(residual(conf_l, conf_r, jump, theta_d, x, t, kind) for x, t in pts)


def scale_conf(conf, a_scale):
    """Multiply the exponential of every term by a_scale^{number of factors} (used for E -> z E of a one-soliton)."""
    return [(c*(a_scale**len(ex)), k, ex) for c, k, ex in conf]


def charge(conf, t, xr=(-30.0, 30.0), n=60001):
    """Topological charge -(1/2 pi) sum_j alpha_j Delta arg tau_j along real x at time t (continuation by unwrapping), and the
    minimum over x of min_j |tau_j| / max_j |tau_j| (a regularity indicator)."""
    xs = np.linspace(*xr, n)
    taus = np.array([tau_eval(conf, x, t)[0] for x in xs])           # (n, H)
    dargs = np.array([np.unwrap(np.angle(taus[:, j]))[-1] - np.unwrap(np.angle(taus[:, j]))[0] for j in range(H)])
    ch = -sum(ALPHA[j]*dargs[j] for j in range(H))/(2*np.pi)
    reg = (np.abs(taus).min(1)/np.abs(taus).max(1)).min()
    return ch, reg


LAM2_WEIGHTS = {'%d%d' % (a + 1, b + 1): I4[a] + I4[b] - 0.5*ONE for a in range(H) for b in range(a + 1, H)}


def name_weight(ch, tol=1e-6):
    """Name the Lambda^2 weight equal to ch modulo the root lattice?  No: exactly (up to the multiple of (1,..,1))."""
    v = ch - ch.mean()
    for nm, w in LAM2_WEIGHTS.items():
        if np.abs(v - w).max() < tol:
            return nm
    return None


def jump_class(lam):
    """Class p of a weight lam (vector in R^h): a shift psi -> psi + 2 pi lam multiplies every f_j by omega^{-p}."""
    ph = np.array([np.exp(1j*np.pi*(ALPHA[j] @ D @ lam)) for j in range(H)])
    assert np.allclose(ph, ph[0])
    p = int(np.rint(-np.angle(ph[0])/(2*np.pi/H))) % H
    assert abs(ph[0] - W4**(-p)) < 1e-12
    return p


def tau_eval2(conf, x, t):
    """tau, tau_x, tau_t, tau_xx, tau_tt."""
    tau = np.zeros(H, complex); tx = np.zeros(H, complex); tt = np.zeros(H, complex)
    txx = np.zeros(H, complex); ttt = np.zeros(H, complex)
    for c, k, exps in conf:
        ex = sum(m*(x*np.cosh(th) - t*np.sinh(th)) for m, th in exps) if exps else 0.0
        kx = sum(m*np.cosh(th) for m, th in exps) if exps else 0.0
        kt = sum(-m*np.sinh(th) for m, th in exps) if exps else 0.0
        val = c*np.exp(ex)
        for j in range(H):
            w = W4**(j*k)*val
            tau[j] += w; tx[j] += w*kx; tt[j] += w*kt; txx[j] += w*kx**2; ttt[j] += w*kt**2
    return tau, tx, tt, txx, ttt


def hirota_residual(conf, pts=((0.3, -0.2), (-1.1, 0.7), (1.4, 1.9), (-0.2, -2.5))):
    """a_3^(1) Hirota equations (m = 1): tau tau_xx - tau_x^2 - (tau tau_tt - tau_t^2) = tau_j^2 - tau_{j-1} tau_{j+1}."""
    res = 0
    for x, t in pts:
        tau, tx, tt, txx, ttt = tau_eval2(conf, x, t)
        for j in range(H):
            lhs = tau[j]*txx[j] - tx[j]**2 - (tau[j]*ttt[j] - tt[j]**2)
            rhs = tau[j]**2 - tau[(j - 1) % H]*tau[(j + 1) % H]
            res = max(res, abs(lhs - rhs)/max(1.0, abs(tau[j])**2))
    return res
