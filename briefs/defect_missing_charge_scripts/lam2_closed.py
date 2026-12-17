"""T_lam2_closed, copied verbatim from briefs/defect_missing_charge_scripts/step1_lam2_transmission.py (closed form (1b) of the
step 1-2 report), so that importing it does not run the step-1 checks."""
import numpy as np
from lam2_common import *


def T_lam2_closed(p, theta, hop=1.0):
    """Closed form of M_{Lambda^2} (type I_-), in the basis phi_S of lam2_basis (coefficient 1 on v_a v_b, a < b).
    Cyclic basis: opp_c = v_c v_{c+2} + v_{c+2} v_c, adj_c = v_c v_{c+1} + e^{-i pi omega/2} v_{c+1} v_c (indices mod 4);
    t_i = q^{-(N+s)_i}, N = Q - wt(input):
      opp_c -> t_c t_{c+2} opp_c + X e^{i pi omega/4} (t_{c+2} adj_{c+2} + t_c adj_c) + X^2 opp_{c-1},
      adj_c -> t_c t_{c+1} adj_c + X e^{-i pi omega/4} t_{c+1} opp_{c-1} + X^2 adj_{c-1}.
    hop multiplies the one-hop entries (control)."""
    X = p.X(theta); om = p.omega
    ph = np.exp(1j*np.pi*om/4)
    def idx(S):
        return PAIR_INDEX[tuple(sorted(x % H for x in S))]
    d = np.ones(6, complex); d[idx((0, 3))] = np.exp(-1j*np.pi*om/2)   # adj_3 = d * phi_(0,3)
    def block(Q):
        Bc = np.zeros((6, 6), complex)
        for c in range(H):
            # adjacent pair {c, c+1}
            S = (c, (c + 1) % H); a = idx(S); N = Q - I4[S[0]] - I4[S[1]]; t = p.qp(-(N + p.s))
            Bc[a, a] += t[c]*t[(c + 1) % H]
            Bc[idx(((c - 1) % H, (c + 1) % H)), a] += hop*X/ph*t[(c + 1) % H]
            Bc[idx(((c - 1) % H, c)), a] += X**2
        for c in (0, 1):
            S = (c, c + 2); a = idx(S); N = Q - I4[S[0]] - I4[S[1]]; t = p.qp(-(N + p.s))
            Bc[a, a] += t[c]*t[c + 2]
            Bc[idx(((c + 2) % H, (c + 3) % H)), a] += hop*X*ph*t[c + 2]
            Bc[idx((c, c + 1)), a] += hop*X*ph*t[c]
            Bc[idx(((c - 1) % H, (c + 1) % H)), a] += X**2
        return (d[:, None]*Bc)/d[None, :]
    return block
