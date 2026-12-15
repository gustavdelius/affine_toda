#!/usr/bin/env python3
"""Check FreeHeat/FockTrace: Tr K^N = rho(K)^N prod_j (1 - r_j^N)^{-1} (Fock trace, so trace_bound holds with equality),
r_j + 1/r_j = 2 + gap_j^2, gap_j^2 = 4 sin^2(pi (j+1)/(2(W+2))) the Dirichlet eigenvalues; partition_bound
prod (1-r_j^N)^{-1} <= exp(e^{-P/L}/(1-e^{-P/L})^2) with N a = P, (W+2) a = L; share bounds exp(-cost) <= rho^N/TrK^N <= 1."""
import math
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
def lap(N, Ws):
    rows = []
    idx = lambda t, i: t * Ws + i
    for t in range(N):
        for i in range(Ws):
            r = np.zeros(N * Ws); r[idx((t + 1) % N, i)] += 1; r[idx(t, i)] -= 1; rows.append(r)
        r = np.zeros(N * Ws); r[idx(t, 0)] = 1; rows.append(r)
        for i in range(1, Ws):
            r = np.zeros(N * Ws); r[idx(t, i)] = 1; r[idx(t, i - 1)] = -1; rows.append(r)
        r = np.zeros(N * Ws); r[idx(t, Ws - 1)] = 1; rows.append(r)
    D = np.array(rows); return D.T @ D
ok = True
for Ws, nq in ((1, 80), (2, 22)):
    Cs = np.linalg.inv(lap(1, Ws))
    x1, w1 = hermegauss(nq); w1 /= math.sqrt(2 * math.pi)
    g = np.meshgrid(*([x1] * Ws), indexing="ij"); wg = np.meshgrid(*([w1] * Ws), indexing="ij")
    xi = np.stack([a.ravel() for a in g], 1); w = np.prod(np.stack([a.ravel() for a in wg], 1), 1)
    x = xi @ np.linalg.cholesky(Cs).T; sw = np.sqrt(w)
    Km = sw[:, None] * np.exp(-0.5 * ((x[:, None] - x[None]) ** 2).sum(-1)) * sw[None]
    rho = np.linalg.eigvalsh(Km)[-1]
    gap2 = np.array([4 * math.sin(math.pi * (j + 1) / (2 * (Ws + 1))) ** 2 for j in range(Ws)])
    r = np.array([((2 + g2) - math.sqrt((2 + g2) ** 2 - 4)) / 2 for g2 in gap2])
    for N in (1, 2, 3, 5):
        trK = np.linalg.det(lap(1, Ws)) ** (N / 2) / math.sqrt(np.linalg.det(lap(N, Ws)))
        fock = rho ** N * np.prod(1 / (1 - r ** N))
        P = math.sqrt(2); a = P / N; L = (Ws + 1) * a; qq = math.exp(-P / L)
        cost = qq / (1 - qq) ** 2
        c = abs(fock / trK - 1) < 1e-9 and np.prod(1 / (1 - r ** N)) <= math.exp(cost) and math.exp(-cost) <= rho ** N / trK <= 1
        ok &= c
        print("PASS" if c else "FAIL", f"Ws={Ws} N={N}: TrK^N={trK:.12f} rho^N prod(1-r^N)^-1={fock:.12f}; share={rho**N/trK:.6f} >= exp(-cost)={math.exp(-cost):.6f}")
print("ALL PASS" if ok else "SOME FAIL")
