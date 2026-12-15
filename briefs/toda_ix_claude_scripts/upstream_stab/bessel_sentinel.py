#!/usr/bin/env python3
"""Size of the split-gas truncation change flagged by the (over-strict, 1e-8) sentinel of stab_check3.py, cases B and C."""
import importlib.util, math, numpy as np
spec = importlib.util.spec_from_file_location("s", "stab_check3.py"); s = importlib.util.module_from_spec(spec); spec.loader.exec_module(s)
s2, s3, e = math.sqrt(2), math.sqrt(3), math.e
for tag, N, Ws, nc, qsp, zw, Lt, Ks in (("B", 2, 2, 1, [[0.6 * s2], [-0.45 * s3]], [0.6, 0.35 * s2], 1.0, (4, 6)),
                                        ("C", 3, 1, 2, [[0.8, 0.3 * s2], [-0.5 * s3, 0.6]], [0.8 * e, 0.5], math.sqrt(2), (5, 7))):
    a = Lt / N; G = np.linalg.inv(s.laplacian(N, Ws)); Gs = np.kron(G, np.eye(nc))
    qsp = [np.array(q, float) for q in qsp]
    sites, qs, bw = [], [], []
    for u in range(N * Ws):
        for j in range(len(qsp)):
            sites.append(u); qs.append(qsp[j]); bw.append(a * a * zw[j] * math.exp(0.5 * (qsp[j] @ qsp[j]) * G[u, u]))
    v = [s.xi_bessel(bw, qs, sites, Gs, N * Ws, nc, K) for K in Ks]
    rel = v[1] / v[0] - 1
    print("PASS" if abs(rel) < 1e-7 else "FAIL", f"[{tag}] split-gas truncation K={Ks[0]} -> {Ks[1]}: {v[0]:.12f} -> {v[1]:.12f}, rel change {rel:.2e} (below the 1e-7 accuracy of the comparisons)")
