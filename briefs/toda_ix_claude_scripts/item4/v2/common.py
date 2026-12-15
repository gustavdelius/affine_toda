"""Independent re-implementation of the cylinder lattice from the Lean definitions
(Cylinder.lean: gradient, laplacian = gradient^T gradient, green = inverse) and of the
book's mode quantities (48-continuum-window.qmd, sec 'The covariance on the time interval').
Book indices: time rows h = 0..N-1 (periodic), interior sites x = 1..M-1, modes j = 1..M-1.
"""
import numpy as np

def gradient(N, M):
    """Rows: temporal edge per site (t,i): f(t+1 mod N,i)-f(t,i); spatial edge per site
    (t,i): f(t,i)-f(t,i-1) with f(t,0)=0 (left wall); right wall per t: f(t,M-1)."""
    n_int = M - 1
    idx = lambda t, x: t * n_int + (x - 1)       # x = 1..M-1
    rows = []
    for t in range(N):
        for x in range(1, M):
            v = np.zeros(N * n_int); v[idx((t + 1) % N, x)] += 1; v[idx(t, x)] -= 1
            rows.append(v)
    for t in range(N):
        for x in range(1, M):
            v = np.zeros(N * n_int); v[idx(t, x)] += 1
            if x > 1: v[idx(t, x - 1)] -= 1
            rows.append(v)
        v = np.zeros(N * n_int); v[idx(t, M - 1)] += 1; rows.append(v)
    return np.array(rows), idx

def green_matrix(N, M):
    D, idx = gradient(N, M)
    Lap = D.T @ D
    return np.linalg.inv(Lap), Lap, idx

def modes(M):
    j = np.arange(1, M)
    om = 2 * np.arcsinh(np.sin(np.pi * j / (2 * M)))
    r = np.exp(-om)
    kap = 2 * np.sinh(om)
    return j, om, r, kap

def b(M, j, x):
    return np.sqrt(2.0 / M) * np.sin(np.pi * j * x / M)

def G_book(N, M, h, x, y):
    j, om, r, kap = modes(M)
    return np.sum(b(M, j, x) * b(M, j, y) / kap * (r**h + r**(N - h)) / (1 - r**N))

def C_book(M, h, x, y):
    j, om, r, kap = modes(M)
    return np.sum(b(M, j, x) * b(M, j, y) * r**h / kap)

def Delta_book(N, M, h, x, y):
    j, om, r, kap = modes(M)
    return np.sum(b(M, j, x) * b(M, j, y) / kap * (r**(N - h) + r**(N + h)) / (1 - r**N))

def report(name, ok, extra=""):
    print(("PASS " if ok else "FAIL ") + name + ("  " + extra if extra else ""), flush=True)
