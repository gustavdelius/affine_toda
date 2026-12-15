"""Check 3: the per-mode image bound for 0 <= a h <= 1/2, its sum, uniformity in N, M,
and what fails without a h <= 1/2."""
import numpy as np
from common import *

def cap(L, j):          # book: 2 e^{-j/(2L)} / (1 - e^{-1/L}),  j >= 1
    return 2*np.exp(-j/(2*L)) / (1 - np.exp(-1/L))

ncase = 0; worst = 0.0; worst_sharp = 0.0; worst_tot = 0.0; steps_ok = True
for N in range(1, 31):
    for M in range(2, 31):
        L = M / N
        j, om, r, kap = modes(M)
        steps_ok &= np.all(om >= j/M - 1e-15) and np.all(2/(M*kap) <= 1/j + 1e-15) and np.all(r**N <= np.exp(-j/L) + 1e-15)
        xs = np.arange(1, M)
        Bx = b(M, j[:, None], xs[None, :])                       # (J, X)
        S = 2*np.exp(-1/(2*L))/((1-np.exp(-1/(2*L)))*(1-np.exp(-1/L)))
        for h in range(0, N):
            if 2*h > N: continue
            num = (r**(N-h) + r**(N+h)) / (1 - r**N)
            term = np.abs(Bx[:, :, None]*Bx[:, None, :]*(num/kap)[:, None, None])     # (J,X,Y)
            c = cap(L, j)[:, None, None]
            worst = max(worst, np.max(term/c)); worst_sharp = max(worst_sharp, np.max(term/(c/j[:, None, None])))
            tot = np.abs(np.einsum('jx,jy,j->xy', Bx, Bx, num/kap))
            worst_tot = max(worst_tot, np.max(tot)/S)
            ncase += (M-1)**2
report("intermediate steps omega_j>=j/M, 2/(M kappa_j)<=1/j, r_j^N<=e^{-j/L}  (N<=30, M<=30)", bool(steps_ok))
report(f"book per-mode bound |mode j of Delta| <= 2e^{{-j/2L}}/(1-e^{{-1/L}}), {ncase} (N,M,h,x,y) with ah<=1/2",
       worst <= 1 + 1e-12, f"max ratio {worst:.4f}")
report("SlabLimit.md sharper bound with extra 1/j", worst_sharp <= 1 + 1e-12, f"max ratio {worst_sharp:.4f}")
report("|Delta_a| <= sum_j cap_j = 2e^{-1/2L}/((1-e^{-1/2L})(1-e^{-1/L}))", worst_tot <= 1 + 1e-12, f"max ratio {worst_tot:.4f}")

# beyond 1/2: does the per-mode bound fail near the seam? (h = N-1, x = y, mode 1)
viol = []
for N in (8, 20, 40):
    M = N   # L = 1
    j, om, r, kap = modes(M)
    for h in range(N//2 + 1, N):
        x = M//2
        term = np.abs(b(M, j, x)**2/kap*(r**(N-h)+r**(N+h))/(1-r**N))
        if np.any(term > cap(1.0, j)): viol.append((N, h))
print("INFO per-mode bound violated beyond ah=1/2 at (N,h):", viol[:8], "... total", len(viol))
# divergence of Delta at the seam as N grows (h = N-1, x=y): grows like log N
for N in (10, 40, 160):
    M = N
    print(f"INFO Delta_a(h=N-1; x=y=M/2) at N=M={N}: {Delta_book(N, M, N-1, M//2, M//2):.4f}  ; at h=N/2: {Delta_book(N, M, N//2, M//2, M//2):.4f}")
