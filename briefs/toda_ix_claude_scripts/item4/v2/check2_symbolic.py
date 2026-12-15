"""Check 2: symbolic identities of the book passage."""
import sympy as sp
from common import report
r, R, x = sp.symbols('r R x', positive=True)   # R = r^N, x = r^h, so r^{N-h} = R/x, r^{N+h} = R x
kap = 1/r - r
G = (x + R/x) / (1 - R) / kap
C = x / kap
D = (R/x + R*x) / (1 - R) / kap
report("G - C = (r^{N-h}+r^{N+h})/((1-r^N) kappa)  [symbolic in r, r^N, r^h]", sp.simplify(G - C - D) == 0)
# seam identity of the book: ((r+1/r)(1+r^N) - 2(r + r^{N-1}))/(1-r^N) = kappa, all N>=1
seam = ((r + 1/r)*(1 + R) - 2*(r + R/r)) / (1 - R)
report("seam: ((r+1/r)(1+r^N)-2(r+r^{N-1}))/(1-r^N) = 1/r - r", sp.simplify(seam - kap) == 0)
# homogeneous recurrence for 0<h<N: (r+1/r) f(h) - f(h+1) - f(h-1) = 0, f(h) = r^h + r^{N-h}
f = lambda xx: xx + R/xx
report("recurrence (r+1/r)f(h)-f(h+1)-f(h-1)=0 for f=r^h+r^{N-h}", sp.simplify((r+1/r)*f(x) - f(x*r) - f(x/r)) == 0)
# N=1 seam: both neighbours of row 0 are row 0, so the time part vanishes; G = 1/(r+1/r-2)
report("N=1: (r^0+r^1)/((1-r)(1/r-r)) = 1/(r+1/r-2)",
       sp.simplify((1 + r)/((1 - r)*(1/r - r)) - 1/(r + 1/r - 2)) == 0)
# N=2: f(1)=f(-1) both 2r; (r+1/r)f(0) - 2f(1) over (1-r^2) = kappa
report("N=2: ((r+1/r)(1+r^2) - 4r)/(1-r^2) = 1/r - r", sp.simplify(((r+1/r)*(1+r**2) - 4*r)/(1-r**2) - kap) == 0)
# dispersion: r + 1/r - 2 = 4 sin^2(theta/2) with omega = 2 arsinh(sin(theta/2)); kappa = 2 sinh omega
th = sp.symbols('theta', positive=True)
om = 2*sp.asinh(sp.sin(th/2))
rr = sp.exp(-om)
import mpmath as mp
mp.mp.dps = 30
ok = all(abs(mp.e**(-2*mp.asinh(mp.sin(t/2))) + mp.e**(2*mp.asinh(mp.sin(t/2))) - 2 - 4*mp.sin(t/2)**2) < 1e-25
         for t in [mp.mpf(k)/7 for k in range(1, 22)])
report("r+1/r-2 = 4 sin^2(theta/2) = spatial eigenvalue (numeric, 21 angles)", ok)
# omega_j >= j/M: 2 arsinh(sin(pi j/(2M))) >= j/M, via sin(u) >= 2u/pi and 2 arsinh(v) >= v on [0,1]
mp.mp.dps = 30
ok = True
for M in range(2, 300):
    for j in range(1, M):
        if 2*mp.asinh(mp.sin(mp.pi*j/(2*M))) < mp.mpf(j)/M: ok = False
report("omega_j >= j/M for all 2<=M<300, 1<=j<M", ok)
ok = all(2*mp.asinh(v) >= v for v in [mp.mpf(k)/1000 for k in range(0, 1001)])
report("2 arsinh(v) >= v on [0,1] (grid)", ok)
# Wick identity, symbolic with 3 particles, 1 component
n = 3
Gs = sp.Matrix(n, n, lambda i, j: sp.Symbol(f'G{min(i,j)}{max(i,j)}'))
Cs = sp.Matrix(n, n, lambda i, j: sp.Symbol(f'C{min(i,j)}{max(i,j)}'))
q = sp.symbols('q0:3')
lhs = sum(Gs[i, i]*q[i]**2/2 for i in range(n)) - sp.Rational(1, 2)*sum(Cs[i, j]*q[i]*q[j] for i in range(n) for j in range(n))
rhs = -sp.Rational(1, 2)*sum(Gs[i, j]*q[i]*q[j] for i in range(n) for j in range(n) if i != j) \
      + sp.Rational(1, 2)*sum((Gs[i, j]-Cs[i, j])*q[i]*q[j] for i in range(n) for j in range(n))
report("Wick identity log form, symbolic (3 particles, index-erased i != j, diagonal of Delta kept)", sp.expand(lhs - rhs) == 0)
