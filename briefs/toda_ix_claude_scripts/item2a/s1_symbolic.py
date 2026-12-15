"""Item 1: mode data, completed square, K h = rho h, coherent identities (one mode, symbolic).
Written from the book's definitions (48-continuum-window.qmd lines 589-614)."""
import sympy as sp

def report(name, ok):
    print(("PASS" if ok else "FAIL"), name)

th = sp.symbols('theta', positive=True)
s = sp.sin(th/2)
lam = 4*s**2
om = 2*sp.asinh(s)
r = sp.exp(-om)
# 2+lambda = 1/r + r  (exact, via rewriting asinh as log)
expr = sp.simplify((2+lam - (1/r + r)).rewrite(sp.log))
ok = sp.simplify(expr) == 0
if not ok:
    # numeric fallback at many generic angles
    ok = all(abs(sp.N(expr.subs(th, v), 40)) < 1e-30 for v in [sp.sqrt(2)/3, sp.E/3, 1, sp.pi*sp.sqrt(3)/7, 3])
report("2+lambda_j = 1/r_j + r_j", ok)

# completed square with lambda := 1/r + r - 2, r free in (0,1)
R, x, y, p, u, v = sp.symbols('r x y p u v', real=True)
Rp = sp.symbols('r', positive=True)
lamR = 1/Rp + Rp - 2
lhs = lamR*y**2 + (x-y)**2 + (1-Rp)*y**2
rhs = (1-Rp)*x**2 + (y-Rp*x)**2/Rp
report("completed square (line 600)", sp.simplify(lhs-rhs) == 0)

# precision of h^2 dnu : lambda + 2(1-r) = 1/r - r
kap = 1/Rp - Rp
report("precision of h^2 dnu is kappa = 1/r - r", sp.simplify(lamR + 2*(1-Rp) - kap) == 0)
report("r*kappa = 1 - r^2", sp.simplify(Rp*kap - (1-Rp**2)) == 0)

# explicit Gaussian integral: (K f)(x) = int exp(-(x-y)^2/2) f(y) dnu(y), dnu = sqrt(lam/2pi) exp(-lam y^2/2) dy
# f(y) = h(y) exp(i p y), h(y) = exp(-(1-r) y^2/2)
yy = sp.symbols('y', real=True)
integrand = sp.sqrt(lamR/(2*sp.pi))*sp.exp(-lamR*yy**2/2 - (x-yy)**2/2 - (1-Rp)*yy**2/2 + sp.I*p*yy)
val = sp.integrate(integrand, (yy, -sp.oo, sp.oo), conds='none')
rho = sp.sqrt(lamR*Rp)          # predicted eigenvalue of one mode: sqrt(lambda r) = 1 - r
pred = rho*sp.exp(-(1-Rp)*x**2/2)*sp.exp(sp.I*Rp*p*x - Rp*p**2/2)
d = sp.simplify(val/pred)
okint = sp.simplify(d-1) == 0
if not okint:
    okint = all(abs(complex(sp.N((val/pred).subs({Rp: a, x: b, p: c}), 30)) - 1) < 1e-20
                for a, b, c in [(sp.Rational(2,7), sp.sqrt(2), sp.E/2), (sp.sqrt(3)/5, -1.3, 0.77), (0.913, 2.1, -3.3)])
report("K[h e^{ipy}](x) = rho h(x) e^{i r p x} e^{-r p^2/2}: mean r x, noise variance r", okint)
report("one-mode rho = sqrt(lambda r) = 1 - r", sp.simplify(rho - (1-Rp)) == 0 or
       all(abs(sp.N((rho-(1-Rp)).subs(Rp, a))) < 1e-14 for a in [0.1, 0.5, 0.93]))

# coherent vectors, one mode: C(u)(x) = h/||h|| exp(u^2/2 + i sqrt(kappa) u x)
# law h^2 dnu/||h||^2 = N(0, 1/kappa)
# (kappa is declared a positive symbol here: sympy cannot see 1/r - r > 0 and picks a wrong branch otherwise)
K = sp.symbols('kappa', positive=True)
gauss = sp.sqrt(K/(2*sp.pi))*sp.exp(-K*x**2/2)
gram = sp.integrate(gauss*sp.exp(u**2/2 - sp.I*sp.sqrt(K)*u*x)*sp.exp(v**2/2 + sp.I*sp.sqrt(K)*v*x),
                    (x, -sp.oo, sp.oo), conds='none')
report("<C(u),C(v)> = exp(u v)  (first slot conjugated)", sp.simplify(gram/sp.exp(u*v)) == 1)
gram2 = sp.integrate(gauss*sp.exp(u**2/2 + sp.I*sp.sqrt(K)*u*x)*sp.exp(v**2/2 - sp.I*sp.sqrt(K)*v*x),
                    (x, -sp.oo, sp.oo), conds='none')
report("<C(u),C(v)> = exp(u v)  (second slot conjugated: same value for real u,v)", sp.simplify(gram2/sp.exp(u*v)) == 1)
# K C(u) = rho C(r u): plug p = sqrt(kappa) u in the integral result
lhsK = pred.subs(p, sp.sqrt(kap)*u)*sp.exp(u**2/2)           # times 1/||h||
rhsK = rho*sp.exp(-(1-Rp)*x**2/2)*sp.exp((Rp*u)**2/2 + sp.I*sp.sqrt(kap)*(Rp*u)*x)
report("K C(u) = rho C(r u)", sp.simplify(sp.log(lhsK/rhsK).expand(force=True)) == 0 or
       sp.simplify(lhsK/rhsK) == 1)
# parity
Cu = lambda uu, xx: sp.exp(-(1-Rp)*xx**2/2)*sp.exp(uu**2/2 + sp.I*sp.sqrt(kap)*uu*xx)
report("S C(u) = C(-u)", sp.simplify(Cu(u, -x) - Cu(-u, x)) == 0)
