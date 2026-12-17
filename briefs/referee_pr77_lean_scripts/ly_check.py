"""Independent check of prp-ly-reflection from the book's block definition (ch. 29)."""
from mpmath import mp, mpc, sinh, sin, pi, exp, mpf
import random
mp.dps = 30
I = mpc(0, 1)
def blk(x, t):  # (x) = sinh(t/2 + i pi x/12)/sinh(t/2 - i pi x/12)
    return sinh(t/2 + I*pi*x/12) / sinh(t/2 - I*pi*x/12)
def S(t):  # f_{2/3}
    return (sinh(t) + I*sin(2*pi/3)) / (sinh(t) - I*sin(2*pi/3))
def KId(t): return blk(1, t)*blk(3, t)/blk(4, t)
def K(b, t): return KId(t)/blk(1-b, t)*blk(1+b, t)*blk(5-b, t)/blk(5+b, t)
random.seed(1)
pts = [mpc(random.uniform(-2, 2), random.uniform(-3, 3)) for _ in range(20)]
def worst(f): return max(abs(f(t)) for t in pts)
ok = lambda e: e < mpf(10)**-20
print("PASS" if ok(worst(lambda t: S(t) + blk(2, t)*blk(4, t))) else "FAIL", "S = -(2)(4)")
for b in [mpf(0), mpf(-2), mpf('0.37'), mpc('0.3', '0.8'), mpf(2)**0.5]:
    F = lambda t: K(b, t)
    u = worst(lambda t: F(t)*F(-t) - 1)
    c = worst(lambda t: F(I*pi/2 - t) - S(2*t)*F(I*pi/2 + t))
    bs = worst(lambda t: F(t) - F(t + I*pi/3)*S(2*t)*F(t - I*pi/3))
    print("PASS" if ok(u) and ok(c) and ok(bs) else "FAIL", f"b={b}: unitarity {float(u):.1e} crossing {float(c):.1e} bootstrap {float(bs):.1e}")
N = lambda t: -KId(t)
u = worst(lambda t: N(t)*N(-t) - 1); c = worst(lambda t: N(I*pi/2 - t) - S(2*t)*N(I*pi/2 + t))
bs = min(abs(N(t) - N(t + I*pi/3)*S(2*t)*N(t - I*pi/3)) for t in pts)
print("PASS" if ok(u) and ok(c) and bs > mpf('1e-3') else "FAIL", f"-K_1: unitarity/crossing hold, bootstrap fails (min residual {float(bs):.2e})")
print("PASS" if ok(worst(lambda t: K(0, t) - KId(t))) else "FAIL", "K_0 = K_(1)")
print("PASS" if ok(worst(lambda t: K(-2, t) - 1/(blk(3, t)*blk(4, t)*blk(5, t)))) else "FAIL", "K_-2 = (3)^-1(4)^-1(5)^-1")
