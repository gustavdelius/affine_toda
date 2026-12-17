"""Independent tree test for the j=0 vector, before any CDS identification."""

from functools import cache
import sympy as s

def check(desc, ok):
    print("PASS" if ok else "FAIL", desc)
    if not ok:
        raise AssertionError(desc)

# Affine F4, long roots squared 2, m=1. Get the marks from the null vector.
roots = s.Matrix([[-1,-1,0,0],[0,1,-1,0],[0,0,1,-1],[0,0,0,1],[1,-1,-1,-1]])
roots[4,:] /= 2
marks = roots.T.nullspace()[0]
marks /= marks[0]
mass = roots.T * s.diag(*marks) * roots
eig = sorted(mass.eigenvects(), key=lambda v: float(v[0]))
m2 = [e[0] for e in eig]
# Avoid signs and nested radicals. Contract unnormalised eigenvectors, then
# divide products of couplings by squared lengths for paired external legs.
v = [e[2][0] for e in eig]
norm = [s.expand(t.dot(t)) for t in v]
r = [roots*t for t in v]
@cache
def vertex(*legs):
    return s.expand(sum(marks[k]*s.prod(r[j][k] for j in legs) for k in range(5)))

@cache
def cubic_sq(i,j,k):
    return s.radsimp(s.cancel(vertex(i,j,k)**2 / (norm[i]*norm[j]*norm[k]))).expand()

X = s.Symbol('X')   # cosh(theta)
def reduced(expr):
    return s.factor(expr, extension=s.sqrt(3))

def tree(i,j):
    # S = 1 + i beta^2 A(X) / sinh(theta) + ... for g=i beta.
    # s,u = A +/- 2 m_i m_j X. Sum them first to work in Q(sqrt(3)).
    A = m2[i]+m2[j]
    Q = m2[i]*m2[j]
    c = s.simplify(vertex(i,i,j,j)/(norm[i]*norm[j]))
    for k in range(4):
        c -= s.simplify(vertex(i,i,k)*vertex(j,j,k)/(norm[i]*norm[j]*norm[k]*m2[k]))
        d = A-m2[k]
        c += 2*d*cubic_sq(i,j,k)/(s.expand(d*d)-4*Q*X**2)
    return reduced(c)/(m2[i] if i==j else s.sqrtdenest(s.sqrt(Q.expand())))/4

def pair_deriv(cosine):
    return 2*cosine/(X**2-cosine**2)

def vector():
    # Coefficient of i*pi/sinh(theta) in log S per 1/w.
    # Ends are w, 3w+1/2, 4w+1, 6w+3/2. Each has a mirror pair.
    return reduced(-(X**2-1)/6 * sum(pair_deriv(s.cos(s.pi*k/6)) for k in (1,3,4,6)))

if __name__ == '__main__':
    print("marks", list(marks), "m^2", m2)
    print("C2222/g^2", s.simplify(vertex(1,1,1,1)/norm[1]**2),
          "(C22k/g)^2", [cubic_sq(1,1,k) for k in range(4)])
    lag = reduced(tree(1,1))
    compact = ((3-s.sqrt(3))/24*(16*X**4-20*X**2+7+s.sqrt(3))
               /((4*X**2-1)*(4*X**2-3)))
    check("compact rational expression",reduced(lag-compact)==0)
    print("A_22(X) =",compact, "where S = 1 + i beta^2 A/sinh(theta) + ...")
    print("vector D(X) =",vector(), "where S = 1 + i pi D/(w sinh(theta)) + ...")
    print("pi/(w beta^2) =",s.simplify(reduced(lag/vector())), "(leading)")
    check("tree 22 exact in cosh(theta), 1/w=beta^2/(4*pi)", reduced(lag-vector()/4)==0 and lag!=0)
    check("half-strength map fails for particle 2",reduced(lag-vector()/8)!=0)
    print("particle 1 / particle 2 =",reduced(tree(0,0)/lag))
    check("particle 1 would return the half-strength map",reduced(tree(0,0)-vector()/8)==0)
