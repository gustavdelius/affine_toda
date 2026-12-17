"""Additional checks. All 10 Born terms, plus on-shell one-loop bubble graphs."""
from itertools import combinations_with_replacement, product
import sympy as s
import mpmath as mp
from cds import entry
from tree import tree, X, pair_deriv, cubic_sq, m2, check

def cds_tree(i,j):
    # dB/d(beta^2)=-1/(4*pi). At B=0 all changes of the centre and
    # H cancel in log S, leaving only displacements in the denominator.
    def D(k):
        return pair_deriv(s.cos(k*s.pi/12))
    return (X**2-1)/48 * sum(D(2*k+l-1)-D(2*k+l+1) for k,l in entry(i+1,j+1))

def born():
    for i,j in combinations_with_replacement(range(4),2):
        p = tree(i,j)
        q = cds_tree(i,j)
        # Compare in Q(sqrt(2),sqrt(3)), including the external flux.
        diff = s.cancel(p-q, extension=[s.sqrt(2),s.sqrt(3)])
        if diff != 0:
            print("difference",diff, "at X=3/2", diff.subs(X,s.Rational(3,2)).evalf())
        check(f"exact tree S_{i+1}{j+1}",diff==0)

def masses(H):
    x = mp.pi/H
    y = mp.pi/6-x
    return [mp.sin(x)*mp.sin(2*y), mp.sin(3*x)*mp.sin(y),
            mp.sin(2*x)*mp.sin(2*y), mp.sin(3*x)*mp.sin(2*y)]

def bubbles():
    # g=i beta, so the Euclidean two-cubic-vertex self-energy enters with
    # + beta^2/2. Integrate internal momentum analytically, Feynman x by
    # quadrature. Normal order the tadpoles. Sum ORDERED internal pairs.
    mp.mp.dps=55
    def num(x):
        return mp.mpf(str(x.evalf(mp.mp.dps+5)))
    M = list(map(num,m2))
    slope=[]
    for i in range(4):
        dm=mp.mpf(0)
        for j,k in product(range(4),repeat=2):
            sq = cubic_sq(i,j,k)
            if not sq:
                continue
            assert mp.sqrt(M[i])<mp.sqrt(M[j])+mp.sqrt(M[k])
            dm += num(sq)*mp.quad(lambda x: 1/(x*M[j]+(1-x)*M[k]-x*(1-x)*M[i]),[0,1])
        slope.append(dm/(8*mp.pi*M[i]))
    print("imaginary coupling d log(m_i^2)/d(beta^2)",[mp.nstr(x,17) for x in slope])
    for i in range(1,4):
        r = lambda H: (masses(H)[i]/masses(H)[0])**2
        assert abs(M[i]/M[0]-r(12))<mp.mpf("1e-48")
        dH = (slope[i]-slope[0])/mp.diff(lambda h: mp.log(r(h)),12)
        print(f"m_{i+1}^2/m_1^2: derivative {mp.nstr((slope[i]-slope[0])*r(12),18)},",
              "4 pi dH/d(beta^2) =",mp.nstr(4*mp.pi*dH,20))
        check(f"one-loop particle ratio {i+1}/1, H_b slope",abs(4*mp.pi*dH+3)<mp.mpf("1e-44"))

if __name__=='__main__':
    bubbles()
    born()
