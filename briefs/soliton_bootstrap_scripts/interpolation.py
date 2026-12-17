"""Two rotations, one period. Compare both ends with independent Toda Hessians.

Families here use the physical, untwisted names. Vertices of the deformed
matrix run from the short end of the quantum diagram. Eigenvalues of a
classical Hessian are unordered, so compare their sorted mass ratios.
"""
from math import pi, sin, cos
import numpy as np
import sympy as sp


def family(name, n):
    # e, quantum period shift b, physical dual Coxeter number, kappa, r_i
    return {
        'B': (2, 1, 2*n-1, 1, [2]*(n-1)+[1]),
        'C': (2, n-1, n+1, 2, [2]+[1]*(n-1)),
        'F': (2, 3, 9, 2, [2,2,1,1]),
        'G': (3, 3, 4, 3, [3,1]),
    }[name]


def classical(name, n, dual):
    # Begin with simple roots, including the negative highest root.
    # Recompute the affine marks after taking coroots.
    if name == 'G':
        roots = sp.Matrix([[1,1,-2], [1,-1,0], [-2,1,1]]) / sp.sqrt(3)
    elif name == 'F':
        roots = sp.Matrix([[-1,-1,0,0],[0,1,-1,0],[0,0,1,-1],
                           [0,0,0,1],[1,-1,-1,-1]])
        roots[4,:] /= 2
    else:
        unit = sp.eye(n)
        rows = [unit[i,:]-unit[i+1,:] for i in range(n-1)]
        if name == 'B':
            roots = sp.Matrix.vstack(-unit[0,:]-unit[1,:], *rows, unit[-1,:])
        else:
            roots = sp.Matrix.vstack(-2*unit[0,:], *rows, 2*unit[-1,:])/sp.sqrt(2)
    if dual:
        roots = sp.Matrix.vstack(*(2*a/(a.dot(a)) for a in
                                   (roots.row(i) for i in range(n+1))))
    marks, = roots.T.nullspace()
    marks = marks / min(marks)
    assert all(x.is_Integer and x>0 for x in marks)
    sq = roots.T * sp.diag(*marks) * roots
    vals = np.linalg.eigvalsh(np.array(sq, dtype=float))[-n:]
    assert vals.min()>0
    return np.sqrt(vals / vals[0])


def check_harmonics(name, r, e, u, v):
    """Evaluate the finite Laurent sum even at a removable 0/0."""
    for s in range(1,37):
        angles = [s*(u+t*v) for t in r]
        matrix = np.diag([2*cos(t) for t in angles])
        for i, (a,b) in enumerate(zip(r, r[1:])):
            assert a % b == 0 and a//b in (1,e)
            k = a//b
            matrix[i,i+1] = -1
            matrix[i+1,i] = -sum(cos(j*s*v) for j in range(1-k, k, 2))
        expected = 2*cos(sum(angles)) - int(name in 'FG')
        singular = s%6 in (1,5) if name in 'FG' else s%2 == 1
        assert (abs(expected)<1e-10) == singular
        assert abs(np.linalg.det(matrix)-expected)<1e-10, (name,s,angles)



def compare(name, n):
    e,b,hv,k,r = family(name,n)
    h = 2*{'B':n, 'C':n, 'G':3, 'F':6}[name]
    L = e*hv
    assert e*h-2*b == L
    z = sp.Symbol('z')
    w = -1-1/z
    T = h*w/2 + sp.Rational(b,e)
    a = sp.cancel((w+1)/(2*T))
    d = sp.cancel(-1/(2*e*T))
    H = sp.cancel(1/(a+sp.Rational(e,k)*d))
    fraction = z/(k+z)
    assert sp.cancel(h*a+L*d-1)==0
    assert sp.cancel(H-(h*(1-fraction)+k*hv*fraction))==0
    # In the dual convention k* = e/k, z* = e/z.
    assert sp.cancel(fraction + (e/z)/(sp.Rational(e,k)+e/z)-1)==0
    if name in 'FG':
        assert sp.cancel(1/H+w/(2*T)-sp.Rational(2,h))==0
    print('PASS period and coupling',name+str(n),'H =',H,'endpoints',h,k*hv)
    for lam in (0, .125, .5, .875, 1, -.09):
        u = pi*(1-lam)/h
        v = pi*lam/L
        check_harmonics(name, r, e, u, v)
        p = u+v*e/k
        other = u+v*e
        def bracket(t):
            return sin(t*v)/sin(v) if v else t
        K = np.diag([2*cos(u+t*v) for t in r])
        for i in range(n-1):
            K[i,i+1] = -1
            K[i+1,i] = -bracket(r[i]/r[i+1])
        # Directly solve the first n-1 equations of the charged recurrence.
        mu = [1.]
        for row in K[:-1]:
            mu.append(row[:len(mu)] @ mu)
        m = np.array(mu)*[bracket(t) for t in r]
        assert min(mu)>0 and min(m)>0
        assert np.linalg.norm(K@mu)<1e-11 and np.linalg.norm(K.T@m)<1e-11
        if name == 'G':
            expected = [2*cos(p),1]
        elif name == 'F':
            # V,Y,Z,U are particle numbers 2,4,3,1.
            expected = [sin(3*p)*sin(other), sin(3*p)*sin(2*other),
                        sin(2*p)*sin(2*other), sin(p)*sin(2*other)]
        elif name == 'B':
            expected = [2*sin(i*p) for i in range(1,n)]+[1]
        else:
            expected = [sin(i*p) for i in range(n,0,-1)]
        np.testing.assert_allclose(m/m[0],np.array(expected)/expected[0],rtol=1e-11)
        if lam in (0,1):
            np.testing.assert_allclose(np.sort(m)/m.min(),classical(name,n,lam),rtol=1e-11)
    print('PASS',name+str(n),'harmonics 1–36, both kernels, floating ratios, both classical Hessians')


if __name__=='__main__':
    for g in 'BC':
        for n in range(2,10):
            compare(g,n)
    compare('G',2)
    compare('F',4)
