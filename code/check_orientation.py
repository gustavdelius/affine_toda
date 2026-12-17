"""Compare the heat contour with the discrete and continuum terms of chapter 19."""
from cmath import exp, pi, sqrt
from math import inf

from scipy.integrate import quad


def integral(f, lo, hi):
    return quad(f, lo, hi, epsabs=2e-12, epsrel=2e-12, complex_func=True, limit=320)[0]


def check(M, t, factors, a, c):
    # X is a product of signed powers. Differentiate it by the product rule.
    def at(k):
        X, dX = 1, 0
        for b, n in factors:
            v = (k + 1j*b) / (k - 1j*b)
            dv = -2j*b / (k - 1j*b)**2
            X, dX = X*v**n, dX*v**n + X*n*v**(n-1)*dv
        return X, dX

    def integrand(z):
        k = -1j * sqrt(M*M - z)
        X, dX = at(k)
        return exp(-t*z) * dX / X / (2*k)

    def continuum(k):
        X, dX = at(k)
        return exp(-t*(M*M + k*k)) * dX / X

    discrete = 0j
    for b, n in factors:
        E = M*M + (-1j*b)**2
        assert b.real > 0 and E.real > a and abs(E.imag) < c
        discrete += n * exp(-t*E)

    contour = (
        integral(lambda x: integrand(x - 1j*c), a, inf)
        - integral(lambda x: integrand(x + 1j*c), a, inf)
        - 1j * integral(lambda y: integrand(a + 1j*y), -c, c)
    ) / (2j*pi)
    formula = discrete + integral(continuum, 0, inf) / (1j*pi)
    err = abs(formula - contour)
    print("PASS" if err < 1e-10 else "FAIL", M, t, factors, a, c, formula, err)
    assert err < 1e-10


if __name__ == "__main__":
    for a, c in [(-2., 3.), (-.5, 2.)]:
        check(2, 0.35, [(1 + .5j, 1)], a, c)
        check(2, 0.35, [(1 + .5j, -1)], a, c)
        check(2, 0.8, [(.65 - .3j, 2), (.3 + .9j, -3)], a, c)
        check(1, 1.15, [(1, 1)], a, c)
        check(2, .7, [(.8, 1), (.8, -1)], a, c)
