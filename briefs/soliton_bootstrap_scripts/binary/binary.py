"""A graded product from a diagram and short KR exchanges. No q-characters.

Raw polynomials have monomials v^k times products of fundamental letters,
sorted by slot then node. The public tensor method returns powers of t=v^2.
All arithmetic uses integers. Treat cached results as immutable.
"""
from collections import Counter
from functools import cache
from itertools import combinations

def key(x):
    return x[1], x[0]

def word(w):
    return tuple(sorted(w, key=key))

def unit(w, k=0):
    return {w: {k: 1}}

def add(out, w, k, a):
    if not a:
        return
    row = out.setdefault(w, {})
    row[k] = row.get(k, 0) + a
    if not row[k]:
        del row[k]
    if not row:
        del out[w]

def axpy(out, P, k=0, a=1):
    for w, f in P.items():
        for s, b in f.items():
            add(out, w, s+k, a*b)

def adjoint(f):
    return {-k: a for k, a in f.items()}

def describe(w):
    return ''.join(f'{i}[{p}]' for i, p in w) or '1'

class Ring:
    def __init__(self, adj, h):
        self.adj = adj
        self.h = h
        self.height = {i: sum(self.c(i, j, k) for j in adj for k in range(1, h))
                       for i in adj}
        for i, a in adj.items():
            assert 2*self.height[i] - sum(self.height[j] for j in a) == 2

    @cache
    def c(self, i, j, k):
        if k <= 0:
            return 0
        if k == 1:
            return int(i == j)
        return sum(self.c(i, l, k-1) for l in self.adj[j]) - self.c(i, j, k-2)

    @cache
    def skew(self, x, y):
        i, p = x
        j, q = y
        d = p-q
        return (self.c(i,j,d-1) - self.c(i,j,d+1)
                - self.c(i,j,-d-1) + self.c(i,j,-d+1))

    def N(self, X, Y):
        return sum(self.skew(x,y) for x in X for y in Y)

    @cache
    def n(self, w):
        return sum(self.skew(x,y) for x,y in combinations(w,2))

    @cache
    def weight(self, w):
        return sum(self.height[i] for i,p in w)

    def multiply(self, P, Q, k=0):
        out = {}
        for x, f in P.items():
            for y, g in Q.items():
                M = self.straight(x+y)
                for s, a in f.items():
                    for t, b in g.items():
                        axpy(out, M, s+t+k, a*b)
        return out

    @cache
    def tail(self, x, y):
        """Lower part of yx in ascending words. Uses only smaller gaps."""
        i, p = x
        j, q = y
        if q-p < 2:
            return {}
        B = tuple((j, s) for s in range(p+(q-p)%2, q, 2))
        H = word(B[:-1] + tuple((l, q-1) for l in self.adj[j]))
        b, h = self.simple(B), self.simple(H)
        k = self.N(B, (y,)) + 2
        R = self.multiply(h, unit((x,)), k)
        axpy(R, self.multiply(unit((x,)), h), k+2*self.N(B+(y,), (x,)), -1)
        # Exact left division by L(B). The highest coefficient is a unit.
        out = {}
        while R:
            w = max(R, key=self.weight)
            assert not (Counter(B)-Counter(w)), (x,y,B,w,R)
            z = word((Counter(w)-Counter(B)).elements())
            assert self.weight(z) < self.weight((x,y))
            assert all(p < t < q for l,t in z)
            factor = self.multiply(b, unit(z))
            ((e,a),) = factor[w].items()
            assert a == 1
            for s, d in list(R[w].items()):
                add(out, z, s-e, d)
                axpy(R, factor, s-e, -d)
        return out

    @cache
    def straight(self, w):
        for t, (y, x) in enumerate(zip(w, w[1:])):
            if key(y) <= key(x):
                continue
            l, r = w[:t], w[t+2:]
            out = {}
            axpy(out, self.straight(l+(x,y)+r), 2*self.skew(y,x))
            for z, f in self.tail(x, y).items():
                Z = self.straight(l+z+r)
                for s, a in f.items():
                    axpy(out, Z, s, a)
            return out
        return unit(w)

    @cache
    def simple(self, w):
        """L(w) via bar(E(w)) - E(w), in raw ascending products."""
        assert w == word(w)
        n = self.n(w)
        out = unit(w, -n)
        R = unit(w, -n)
        R[w][-n] = -1
        axpy(R, self.straight(w[::-1]), n)
        while R:
            z = max(R, key=self.weight)
            assert self.weight(z) < self.weight(w)
            f = {k+self.n(z): a for k,a in R[z].items()}
            assert all(k%2 == 0 and f.get(-k) == -a for k,a in f.items()), (w,z,f)
            lower = self.simple(z)
            for k, a in f.items():
                axpy(R, lower, k, -a)
                if k > 0:
                    assert a < 0
                    axpy(out, lower, k, a)
        return out

    def tensor(self, X, Y):
        X, Y = word(X), word(Y)
        R = self.multiply(self.simple(X), self.simple(Y), -self.N(X,Y))
        out = {}
        while R:
            z = max(R, key=self.weight)
            f = {k+self.n(z): a for k,a in R[z].items()}
            assert all(k%2 == 0 and a > 0 for k,a in f.items()), (X,Y,z,f)
            out[z] = {k//2: a for k,a in f.items()}
            for k,a in f.items():
                axpy(R, self.simple(z), k, -a)
        assert out[word(X+Y)] == {0:1}
        return out

    @cache
    def dimension(self, w):
        from math import prod
        return sum(sum(f.values())*prod(self.dims[i] for i,p in z)
                   for z,f in self.simple(word(w)).items())

def exceptional(f):
    if f == 'F':
        R = Ring({1:[2], 2:[1,3], 3:[2,4,6], 4:[3,5], 5:[4], 6:[3]}, 12)
        R.dims = {1:27, 2:378, 3:3732, 4:378, 5:27, 6:79}
    else:
        assert f == 'G'
        R = Ring({1:[2], 2:[1,3,4], 3:[2], 4:[2]}, 6)
        R.dims = {1:8, 2:29, 3:8, 4:8}
    return R
