"""Independently reconstruct the one-sided Euler matrix from the V,V endpoints."""
from collections import Counter
from fractions import Fraction
from itertools import product,combinations
import sympy as sp
x=sp.symbols('x')
class Kernel:
    def __init__(self,name,W):
        g=name[0];n=int(name[1:])
        e0=(3 if g=='G' else 2)
        e=e0 if W else 1
        m=1 if W else 2
        if g=='B':ends=[(1+m*j,j) for j in range(n)]
        if g=='C':ends=[(1,0),(n+int(not W),1)]
        if g in 'FG':
            r=(2 if g=='F' else 1)+int(not W)
            ends=[(1,0),(1+r,1),(2*r,2),(3*r,3)]
        self.name=name+('W'if W else 'U')
        self.e=e
        self.ends=ends
        self.T=h,s=ends[-1]
        self.o=3 if g in 'FG' else 1
        self.r=h//self.o
        self.n=2*self.r if self.o==3 else self.r
        self.g=g
        self.H=self.heights()
        self.A=self.matrix()
    def raw(self,d):
        ans=Counter()
        h,s=self.T
        for a,b in self.ends:
            for shift,v in ((0,-1),(1,1)):
                q,rem=divmod(d+a-shift*h,2*h)
                if not rem:ans[(2*q+shift)*s-b]+=v
        return {k:l for k,l in ans.items() if l}
    def heights(self):
        # minimal nonnegative solution of a_i <= a_j + m_ij, m=min raw exponent
        a=[0]*self.n
        for _ in range(self.n+1):
            for i,j in product(range(self.n),repeat=2):
                for t in self.raw(i-j):
                    a[j]=max(a[i]-t,a[j])
        return a
    def matrix(self):
        return sp.Matrix(self.n,self.n,lambda i,j:sum(v*x**(k-self.H[i]+self.H[j])for k,v in self.raw(i-j).items()))
    def analyze(self):
        A=self.A;E=A.subs(x,0);F=sp.expand(E.inv()*(A-E)/x)
        print(self.name,self.T,self.e,self.H,'det',sp.factor(A.det(method='domain-ge')))
        print('E',E,'N',F)
        if x not in F.free_symbols:
            print('N-polys',sp.factor(F.charpoly().as_expr()),'rank',F.rank(),'step',sp.factor((F*F-F).rank()))
        else:print('nonlinear')
if __name__=='__main__':
 for name in ('B3','B4','C4','F4','G2'):
    for W in (False,True): Kernel(name,W).analyze()
