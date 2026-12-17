"""Integer Laurent polynomials on a,c. All indices of nodes are quantum labels."""
from collections import Counter
from itertools import product
from functools import cache
import sys
from pathlib import Path

def add(x,y):return x[0]+y[0],x[1]+y[1]
def scale(m,x):return m*x[0],m*x[1]
def sub(x,y):return add(x,scale(-1,y))
def X(*xx):return Counter(xx)
def combine(*xx):
    y=Counter()
    for x in xx:y.update(x)
    return Counter({i:k for i,k in y.items() if k})
def neg(x):return Counter({i:-k for i,k in x.items()})
O=(0,0);a=(1,0);c=(0,1)
def D(t):return X(t,scale(-1,t))
def num(k,t=c):return X(*(scale(j,t) for j in range(1-k,k,2)))
def times(*xx):
    z=X(O)
    for x in xx:
        y=Counter()
        for i,p in z.items():
            for j,q in x.items(): y[add(i,j)]+=p*q
        z=combine(y)
    return z
def divide(x,d):
    rem=combine(x); out=Counter(); h=max(d)
    assert d[h]==1
    while rem:
        i=max(rem);n=rem[i]
        assert n>0,(x,d,rem)
        out[sub(i,h)]+=n
        rem.subtract({add(sub(i,h),j):n*p for j,p in d.items()})
        rem=combine(rem)
    return out

def names(last=10):
    return ['F4','G2']+[g+str(n) for g in 'BC' for n in range(2,last+1)]

class Diagram:
    def __init__(self,name):
        self.name=name
        g,n=name[0],int(name[1:])
        self.g=g; self.n=n
        self.I=range(1,n+1)
        self.V=n if g in 'BF' else 1
        self.e=e=3 if g=='G' else 2
        self.b=b=(1,e-1)
        self.d={i:1 if {'B':i==n,'C':i<n,'F':i>=3,'G':i==1}[g] else e for i in self.I}
        self.ai={i:(1,d-1) for i,d in self.d.items()}
        self.T=T={'B':(2*n,2*(n-1)),'C':(2*n,2),'F':(12,6),'G':(6,6)}[g]
        H=(T[0]//(2 if g in 'BC' else 3),T[1]//(2 if g in 'BC' else 3))
        self.det=D(H) if g in 'BC' else combine(D(H),neg(X(O)))
        self.pref=X(H) if g in 'BC' else X(H,scale(2,H))
        assert self.det==self.cont(1,n) and times(self.pref,self.det)==X(O,T)
    def edge(self,i,j):
        return num(max(1,self.d[i]//self.d[j])) if abs(i-j)==1 else X()
    def L(self,i,j):return D(self.ai[i]) if i==j else neg(self.edge(i,j))
    @cache
    def cont(self,i,j):
        if i>j:return X(O)
        if i==j:return self.L(i,i)
        return combine(times(self.L(i,i),self.cont(i+1,j)),
                       neg(times(self.edge(i,i+1),self.edge(i+1,i),self.cont(i+2,j))))
    @cache
    def N(self,i,j):
        z=1 if i<=j else -1
        edges=[self.edge(k,k+z) for k in range(i,j,z)]
        return times(self.pref,self.cont(1,min(i,j)-1),self.cont(max(i,j)+1,self.n),
                     *edges,num(self.d[j]))
    def sol(self,i,j):return times(X(a),self.N(i,j))
    def compress(self,i,j):return divide(self.N(i,j),num(self.d[i]))
    def widths(self,i,j):return divide(times(self.compress(i,j),num(self.e)),num(self.d[j]))
    def Wleg(self,i,j):return times(X(self.ai[i]),self.compress(i,j))
    def Wpair(self,i,j):
        k,l=(i,j) if self.d[i]>=self.d[j] else (j,i)
        return self.Wleg(k,l)
    def check(self):
        for i,j in product(self.I,repeat=2):
            N=self.N(i,j)
            assert N==self.N(j,i) and min(N.values())>0 and all(0<k<self.T[0] for k,l in N)
            assert Counter({sub(self.T,p):m for p,m in N.items()})==N
            assert combine(*(times(self.L(i,k),self.N(k,j)) for k in self.I))==(
                  times(X(O,self.T),num(self.d[j])) if i==j else X())
            assert self.widths(i,j)==self.widths(j,i)
            for y in self.Wpair(i,j),self.sol(i,j):
                assert y[self.T]==int(i==j)
        print('PASS',self.name,'det, positivity and reflection of N, LN, sheet compression, one terminal endpoint')
def un(x):return x[0]+x[1],x[1]
def Ured(Dg,i,j):
    raw=Counter(un(x) for x in Dg.sol(i,j).elements())
    cut=sub(un(Dg.T),(0,2))
    return raw-Counter({sub(cut,x):m for x,m in raw.items()})
if __name__=='__main__':
    from catalogue import den
    for name in names():
        q=Diagram(name);q.check();k=0
        for i,j in product(q.I,repeat=2):
            y=Ured(q,i,j)
            assert sorted(u for u,v in y.elements())==den(name,i,j),(name,i,j,y,den(name,i,j))
            k+=q.sol(i,j).total()-y.total()
        print('PASS',name,'U slope multiset',q.n**2,'ordered pairs. Cancelled',k)
