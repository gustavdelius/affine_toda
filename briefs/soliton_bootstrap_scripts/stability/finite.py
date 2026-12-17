"""Separate numerical/algebraic checks for F4 and for the E6 support category."""
import sympy as sp
from itertools import product
from math import pi,sqrt
from cmath import exp,phase
from collections import Counter
x=sp.symbols('x')
C=sp.Matrix([[1,1,1+x,1+x],[0,1,1+x,1+x],[0,0,1+x,1+x],[0,0,0,1+x]])
A=-C.inv()*C.T.subs(x,1/x)
V=[]
for k in range(6):
    v=(C*A**(-k)*sp.diag(1,1,1/(1+x),1/(1+x))).applyfunc(sp.cancel)
    V.append([[sp.Poly(a,x).as_dict() for a in row] for row in v.tolist()])
def dims(k,i):
    exps=[p for row in V[k] for (p,) in row[i]]
    return min(exps),max(exps)
step=(2,2,1,1)
def letters(p):
    for k,i in product(range(6),range(4)):
        u,v=dims(k,i)
        for m in range(1,p+2):
            for a in range(-u,p-v-(m-1)*step[i]+1):
                yield k,i,m,a
def test(p):
    t=p+2; L=list(letters(p)); angles={}
    for k,i,m,a in L:
        angles[k,i,m,a]=2*a+m*step[i]-(i==3)-t*(2*k+i)
    hits=Counter()
    # Check all possible nonzero forward Ext when the quotient is at or below
    # the earlier subobject at the proposed wall. Only equality should occur.
    # At a hit the generator space vanishes, so reading the relation is exact.
    for G in L:
        l,j,n,c=G
        for F in L:
            k,i,m,a=F
            if F[:2]==G[:2]:continue
            q=int(k<l)
            if not q and (k,i)<(l,j):continue
            gap=angles[G]-angles[F]+q*(12*t+6)
            if gap>0:continue
            h=V[(k-l)%6][j][i]
            z=c-a+3*q
            def count(y):
                return sum(v for (u,),v in h.items() if 0<=y-u<m*step[i] and (y-u)%step[i]==0)
            if count(z+n*step[j]):
                assert gap==0 and count(z)==0 and count(z+n*step[j])==1
                hits[(l,j+1,k,i+1)]+=1
    assert hits==(Counter() if p%2 else Counter({(0,1,0,2):p//2,(0,2,1,1):p//2})),hits
    print('PASS F4 diameter',p,'elementary',len(L),'first-wall nonsplit pairs',sum(hits.values()))
for p in range(4,15):test(p)

# E6 test. Vertices are ordered as three upper, then three lower vertices.
arrows=[(0,1),(1,2),(0,3),(1,4),(2,5)]
def euler(v,u):return sum(a*b for a,b in zip(v,u))-sum(v[i]*u[j] for i,j in arrows)
roots=[v for v in product(range(4),repeat=6) if euler(v,v)==1]
assert len(roots)==36
simple=['000100','000010','000001']
for s in ('100','010','001','110','011','111'):
    simple.extend([s+'000',s+s])
simple+=['111011','111001','110010','011001','121011']
stable=[tuple(map(int,s)) for s in simple]
assert len(stable)==20 and set(stable)<=set(roots)
def subs(v):
    if v==(1,2,1,0,1,1):
        # Incoming line and the two kernel lines are pairwise distinct.
        for a,b,c,d,e,f in product(*[range(i+1) for i in v]):
            if b==0 and a:continue
            if b==2 and not(c and e):continue
            if b==1 and a+(not c)+(not e)>1:continue
            if c>f:continue
            yield (a,b,c,d,e,f)
    else:
        for y in product(*[range(i+1) for i in v]):
            if all(y[i]<=y[j] for i,j in arrows if v[i]*v[j]):yield y
for w in (sqrt(5),sqrt(17),sqrt(131)):
    T=3*w+1;d=pi/(6*T)
    gamma=(T+1)*d
    C=1+exp(2j*gamma); L=1-C
    def angle(v):return phase(sum((a*L+b*C)*exp(2j*i*d) for i,(a,b) in enumerate(zip(v[:3],v[3:]))))/d
    for v in stable:
        for u in subs(v):
            if sum(u) and v!=u:assert angle(u)>angle(v)+1e-7,(v,u)
    for v in set(roots)-set(stable):
        # A positive Euler value guarantees a nonzero map. Its endpoints
        # would have to be phase ordered if v were semistable.
        assert any((euler(u,v)>0 and angle(u)<angle(v)-1e-7) or
                   (euler(v,u)>0 and angle(v)<angle(u)-1e-7) for u in stable)
    print('PASS E6 w=%.6f'%w,'20 stable by subobjects, 16 excluded by Hom')
