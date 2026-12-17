"""Compare incidence and characters beyond the enumeration window.
Include a smaller component in the triple x triple case."""
import sys
from pathlib import Path
from math import prod
from time import monotonic
from incidence import (Mesh, exceptional, evaluate, strata, oriented,
                       describe, a,b,x,y,s,word,Counter,extreme,adjoint)
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'characters'))
from fast import Fast

def measure(f,X,Y,small=False):
    start = monotonic()
    R = exceptional(f)
    E = Mesh(R)
    M,F,dims = E.equations(X,Y)
    n,W = evaluate(E,X,Y,M,F)
    r,factors = strata(M)
    exp = Counter({W:1})
    print('CASE',describe(X),describe(Y),'kernel',n,'generic',describe(W),M,flush=True)
    for g,e in factors:
        t = next(z for z in (b,y) if s.degree(g,z)==1)
        l,U = evaluate(E,X,Y,M.subs(t,s.solve(g,t)[0]).applyfunc(s.cancel),F)
        assert e==1 and l==n+1
        exp[U]+=1
        print('DIVISOR',g,'image',describe(U),flush=True)
    if small:
        assert not factors
        special = {b:-a/(a+x),y:1/(1-x)}
        assert s.cancel((1-1/y).subs(special)-x)==0
        assert s.cancel((-b*(1-1/y)/(1+b)).subs(special)-a)==0
        l,U = evaluate(E,X,Y,M.subs(special).applyfunc(s.cancel),F)
        assert n==2 and l==3 and U==((3,2),(3,4),(3,6))
    q = Fast('E6' if f=='F' else 'D4',max(p for i,p in X+Y))
    C = {word(z):g for z,g in q.tensor(X,Y).items()}
    assert extreme(C)==(n,exp),(X,Y,exp,extreme(C))
    if small:
        D = next(C0 for A,B,C0 in oriented('F',8) if X==A and Y==B)
        assert C==D and C[U]=={1:6,-1:1}
        print('SMALLER',describe(U),C[U])
    def dimension(Z):
        Z = tuple(sorted(Z))
        return sum(sum(g.values())*prod(R.dims[i] for i,p in q.label(Z,V))
                   for V,g in q.canonical(Z)[1].items())
    d = {Z:dimension(Z) for Z in C}
    assert min(d.values())>0
    assert sum(sum(g.values())*d[z] for z,g in C.items())==dimension(X)*dimension(Y)
    print('PASS',len(C),'labels. Input dimensions',dimension(X),dimension(Y),
          'leading',n,[(describe(z),d[z],m) for z,m in exp.items()],
          'reverse',extreme({z:adjoint(g) for z,g in C.items()}),
          'seconds',round(monotonic()-start,2),flush=True)
    q.word.cache_clear()
    q.canonical.cache_clear()
    return C

if __name__=='__main__':
    measure('F',((3,0),(3,6)),((3,2),(3,8)),True)
    measure('F',((3,0),(6,7)),((6,3),(3,10)))
    measure('G',((2,0),(2,4)),((2,10),(2,14)))
    for u,v in ((4,4),(4,6),(6,4)):
        measure('F',((3,0),(3,u)),((3,16-v),(3,16)))
