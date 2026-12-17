"""Maximum-dimensional separately dominant incidence components for all
two-letter internal multiple contacts on the exceptional covers.
The prediction is a conjecture outside the compared examples.
"""
import csv
from itertools import combinations
from incidence import (Mesh, exceptional, evaluate, strata, oriented,
                       describe, a,b,x,y,s,word,Counter,extreme)
from explore import full

def atlas(f):
    R = exceptional(f)
    E = Mesh(R)
    known = {(X,Y):extreme(C) for X,Y,C in oriented(f,9 if f=='F' else 12)}
    stats = Counter()
    cert = Counter()
    seen = set()
    with open(f+'-predictions.csv','w') as file:
        out = csv.writer(file,lineterminator='\n')
        out.writerow(['X','Y','span','order','generic','mixed_factor','extra','graded_check_in_scan'])
        for X,Y in full(R):
            assert (X,Y) not in seen
            seen.add((X,Y))
            M,F,dim = E.equations(X,Y)
            r,fac = strata(M)
            assert len(fac)<=1
            if min(dim)>2 and r>1:
                # A nonzero pure minor bounds the rank on any separately
                # dominant locus, even one not detected by the gcd.
                assert any(not g.free_symbols & {a,x} or not g.free_symbols & {b,y}
                           for I in combinations(range(M.rows),r-1)
                           for J in combinations(range(M.cols),r-1)
                           if (g:=M.extract(I,J).det()))
                cert['pure_minor']+=1
            n,W = evaluate(E,X,Y,M,F)
            assert n==len(F)-r
            extra = factor = ''
            Z = Counter({W:1})
            for g,e in fac:
                assert e==1
                t = next(z for z in (b,y) if s.degree(g,z)==1)
                l,U = evaluate(E,X,Y,M.subs(t,s.cancel(-g.subs(t,0)/g.diff(t))).applyfunc(s.cancel),F)
                assert l==n+1 and W!=U,(X,Y,g,W,U)
                extra,factor = describe(U),str(g)
                Z[U]+=1
            if (X,Y) in known:
                assert known[X,Y]==(n,Z)
                cert['in_scan']+=1
            stats[n,len(Z)]+=1
            span = max(p for i,p in X+Y)
            out.writerow([describe(X),describe(Y),span,n,describe(W),factor,extra,
                          'yes' if (X,Y) in known else ''])
    for (X,Y),(n,Z) in known.items():
        if (X,Y) not in seen:
            assert not n and Z==Counter({word(X+Y):1})
            cert['no_forward_column']+=1
    print('PASS',f,len(seen),'distribution',dict(sorted(stats.items())),
          'checked',dict(cert),flush=True)
if __name__=='__main__':
    for f in ('G','F'):
        atlas(f)
