"""Independent comparison with the simple (q,t)-character calculation in 52."""
from diagrams import Fold,label,Counter,cache
from fast import Fast
from math import prod
from random import Random
def run(f):
    M=Fold(f)
    D={j:M.dims[M.v[j][0]] for j in M.lab}
    counts=Counter()
    for end in range(2,M.h):
        q=Fast(M.name,end)
        @cache
        def dim(L):
            return sum(sum(g.values())*prod(D[j] for j,s in q.label(L,v))
                       for v,g in q.canonical(L)[1].items())
        def test(X,Y,verbose=False):
            X=tuple(sorted(X));Y=tuple(sorted(Y))
            R=M.window(X[0][0]).solve(X,Y)
            C=q.tensor(X,Y)
            degree=max(max(pol) for pol in C.values())
            outputs=[A for A,pol in C.items() for _ in range(pol.get(degree,0))]
            assert degree==R.order and outputs==[tuple(sorted(R.output.elements()))],(X,Y,C,R)
            dimprod=dim(X)*dim(Y)
            assert dimprod==sum(dim(A)*sum(pol.values()) for A,pol in C.items())
            H=outputs[0]
            counts['total']+=1
            counts['lost']+=int(R.bare>degree)
            counts['both']+=int(R.left*R.right>0)
            if verbose:print('PASS',M.name,label(X),'x',label(Y),'bare',R.bare,
                     'lost',R.right,R.left,'degree',degree,'image',label(H),
                     'dims',dim(X),dim(Y),'rank',dim(H),flush=True)
        for x,b,c in M.triples():
            if c[1]!=end:continue
            if f=='F' and end>8:continue
            examples=[((2,0),(2,2),(2,4)),((2,0),(2,0),(2,4)),
                      ((1,0),(1,6),(1,8)),((6,0),(6,6),(6,8)),
                      ((2,0),(6,4),(2,8)),((3,0),(3,2),(3,6))]
            test([x],[b,c],(x,b,c) in examples)
        if end<=5:
            r=Random(175+end)
            for _ in range(50):
                i=r.choice(M.lab)
                W=M.window(i)
                X=[(i,p) for p in range(0,2*r.randint(1,1+end//2),2)]
                Y=r.choices(W.slots(end),k=r.choice([2,3,4]))
                test(X,Y)
        print('PASS through',M.name,end,dict(counts),flush=True)
    if f=='F':
        q=Fast(M.name,10);dim.cache_clear()
        test([(2,0)],[(4,6),(6,10)],True)
    print('PASS totals',M.name,dict(counts),flush=True)
if __name__=='__main__':
    for family in 'GF':run(family)
