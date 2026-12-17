"""Place one or two probes anywhere inside a resonant simple and compare with 52."""
from diagrams import Fold,Counter
from random import Random
from fast import Fast
def run(f):
    M=Fold(f);w=M.window(1)
    n=Counter()
    for d in [4,5,6]:
        q=Fast(M.name,d)
        rng=Random(11+d)
        S=w.slots(d)
        boxes=[(i,p,t) for i,p in S for t in range(p,d+1,2)]
        for _ in range(60):
            K=rng.choice(boxes)
            L=rng.choice([e for e in boxes if w.commute(K,e)])
            Y=rng.choices(S,k=rng.choice([1,2,3]))
            B=[K,L] if rng.random()<.65 else [K]
            X=[(i,r) for i,p,t in B for r in range(p,t+1,2)]
            z,H=w.product(B,Y)
            assert (z,H)==w.product(reversed(B),Y)
            dct=q.tensor(tuple(X),tuple(Y))
            top=max(max(g) for g in dct.values())
            terms=[U for U,g in dct.items() for _ in range(g.get(top,0))]
            assert top==z and terms==[tuple(sorted(H.elements()))],(B,Y,z,H,dct)
            n['tests']+=1
            n['two']+=int(len(B)>1)
            n['starts inside']+=int(any(min(r for j,r in Y)<p<=max(r for j,r in Y) for i,p,t in B))
            n['lost']+=int(z<sum(w.f(x,y) for x in X for y in Y))
        print('PASS',M.name,'through width',d,dict(n),flush=True)
if __name__=='__main__':
    for f in 'GF':run(f)
