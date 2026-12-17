"""Pass through the interval coordinates and test the short string inputs."""
import sys
from pathlib import Path
from binary import exceptional, describe, word, Counter, adjoint
from scan import extreme, pairs
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'intervals'))
from wave import Window

def window(R):
    centre = 3 if R.h==12 else 2
    return Window(R.adj,{i:int(i not in R.adj[centre]) for i in R.adj},R.h)

def product(R,P,I,J):
    X,Y = [word(P.decode(C).elements()) for C in (I,J)]
    return R.tensor(X,Y)

def test(f):
    R = exceptional(f)
    P = window(R)
    checks = 0
    for i in R.adj:
        W = P.flip() if P.color[i] else P
        for j in R.adj:
            for q in range(2,R.h+5):
                if q%2!=W.color[j]:
                    continue
                r = q%2
                B = tuple((j,t) for t in range(r,q,2))
                H = word(B[:-1]+tuple((k,q-1) for k in R.adj[j]))
                assert W.probe((j,r,q-2),[(j,q)])==(1,Counter(H))
                for A in (B,B+((j,q),)):
                    assert W.probe((i,0,0),A)==(0,Counter(((i,0),)+A))
                    assert W.probe((j,r,A[-1][1]),[(i,0)])==(0,Counter(((i,0),)+A))
                checks+=1
    print('PASS',f,'short exchanges and commuting prefixes',checks)
    seen = set()
    for X,Y in {U for width in range(4, (10 if f=='F' else 13)) for U in pairs(R,width)}:
        T = P if not (P.color[X[0][0]]+X[0][1])%2 else P.flip()
        for L in X,Y:
            assert T.decode(T.intervals(L))==Counter(L)
            seen.add(L)
    print('PASS',f,'interval inversion on all translated inputs',len(seen))
    if f=='G':
        X,Y = ((2,0),(2,4)),((2,6),(2,10))
    else:
        X,Y = ((6,0),(3,7)),((3,3),(3,7))
    if P.color[X[0][0]]:
        P=P.flip()
    I,J = [P.intervals(A) for A in (X,Y)]
    C = product(R,P,I,J)
    print('CONTACT',f,'inputs',R.dimension(X),R.dimension(Y),'N',R.N(X,Y))
    ranks = Counter()
    for z,g in C.items():
        d = R.dimension(z)
        print(describe(z),g,d)
        for k,m in g.items():
            ranks[k]+=m*d
    assert sum(ranks.values())==R.dimension(X)*R.dimension(Y)
    assert product(R,P,J,I)=={z:adjoint(g) for z,g in C.items()}
    n,Z = extreme(C)
    assert n==1 and len(Z)==2
    print('PASS',f,'ranks',dict(ranks),'naive order',sum(P.f(u,v) for u in X for v in Y))

if __name__=='__main__':
    test('G')
    test('F')
