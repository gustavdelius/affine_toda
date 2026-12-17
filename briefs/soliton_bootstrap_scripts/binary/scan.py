"""All pairs of top simples with internal order >=2 in a specified slot window.
Output one JSON array per line. Each record includes all grades and dimensions."""
import sys, json, resource
from time import monotonic
from itertools import combinations_with_replacement
from binary import exceptional, Counter, word, adjoint

def internal(R, order=2):
    return [((i,0),(j,d)) for d in range(2,R.h+1) for i in R.adj for j in R.adj
            if R.c(i,j,d-1) >= order]

def shift(X,r):
    return tuple((i,s+r) for i,s in X)

def pairs(R,width):
    shapes = internal(R)
    for X,Y in combinations_with_replacement(shapes,2):
        for t in range(0 if X==Y else -width,width+1):
            if max(X[1][1],t+Y[1][1])-min(0,t) != width:
                continue
            # Bipartition, choosing the central node as colour zero.
            center = 3 if R.h==12 else 2
            if ((X[0][0] in R.adj[center]) + (Y[0][0] in R.adj[center]) + t)%2:
                continue
            yield shift(X,max(0,-t)),shift(Y,max(0,t))

def checked(R,X,Y):
    C = R.tensor(X,Y)
    assert R.tensor(Y,X) == {z:adjoint(f) for z,f in C.items()}
    rows = [(z,sorted(f.items()),R.dimension(z)) for z,f in C.items()]
    assert all(d>0 for z,f,d in rows)
    assert sum(d*a for z,f,d in rows for k,a in f) == R.dimension(X)*R.dimension(Y)
    return rows

def records(filename):
    with open(filename) as f:
        for line in f:
            X,Y,rows = json.loads(line)
            def w(V):
                return tuple(map(tuple,V))
            yield w(X),w(Y),{w(z):dict(f) for z,f,d in rows}

def extreme(C):
    h = max(max(f) for f in C.values())
    return h, Counter({z:f[h] for z,f in C.items() if h in f})

def main(f,lo,hi):
    R = exceptional(f)
    start = monotonic()
    for width in range(lo,hi+1):
        n = 0
        for X,Y in pairs(R,width):
            rows = checked(R,X,Y)
            print(json.dumps([X,Y,rows],separators=(',',':')),flush=True)
            n += 1
            if R.straight.cache_info().currsize>95000:
                R.straight.cache_clear()
            if R.simple.cache_info().currsize>35000:
                R.simple.cache_clear()
        print('PASS',f,'width',width,'unordered',n,'elapsed',round(monotonic()-start,2),
              'max RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,file=sys.stderr,flush=True)

if __name__=='__main__':
    main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
