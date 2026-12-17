"""Geometry-only predictions over all relative positions with potential interactions."""
from scan import pairs,internal
from incidence import Mesh,exceptional,Counter,describe,strata
from binary import word
from itertools import product

def full(R):
    for X,Y in product(internal(R),repeat=2):
        center = 3 if R.h==12 else 2
        for t in range(2-Y[1][1],R.h+X[1][1]+1):
            if ((X[0][0] in R.adj[center]) + (Y[0][0] in R.adj[center]) + t)%2:
                continue
            A = tuple((i,p+max(-t,0)) for i,p in X)
            B = tuple((i,p+max(t,0)) for i,p in Y)
            if any(2<=q-p<=R.h and R.c(i,j,q-p-1) for i,p in A for j,q in B):
                yield A,B

def main(f):
    R = exceptional(f)
    mesh = Mesh(R)
    stats,examples = Counter(),{}
    for X,Y in full(R):
        M,fields,dim = mesh.equations(X,Y)
        rank,factors = strata(M)
        h = len(fields)-rank
        key = (h,len(factors),max([e for g,e in factors] or [0]))
        stats[key]+=1
        if factors:
            width = max(p for i,p in X+Y)
            if key not in examples or width < examples[key][0]:
                examples[key] = (width,describe(X),describe(Y),str(M),factors)
    print('PREDICTIONS',f,sum(stats.values()),dict(sorted(stats.items())))
    for k,v in sorted(examples.items()):
        print('EXAMPLE',k,v)
if __name__=='__main__':
    for f in 'GF':
        main(f)
