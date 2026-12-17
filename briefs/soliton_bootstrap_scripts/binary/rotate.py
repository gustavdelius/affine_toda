"""Compare projected orders to their dual rotations. Check the path trace
and verify independent graded products in both orientations on small examples."""
from binary import exceptional, Ring, word, describe
from incidence import Mesh, oriented, extreme
from boundary import read, Fast, csv, Counter
import sympy as s
from itertools import product,combinations_with_replacement

def trace_test(R,E):
    length = R.h-2
    def tr(p,q):
        return sum(E.reduce(p+q[1:]).values())
    tests = 0
    for i,j,d in product(R.adj,R.adj,range(length+1)):
        P = E.basis(i,j,d)
        if P:
            Q = E.basis(j,E.star[i],length-d)
            assert len(P)==len(Q)
            assert s.Matrix([[tr(p,q) for q in Q] for p in P]).det()!=0
            tests+=1
    return tests

def rotate(X,Y,h,star):
    t = min(Y[0][1],h+X[0][1])
    return (tuple((j,q-t) for j,q in Y),
            tuple((star[i],p+h-t) for i,p in X))

def bare(R,X,Y):
    return sum(R.c(i,j,q-p-1) for i,p in X for j,q in Y if 2<=q-p<=R.h)

def check(f):
    R = exceptional(f)
    E = Mesh(R)
    print('PASS',f,'perfect path pairings',trace_test(R,E))
    with open(f+'-predictions.csv') as file:
        atlas = {(read(row['X']),read(row['Y'])):row for row in csv.DictReader(file)}
    known = {(X,Y):extreme(C)[0] for X,Y,C in oriented(f,9 if f=='F' else 12)}
    # For all the split span-10 cases the independently checked graded
    # orders are recorded as the third field following the two words.
    with open('boundary.log' if f=='F' else 'stress.log') as file:
        if f=='F':
            add = {(read(t[1]),read(t[2])):int(t[3]) for line in file
                   if (t:=line.split())[0]=='PASS' and t[1]!='span'}
            assert len(add)==16
            known.update(add)
        else:
            assert any('leading 1' in t and '2[0]2[14]' in t for t in file)
            known[((2,0),(2,4)),((2,10),(2,14))] = 1
    count = Counter()
    for (X,Y),row in atlas.items():
        A,B = rotate(X,Y,R.h,E.star)
        mate = atlas.get((A,B),{})
        m,n = bare(R,X,Y),bare(R,A,B)
        assert m>0 and bool(n)==bool(mate)
        d,e = int(row['order']),int(mate.get('order',0))
        assert m-d==n-e and 0<=d<=m
        assert bool(row['extra'])==bool(mate.get('extra'))
        span = int(row['span'])
        if (X,Y) in known:
            assert d==known[X,Y]
            source = 'direct'
        elif (A,B) in known:
            assert d==known[A,B]+m-n
            source = 'dual'
        elif not n:
            assert d==m
            source = 'empty dual'
        else:
            source = 'untested'
        count[source,bool(row['extra'])]+=1
        if row['extra']:
            assert source in ('direct','dual')
            assert (span<=R.h) != (int(mate['span'])<=R.h)
    print('PASS',f,'crossing test of atlas. Order sources',dict(count))

def direct():
    # Compute each product twice, independently of any predicted order.
    for name,central,h in [('A1',1,2),('A3',2,4),('D4',2,6)]:
        q = Fast(name,h+4)
        R = Ring(q.ar,h)
        star = {i:next(j for j in R.adj if R.c(i,j,h-1)) for i in R.adj}
        L = [((central,0),(central,d)) for d in (2,4)]
        L += [((central,0),)]+[((central,0),(j,3)) for j in R.adj[central]]
        n = 0
        for X,Y in product(L,repeat=2):
            A,B = rotate(X,Y,h,star)
            d = extreme(q.tensor(X,Y))[0]
            e = extreme(q.tensor(A,B))[0]
            assert d-e==bare(R,X,Y)-bare(R,A,B)
            n+=1
        print('PASS independently graded crossings',name,n,flush=True)
if __name__=='__main__':
    for f in ('G','F'):
        check(f)
    direct()
