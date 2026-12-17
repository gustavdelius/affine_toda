"""Degreewise visible dimension checks and orbit degree-to-endpoint identity."""
from matrix import Algebra
from collections import Counter
from itertools import product
for f,n in [('G',2),('F',4)]+[(f,n) for f in 'BC' for n in range(2,10)]:
    C=Algebra(f,n)
    r,b=C.h//2,C.b
    count=0
    def coeffs(i,j):
        v=Counter()
        for m in range(r):
            for t,c in C.rows[m,i,j].items():
                v[t+m]+=c
        return v
    for i,j in product(range(n),repeat=2):
        a,z=coeffs(i,j),coeffs(j,i)
        assert {r+b-1-u:c for u,c in a.items()}==dict(z)
        assert all(v>0 and 0<=u<r+b for u,v in a.items())
        for k in range(1,r):
            g=j-i+2*k
            if 0<=g<=2*r:
                for t in range(-2*C.e,2*b+2*C.e):
                    H,E,o=C.contact(i,j,k,t)
                    deg=(i,t%C.r[i]);q=(j,0)
                    assert o==C.f[deg,q,g]
                    assert 0<=E<=o and 0<=H<=C.f[deg,q,g+2]
                    count+=1
    print('PASS orbit pairing',f,n,count,flush=True)
    i=n-1
    if f=='G':
        for k in [1,2]:
            print('triality gap',2*k,'(n, Hom, Ext, normalized order)')
            print([(t,*C.contact(i,i,k,t))for t in range(-2,7)])
    if f=='F':
        for t in range(-20,23):
            assert C.contact(i,i,3,t)==(int(t>=1),int(t<=2),1)
        print('PASS F fixed terminal 79 gap 6, residues −20 through 22')
