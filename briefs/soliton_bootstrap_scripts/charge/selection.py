"""Actual subspaces of F3^2. Quotients are held by their preimages."""
from itertools import product
from math import pi,sqrt
from cmath import exp
from pathlib import Path
import subprocess,sys

O=frozenset([(0,0)])
plane=frozenset(product(range(3),repeat=2))
u,v,h,g=lines=[frozenset((x*t%3,y*t%3) for t in range(3)) for x,y in [(1,0),(0,1),(1,1),(1,2)]]
allspaces=[O,*lines,plane]
def flags(k):
    # (ambient, kernel), all arrows induced by id on the common plane.
    A=[(plane,u),(plane,O),(plane,O)]+[(h,O)]*(k-2)
    B=[(plane,plane),(plane,v)]+[(plane,O)]*(k-1)
    def choices(pair):
        J,K=pair
        return [(L,{1:0,3:1,9:2}[len(L)//len(K)]) for L in allspaces if K<=L<=J]
    def rec(i,a,b,x,y):
        if i>k:
            yield (x,y)
            return
        for (L,s),(M,t) in product(choices(A[i]),choices(B[i])):
            if i and (not L<=a or not M<=b):continue
            if i and not L<=M:continue
            yield from rec(i+1,L,M,x+(s,),y+(t,))
    return set(rec(0,None,None,(),()))
def thin(k,kind):
    a,b,c=(1,3,1) if kind=='X' else (0,k+1,2)
    return {(tuple(int(a<=t<x) for t in range(k+1)),tuple(int(c<=t<y) for t in range(k+1)))
            for x in range(a,b+1) for y in range(c,k+2) if x<=y}

def test():
    p0=sqrt(5/3)+1/3
    for k in (3,4):
        dims=[thin(k,'X'),thin(k,'Y'),flags(k)]
        def weights(p):
            d=pi/(3*p)
            z=exp(-1j*d)
            S=-exp(1j*pi/3)
            def charge(pair):
                return sum(s*sum((a-(row[i-1] if i else 0))*z**i for i,a in enumerate(row)) for s,row in zip((S,1),pair))
            out=[]
            for D,phi in zip(dims,(-2,-p-1,-(p+3)/2)):
                full=max(D,key=lambda pair:sum(map(sum,pair)))
                f=exp(-1j*d*phi)
                assert (f*charge(full)).real>0 and abs((f*charge(full)).imag)<1e-12
                out.append(min((f*charge(a)).imag for a in D if a!=full and sum(map(sum,a))))
            return out
        target=[.474304,.391721,.180864] if k==3 else [.474304,.159622,-.040932]
        assert all(abs(x-y)<1e-6 for x,y in zip(weights(p0),target))
        print('PASS k',k,'min X,Y,C',weights(p0),'distinct dimensions',list(map(len,dims)))
        for j in range(101,231):
            p=j/100
            vals=weights(p)
            if p==2:assert abs(vals[-1])<1e-10
            else: assert (vals[-1]>1e-10)==((k==3 or p>5/3) and p<2),(k,p,vals)
            if 1.5<p<2:assert min(vals[:2])>1e-10
        print('PASS grid 1.01..2.30 k',k,'including 2 and both sides of 5/3')

def controls():
    path=Path(__file__).resolve().parents[1]/'pairing'/'test.py'
    r=subprocess.run([sys.executable,'-Bu',str(path)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    print(r.stdout,end='')
    r.check_returncode()
    vals={f[2]:(float(f[4]),float(f[6])) for f in map(str.split,r.stdout.splitlines()) if f[:2]==['PASS','braid']}
    assert set(vals)=={'V','A','G','G*','M6'}
    for label,(paired,single) in vals.items():
        assert paired<1e-7 and (single<1e-7 if label=='G' else single>.8)
    print('PASS explicit unpaired controls including the G exception')
if __name__=='__main__':
    test()
    controls()
