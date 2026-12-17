"""Stage 23 primitive on exceptional W inputs, and stage 82 fork/path charts.
Represent angles as (A*w+B)/(2e). All congruences use integer arithmetic.
"""
from itertools import product
from functools import cache
from signs import mp,cds,residue
from mixed import from_fusions,w

def sub(a,b):return a[0]-b[0],a[1]-b[1]
def grid(e):
    unit=2*e
    t=(6*unit,6) if e==2 else (3*unit,6)
    b=(3*unit,2) if e==2 else (unit,0)
    A=[(unit,0),b,(4*unit,4),t] if e==2 else [b,(2*unit,2),(2*unit,4),t]
    @cache
    def coeff(x,ends):
        total=0
        for a,c in ends:
            for y,sg in [((a-unit,c),1),((-a,-c),-1)]:
                l,n=sub(x,y)
                q,r=divmod(l,2*t[0])
                offset=n-2*q*t[1]
                if not r and offset>=0 and offset%unit==0: total+=sg
        return total
    def weight(i,j):
        return coeff(sub(i,j),tuple(A))
    for n in range(1,40):
        d=sub(b,(0,2*n))
        H=(b[0]+d[0],b[1]+d[1])
        E=(0,0)
        X=[d,H];Y=[E,b]
        assert [sum(weight(a,c) for a,c in product(x,y)) for x,y in product((X,Y),repeat=2)]==[1,0,-1,1]
        if n%e:
            basis=[[E],[b],[d],[H]]
            arrows={(0,1),(0,3),(2,3)}
        else:
            k=n//e
            D=[sub(b,(0,j*unit)) for j in range(k+1)]
            basis=[[E],[d],[H]]+[[D[j],D[j+1]] for j in range(k)]
            arrows={(0,1),(1,2),(1,2+k)}|{(i,i-1) for i in range(4,3+k)}
        for i,L in enumerate(basis):
            for j,R in enumerate(basis):
                chi=sum((-1)**(a+c)*weight(x,y) for (a,x),(c,y) in product(enumerate(L),enumerate(R)))
                assert chi==(i==j)-int((i,j) in arrows),(e,n,i,j)
    print('PASS Euler path and fork for levels 1..39, lacing',e)
    if e==2:
        path=[2,4,3,1]
        h=[(0,0),(-2,0),(-4,0),(-6,-1)]
        assert all((4*v.coeff(w)).is_Integer and (4*v.subs(w,0)).is_Integer for L in from_fusions().values() for v in L)
        endpoints={ij:tuple((int(v.coeff(w)*4),int(v.subs(w,0)*4)) for v in L)
                   for ij,L in from_fusions().items()}
        for i,j in product(range(4),repeat=2):
            a,c=sub(h[i],h[j])
            for n in range(-45,46):
                assert coeff((a,c+2*n),endpoints[path[i],path[j]])==int(i<=j and n>=0 and n%([2,2,1,1][j])==0)
        print('PASS 23 (3) vs 40 (4) F4, all 16 ordered nodes, grade differences -45..45')
def switch():
    for omega in (mp.sqrt(17),mp.e):
        T=3*omega+1
        H=6*T/(T+1)
        d=mp.pi/(6*T);M=2*mp.cos(mp.pi/H)
        for ij,t,a,b,level in [(12,3*omega/2+mp.mpf(1)/3,M,1,2),(22,omega,M,M,3)]:
            val=residue(cds(ij,H),H,t*H/T)
            assert abs(a*a+b*b+2*a*b*mp.cospi(t/T)-(mp.sin(level*d)/mp.sin(d))**2)<1e-60
            print('PASS G2 continued direct mass and simple pole',ij,level,mp.nstr(val,7))
if __name__=='__main__':
    grid(2);grid(3);switch()
