"""Exact integer-pair arithmetic for soliton scalar factors and full breather table.
A lift (a,b) is (a*w+b)/4. For blocks use (a*w+b)/8.
No floating point or use of CDS as input to fusion.
"""
from collections import Counter
from itertools import product
from fractions import Fraction as Q
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def mul(x,n):return tuple(a*n for a in x)
def sub(x,y):return add(x,mul(y,-1))
def half(x):
    assert not any(a%2 for a in x)
    return tuple(a//2 for a in x)
def check(name,p):
    print('PASS' if p else 'FAIL',name)
    assert p
T=(24,6)
a,b,c=(4,0),(12,2),(4,2)
def doubled(L,x):return [add(y,mul(x,s)) for y in L for s in [-1,1]]
def fuse(L,angle):
    shifted=doubled(L,half(angle))
    m=Counter(shifted)
    removed=[]
    for p in sorted(m):
        n=min(m[p],m[add(p,T)])
        if n:
            m[p]-=n
            m[add(p,T)]-=n
            removed.extend([p]*n)
    return sorted(m.elements()),removed
# indices in CDS particle order: 1=U,2=V,3=Z,4=Y
L={(2,2):[a,b,(16,4),T]}
steps=[
 ((1,2),(2,2),b,[(-2,-1),(6,1)]),
 ((2,4),(2,2),a,[(2,0)]),
 ((1,1),(1,2),b,[]),
 ((4,4),(2,4),a,[]),
 ((1,4),(1,2),a,[]),
 ((2,3),(1,2),c,[]),
 ((1,3),(1,1),c,[(2,-1),(2,1)]),
 ((3,4),(1,4),c,[]),
 ((3,3),(1,3),c,[])]
for key,parent,angle,rem in steps:
    L[key],r=fuse(L[parent],angle)
    assert r==rem
def get(i,j):return L[tuple(sorted([i,j]))]
def spacing(i):return 2 if i in (1,3) else 4
def compress(lifts,h):
    if h==4:return lifts
    out=[]
    m=Counter(lifts)
    for k in sorted(m):
        if m[k]:
            z=add(k,(0,2))
            assert m[z]>=m[k]
            out.extend([z]*m[k])
            m[z]-=m[k]
            m[k]=0
    return out
def clean(blocks):
    # Reduce arguments mod 2T, invert negative blocks and retain (T)=-1.
    unit=mul(T,2)
    sign=1
    m=Counter()
    for y in blocks:
        while y>unit:y=sub(y,mul(unit,2))
        while y<mul(unit,-1):y=add(y,mul(unit,2))
        if y==(0,0):continue
        if y in (unit,mul(unit,-1)):sign*=-1;continue
        k=1 if y>(0,0) else -1
        m[mul(y,k)]+=k
    return sign,dict(sorted((p,n) for p,n in m.items() if n))
def bsol(i,j):
    # 8 times the breather half angle is 4(T-h_i).
    d=sub(T,(0,spacing(i)))
    args=[]
    for z in compress(get(i,j),spacing(i)):
        p=sub(mul(z,2),d)
        args.extend([p,sub(mul(T,2),p)])
    return args
def bb(i,j):return clean(doubled(bsol(i,j),sub(T,(0,spacing(j)))))
def by_constituents(i,j):
    # Independent route through a single spectator V, then its descendants.
    if j==2:return bsol(i,2)
    if j==1:return doubled(by_constituents(i,2),b)
    if j==4:return doubled(by_constituents(i,2),a)
    if j==3:return doubled(by_constituents(i,1),c)
def cds(i,j):
    # Corrigan, Dorey & Sasaki hep-th/9304065, p.9, first (expanded) list.
    # 8*T/H = 4*w+2, 8*T*B/H=-4. Represent x=rH+s as (r,s).
    A,D=Q(1,3),Q(1,6)
    h=Q(1,2)
    def seq(r,*ss):return [(r,s) for s in ss]
    spec={(1,1):seq(0,1)+seq(A,1),
          (1,2):seq(D,2)+seq(h,2),
          (1,3):seq(0,2)+seq(A,0,2),
          (1,4):seq(0,3)+seq(A,-1,1,3),
          (2,2):seq(0,1)+seq(A,-3,1,3),
          (2,3):seq(D,1,3)+seq(h,1,3),
          (2,4):seq(D,0,2,4)+seq(h,0,2,4),
          (3,3):seq(0,1,3)+seq(A,-1,1,1,3),
          (3,4):seq(0,2,4)+seq(A,-2,0,0,2,2,4),
          (4,4):seq(0,1,3,5)+seq(A,-3,-1,-1,1,1,1,3,3,5)}
    out=[]
    for r,s in spec[tuple(sorted([i,j]))]:
        for u,z in [(r,s),(1-r,-s)]:
            for k in [-1,1]:
                p=add(mul(T,2*u),mul(c,z+k))
                out.extend([p,mul(add(p,(0,4*k)),-1)])
    return clean(out)
if __name__=='__main__':
    for i,j in sorted(L):
        print(str(i)+str(j),'lifts (units 1/4)',get(i,j))
        if i==j:
            h=spacing(i)
            check('single terminal lift '+str(i),compress(get(i,i),h).count(T)==1)
        x=bb(i,j)
        print('  sign and signed blocks (units 1/8)',*x)
        check('CDS S%d%d both directions'%(i,j),x==cds(i,j)==bb(j,i))
    for i,j in product(range(1,5),repeat=2):
        check('spectator fusion B%d x %d'%(i,j),clean(bsol(i,j))==clean(by_constituents(i,j)))
