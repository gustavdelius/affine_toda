"""Signed products for symbolic w. No position rounding or numerical fitting."""
from collections import Counter
from itertools import product
from functools import cache
import sympy as s
from cds import entry
from tree import check

w=s.Symbol('w')
half=s.S.Half
T=6*w+3*half
p=T/3
V,U,Y,Z=2,1,4,3
names={V:27,U:79,Y:378,Z:3732}
period={V:1,U:half,Y:1,Z:half}
seed=[w,3*w+half,2*p,T]
standard=[w+1,3*w+3*half,2*p,T]
def pair(y):
    return [y,T-y]
def translate_pair(blocks,d):
    return [y+u for y in blocks for u in [d,-d]]

@cache
def normal_one(y):
    # lexicographic fundamental interval (-T,T] at w -> +infinity
    a,b = s.expand(y).as_coeff_add(w)
    slope=sum(b)/w
    assert slope.is_Rational and a.is_Rational
    k=int((slope+6)//12)
    m,n=slope-12*k,a-3*k
    if m==-6 and n<=-3*half:
        m,n=m+12,n+3
    if (m,n)==(6,3*half):
        return -1,0,0
    if (m,n)==(0,0):
        return 1,0,0
    o=1 if (m,n)>(0,0) else -1
    return 1,o*(m*w+n),o

def normal(raw):
    n=Counter()
    sig=1
    for y in raw:
        sign,key,power=normal_one(y)
        sig*=sign
        n[key]+=power
    return sig,tuple(sorted([s.sign(u)*x for x,u in n.items() for _ in range(abs(u))],
                            key=lambda x:(x.coeff(w),x.subs(w,0))))
def inverse(raw):
    return [-y for y in raw]
def cds(i,j,scale=(w+half)/2):
    # scale = T/H, scale*B = T/3 - 4*scale. Expanded p.9.
    raw=[]
    for k,l in entry(i,j):
        r=k*T/6+l*scale
        for d in [-1,1]:
            raw.extend(pair(r+d*scale))
            raw.extend(inverse(pair(r+d*(5*scale-T/3))))
    return raw

def vector(ends):
    return [b for y in ends for b in pair(y)+inverse(pair(y+1))]

def from_fusions():
    # Input: charged parent vertices and top-channel rational multipliers
    # in f4_full_20261214/fusion.md section 2. Independent of the mesh.
    F={(V,V):seed}
    def add(i,j,parent,gap,extra=()):
        L=translate_pair(F[parent,j],gap/2)
        for y in extra:
            L.remove(y)
            L.remove(T+y)
        F[i,j]=F[j,i]=L
    a,b,c=w,3*w+half,w+half
    add(U,V,V,b,[a-b/2,b/2])
    add(Y,V,V,a,[a/2])
    add(U,U,V,b)
    add(Y,Y,V,a)
    add(Y,U,V,a)
    add(Z,V,U,c)
    add(Z,U,U,c,[w/2-half/2,w/2+half/2])
    add(Z,Y,U,c)
    add(Z,Z,U,c)
    return F

def from_mesh():
    # Formal monomials u=[w/2], v=[1/4]. Compute determinant and adjugate.
    u,v=s.symbols('u v')
    D=lambda x:x+1/x
    L=s.Matrix([[D(u),-1,0,0],[-1,D(u),-1,0],
                [0,-D(v),D(u*v),-1],[0,0,-1,D(u*v)]])
    delta=s.diag(1,1,D(v),D(v))
    Ns=L.adjugate()*delta
    den=L.det()
    shift=u**12*v**6
    assert s.cancel(den-D(u**4*v**2)+1)==0
    out={}
    for i,j in product(range(4),repeat=2):
        N=s.cancel((1+shift)*Ns[i,j]/den).expand()
        assert s.expand(N-shift*N.subs({u:1/u,v:1/v},simultaneous=True))==0
        records=[]
        for term in s.Add.make_args(N):
            powers=term.as_powers_dict()
            x,y=powers[u],powers[v]
            coeff=term/(u**x*v**y)
            assert coeff.is_Integer and coeff>0
            records.extend([(x+1)*w/2+s.Rational(y,4)]*int(coeff))
        out[[V,Y,Z,U][i],[V,Y,Z,U][j]]=records
    return out

def first_leg(i,ends):
    # Compression by Gamma duplication on the incoming leg only.
    if period[i]==1:
        return list(ends)
    L=list(ends)
    hit=[]
    while L:
        hi=max(L,key=lambda x:(x.coeff(w),x.subs(w,0)))
        L.remove(hi)
        L.remove(hi-half)
        hit.append(hi)
    return hit
def probe(i,ends):
    d=(T-period[i])/2
    upper=first_leg(i,ends)
    assert len(upper)%2==0
    return [b for y in upper for b in pair(y-d)]
def by_spectators(i,j,F):
    # Generate every soliton spectator from 27's. On the first leg the
    # parents V,Y have step 1 and U,Z have step 1/2. Thus the shifted
    # probes use only K_{VV} and K_{UV}.
    b=seed[1]
    a=w
    c=w+half
    parent={Y:V,Z:U}.get(i,i)
    raw=probe(parent,F[parent,V])
    if i in (Y,Z):
        raw=translate_pair(raw,(a if i==Y else c)/2)
    if j!=V:
        raw=translate_pair(raw,(a if j==Y else b)/2)
    if j==Z:
        raw=translate_pair(raw,c/2)
    return raw

def order(raw,x):
    # ord here counts poles positively. Ignore constant blocks.
    n=0
    for y in raw:
        for z,f in [(x-y,1),(x+y,-1)]:
            if s.cancel(z/(2*T)).is_Integer:
                n+=f
    return n

if __name__=='__main__':
    F=from_mesh()
    G=from_fusions()
    check("mesh and fusion lifts including multiplicities",all(Counter(G[k])==Counter(L) for k,L in F.items()))
    check("vector seed",Counter(F[V,V])==Counter(seed))
    for (i,j),ends in sorted(F.items()):
        K=probe(i,ends)
        check(f"K_{i}{j} by spectator fusion",normal(K)==normal(by_spectators(i,j,F)))
        if i==j:
            check(f"scalar transport order 1 at T-s for {names[i]}",
                  order(K,(T-period[i])/2)==1)
        S=translate_pair(K,(T-period[j])/2)
        sg,blocks=normal(S)
        check(f"{names[i]} x {names[j]} -> S_{i}{j}: sign {sg:+d}, {len(blocks)} blocks",
              (sg,blocks)==normal(cds(i,j)))
        if i==j==V:
            check("direct second difference and two-leg fusion",normal(vector(seed))==normal(S))
            print("27 x 27 first breathers",sg,blocks)
    for shift in (0,1):
        check(f"no diagonal agreement at 2T/(w+{shift})",
              all(normal(vector(seed))!=normal(cds(i,i,(w+shift)/2)) for i in range(1,5)))
