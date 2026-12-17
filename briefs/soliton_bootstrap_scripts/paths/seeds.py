"""Random seeds (including non-box variables). Compare generic rank against
tropical g-addition, and Hom against tropical principal-coefficient F recursions.
Independent of the restricted paths in the old prefix tests.
"""
import sys
from two import Order, Mesh, Q, prod, ker, axpy, qder, mat, twist, scale, rawpole, Sweep, fmt
from tropical import diagram
import numpy as np
from random import Random
from itertools import product
from collections import Counter, defaultdict

class SimplyLaced(Order):
 def __init__(self,name):
    a,n=name[0],int(name[1:]);self.name=name
    self.I=range(1,n+1);self.d=[0]+[1]*n;self.z=Q(1)
    self.h=n+1 if a=='A' else 2*n-2 if a=='D' else {6:12,7:18,8:30}[n]
    self.ar=diagram(name)[1]; self.rel=defaultdict(list)
    self.star={i:(n+1-i if a=='A' else
                  2*n-1-i if a=='D' and n%2 and i>=n-1 else
                  6-i if name=='E6' and i<6 else i) for i in self.I}
    self.rng=Random(46001)
    for i in self.I:
        if self.ar[i]:self.rel[i].append({(i,j,i):1 for j in self.ar[i]})
    self.B={};self.C={}
    for g in range(self.h+1):
        for i,j in product(self.I,repeat=2):
            self.build(i,j,g)
            if g>=self.h-1:assert not self.dim(i,j,g)
    self.K={}
    for i,j,g in self.B:
        n=self.dim(j,self.star[i],g)
        assert n==self.dim(i,j,self.h-2-g)
        if n:self.K[i,j,self.h-g]=self.B[j,self.star[i],g]
 def __repr__(self):return self.name

def mesh(name):
    if name[0] in 'ADE': return SimplyLaced(name)
    m=Order(name);m.star={i:i for i in m.I};return m

def solve(m,X,Y,wrong=False):
    Z=X if wrong else [(m.star[i],u) for i,u in X]
    # independent generic choices, so sample the already Nakayama-twisted matrix
    A=mat(m,Y);B=mat(m,Z);rows={}
    for l,(i,t) in enumerate(Z):
        for b,(j,s) in enumerate(Y):
            for p in m.B.get((j,i,m.h+t-s),[]):
                row={(b,l,v):r for v,r in qder(m,p,m.z).items()}
                for (a,w),L in A.items():
                    if w==b: row.update({(a,l,v):r for v,r in prod(m,L,{p:1}).items()})
                for (w,k),L in B.items():
                    if w==l: row.update({(b,k,v):r for v,r in prod(m,{p:-twist(m,p)},L).items()})
                rows[b,l,p]=scale(Q(1),row)
    K=ker(rows);G={};W=defaultdict(dict)
    for u in K:G=axpy(G,m.rng.randint(1,10**8),u)
    for (b,l,p),v in G.items():W[l,b][p]=v
    U,V=m.div(X,Y,m.rankmap(Z,Y,W))
    return len(K),U,V

def column_seed(m,end):
    S=Sweep(m.name,1,0,end)
    I=[(k,p-m.d[k]) for k,p in S.seq]
    mut=[u for u,(i,t) in enumerate(I) if (i,t-2*m.d[i]) in I]
    n=len(I)
    B=np.zeros((n,n),dtype=object)
    for u,(i,p) in enumerate(I):
        for v,(j,q) in enumerate(I):
            if i==j:d=2*m.d[i]
            elif i in m.ar[j]:d=-max(m.d[i],m.d[j])
            else:continue
            if q==p+d:B[v,u]=1;B[u,v]=-1
    return S,I,mut,B

def pos(v):return np.maximum(v,0)

def path(m,mut,B,steps):
    # Fully integer B with principal coefficient rows appended
    n=len(B); B=np.vstack((B,np.eye(n,dtype=object)));P=[]
    for _ in range(steps):
        k=m.rng.choice(mut)
        c=B[:,k].copy();r=B[k,:].copy()
        u=np.flatnonzero(c);v=np.flatnonzero(r)
        P.append((k,[(a,c[a]) for a in u if a<n],[(a-n,c[a])for a in u if a>=n]))
        B[np.ix_(u,v)]+=np.outer(pos(c[u]),pos(r[v]))-np.outer(pos(-c[u]),pos(-r[v]))
        B[:,k]*=-1;B[k,:]*=-1
    return P

def gg(P,g,back=False):
    v=g.copy()
    for k,c,_ in reversed(P) if back else P:
        z=v[k]
        if not z:continue
        for j,a in c:
            if (a*z>0) != back:v[j]+=abs(a)*z
        v[k]=-z
    return v

def ff(P,g):
    v=g*0
    for k,c,r in P:
        def arm(s):
            return sum(v[j]*max(0,s*a) for j,a in c)+sum(g[j]*max(0,s*a) for j,a in r)
        v[k]=max(arm(1),arm(-1))-v[k]
    return v

def check(name,count,lengthcap=16):
    m=mesh(name)
    S,I,mut,B=column_seed(m,min(m.h+5,lengthcap))
    n=len(I);stats=Counter()
    def g(W):
        A=Counter(W)
        return np.array([A[i,p]-A[i,p-2*m.d[i]] for i,p in S.seq],dtype=object)
    def pre(v):
        return S.word(Counter(dict(zip(S.suffix,v))))
    prefix_suffix=set(S.suffix+S.prefix)
    for t in range(count):
        P=path(m,mut,B,m.rng.randint(2,len(mut)+4))
        x=np.zeros(n,dtype=object)
        for k in m.rng.choices([u for u,c,r in P],k=m.rng.randint(1,2)):x[k]+=1
        gx=gg(P,x,True)
        X=list(pre(gx).elements())
        if len(X)>18:
            stats['skipped_size']+=1
            continue
        assert np.array_equal(g(X),gx)
        Y=m.rng.choices(S.seq,k=m.rng.randint(2,9))
        gy=g(Y)
        gt=gg(P,gy)
        H=pre(gg(P,gt+x,True));o=x.dot(ff(P,gy))
        q,U,V=solve(m,X,Y)
        v=np.array([V[u] for u in I],dtype=object)
        assert sum(v)==sum(V.values()) and all(I[k] in (set(I[u]for u in mut)) for k in np.flatnonzero(v))
        assert np.array_equal(g(U),gx+gy+B@v)
        assert H==U and q==o,(name,X,Y,o,q,fmt(H),fmt(U),P)
        assert o<=rawpole(m,X,Y)
        stats['passed']+=1
        stats['pole']+=int(o>0); stats['loss']+=int(o<rawpole(m,X,Y))
        stats['max_order']=max(stats['max_order'],o)
        if len(set(i for i,p in X))>1 and sum(x)==1:
            stats['nonbox_single']+=1
        if m.star!={i:i for i in m.I}:
            p,T,_=solve(m,X,Y,True)
            stats['no_star_fails']+=int((p,T)!=(o,H))
    print('PASS',name,dict(stats),flush=True)
if __name__=='__main__':
 for name in ['A1','A2','A5','D4','D5','E6','B2','G2','C4','F4','B4','E7','E8']:
    check(name,120 if name in ('E7','E8') else 300)
