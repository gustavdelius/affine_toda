"""Bigraded GLS preprojective path spaces in U slots.
Basis via induction on positive degrees. Normal forms and compositions over Q.
Node order as in 34, long first B and F, short first C and G.
"""
from itertools import product
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from random import Random
import csv
class Mesh:
 def __init__(self,name):
    a,n=name[0],int(name[1:]);self.name=name
    D={'B':[2]*(n-1)+[1],'C':[1]*(n-1)+[2],'F':[2,2,1,1],'G':[1,3]}[a]
    self.I=range(1,n+1);self.d=d=[0]+D
    self.h={'B':4*n-2,'C':2*n+2,'F':18,'G':12}[a]
    self.ar={i:[j for j in self.I if abs(i-j)==1 or i==j and d[i]>1]for i in self.I}
    self.rel=defaultdict(list)
    self.rng=Random(43001)
    for i in self.I:
        if d[i]>1:self.rel[i].append({(i,)*(d[i]+1):1})
        r={}
        for j in self.ar[i]:
            if j==i:continue
            if d[i]==d[j]>1:self.rel[j].append({(i,i,j):1,(i,j,j):-1})
            l=max(1,d[i]//d[j])
            for k in range(l):r[(i,)*(1+k)+(j,)+(i,)*(l-k)]=1
        self.rel[i].append(r)
    self.B={};self.C={}
    for g in range(self.h+5):
        for i,j in product(self.I,repeat=2):
            self.build(i,j,g)
            if g>=self.h-1:assert not self.dim(i,j,g)
    self.check()
 def deg(self,i,j):return 2 if i==j else min(self.d[i],self.d[j])
 @lru_cache(None)
 def wt(self,p):return sum(self.deg(i,j) for i,j in zip(p,p[1:]))
 @lru_cache(None)
 def nf(self,p):
    if len(p)==1:return {p:1}
    z=self.C.get(p)
    if z is not None:return z
    return self.apply(self.nf(p[:-1]),p[-1:])
 def apply(self,u,path):
    for j in path:
        v=Counter()
        for p,m in u.items():
            for w,k in self.C[p+(j,)].items():v[w]+=m*k
        u={w:k for w,k in v.items() if k}
    return u
 def build(self,i,j,g):
    if g==0:
        self.B[i,j,g]=[(i,)] if i==j else []
        return
    words=[p+(j,) for k in self.ar[j] for p in self.B.get((i,k,g-self.deg(k,j)),[])]
    piv={}
    if words:
        for r in self.rel[j]:
            p=next(iter(r));k=p[0];h=self.wt(p)
            assert all(u[0]==k and u[-1]==j and self.wt(u)==h for u in r)
            for pre in self.B.get((i,k,g-h),[]):
                con=Counter()
                for path,t in r.items():
                    if len(path)==2:con[pre+(j,)]+=t;continue
                    for e,c in self.nf(pre+path[1:-1]).items():con[e+(j,)]+=c*t
                while True:
                    non=[u for u,c in con.items()if c]
                    if not non:break
                    v=max(non);t=con[v]
                    if v not in piv:
                        piv[v]={u:Q(con[u],t)for u in non};break
                    for u,c in piv[v].items():con[u]-=t*c
    self.B[i,j,g]=sorted(set(words)-set(piv))
    for v in sorted(words):
        if v not in piv:self.C[v]={v:1};continue
        row=Counter()
        for u,t in piv[v].items():
            if u!=v:
                for w,c in self.C[u].items():row[w]-=t*c
        self.C[v]={u:c for u,c in row.items()if c}
 def dim(self,i,j,g):return len(self.B.get((i,j,g),[]))
 def check(self):
    for i,j,g in self.B:
        assert self.dim(i,j,g)==self.dim(j,i,g)==self.dim(i,j,self.h-2-g)
    # null relation on generators and right multiples for associativity
    for j,R in self.rel.items():
        for rel in R:
            c=Counter()
            for v,t in rel.items():
                for w,b in self.nf(v).items():c[w]+=t*b
            assert not any(c.values())
 def rank(self,rows):
    piv={}
    for v in rows:
        d=Counter(v)
        while True:
            non=[u for u,c in d.items()if c]
            if not non:break
            w=max(non);t=d[w]
            if w not in piv:
                piv[w]={u:Q(d[u],t)for u in non};break
            for u,c in piv[w].items():d[u]-=t*c
    return len(piv)
 def comp(self,v,vec):
    a=Counter()
    for p,t in vec.items():
        for w,m in self.nf(v+p[1:]).items():a[w]+=m*t
    return {u:t for u,t in a.items()if t}
 def ranks(self,i,j,d,vec):
    # X=i[0], Y=j[d], gamma:Y->X[1]
    assert all(p[0]==j and p[-1]==i and self.wt(p)==self.h-d for p in vec)
    R=Counter()
    for g in range(d-1):
        for k in self.I:
            cols=[self.comp(v,vec)for v in self.B[k,j,g]]
            a=self.rank(cols)
            if a:R[k,g]=a
    return R
 def decode(self,i,j,d,R):
    m=Counter()
    for g in range(d+1):
        for k in self.I:
            a=R[k,g]+R[k,g-self.h]-sum(self.dim(k,l,g-t)*v for (l,t),v in m.items())
            if a:m[k,g]=a
    for g in range(d+1,self.h+d):
        for k in self.I:
            if R[k,g]+R[k,g-self.h]!=sum(self.dim(k,l,g-t)*v for (l,t),v in m.items()):return None
    U=Counter([(i,0),(j,d)])
    for (k,g),v in m.items():U[k,d-g]-=v
    return {p:u for p,u in U.items() if u}
 def test(self,i,j,d,vec):
    return self.decode(i,j,d,self.ranks(i,j,d,vec))
 def pairs(self):
    for i,j,d in product(self.I,self.I,range(2,self.h+1)):
        V=self.B[j,i,self.h-d]
        if V:yield (i,j,d),V
 def actual(self):
    return {(int(a['i']),int(a['j']),int(a['gap'])):(int(a['order']),a['head'])for a in csv.DictReader(open('../cluster/'+self.name+'.csv'))}
 def generic(self,V):return {v:self.rng.randrange(1,1234567)for v in V}
def fmt(M):
    if M is None:return 'div'
    return '*'.join(('%d[%d]'%v+('' if n>=1 else '(-)'))for v,n in sorted(M.items())for _ in range(abs(n)))or '1'
if __name__=='__main__':
 for name in ['G2','C4','B3','F4']:
    m=Mesh(name);D=m.actual();cnt=Counter()
    for key,V in m.pairs():
        y=m.test(*key,m.generic(V));expected=D.get(key,(0,None))[1]
        t=fmt(y)==expected
        cnt['survive' if expected else 'cancel',t if expected else fmt(y)=='div']+=1
        if name=='G2' or expected and not t:
            print(key,'expected',expected,'generic',fmt(y),'individual',list(map(lambda p:fmt(m.test(*key,{p:1})),V)))
    print(name,cnt)
