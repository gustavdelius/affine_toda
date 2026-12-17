"""W (nonadjacent) folds. A gap d and an integer l denote t=d*w/2+l/(2*e).
Internal indices are zero-based, moving vertices first. No previously computed
list, affine dimension, tensor-product character or S-matrix enters the rule.
"""
from collections import Counter
from functools import cache
from math import prod
from itertools import combinations_with_replacement
from dataclasses import dataclass

def add(C,P,delta,sign=1):
    for l,v in P.items():
        C[l+delta]+=sign*v

@dataclass(frozen=True)
class Letter:
    node: int
    sheet: int
    slot: int

class Model:
    def __init__(self,family,size=None):
        # e, local symmetrizers, h, 2e times the constant term of T
        f=family.upper()
        if f=='G':
            e,D,h,K=3,[1,3],6,6
            self.names=('V','A')
            self.dims=(8,29)
        elif f=='F':
            e,D,h,K=2,[1,1,2,2],12,6
            self.names=('V','Y','Z','U')
            self.dims=(27,378,3732,79)
        elif f in ['B','C']:
            n=size
            assert n>=2
            e,h=2,2*n
            D,K=([1]+[2]*(n-1),2*(n-1)) if f=='B' else ([1]*(n-1)+[2],2)
            self.names=tuple(str(j+1) for j in range(n))
            self.dims=None
        else:raise ValueError(f)
        self.f=f
        self.e,self.D,self.h,self.K=e,tuple(D),h,K
        self.n=len(D)
        self.nodes=range(len(D))
        self.orbits=tuple(e//v for v in D)
        self.vertices=[(i,s) for i in self.nodes for s in range(self.orbits[i])]
        self.adj={v:[u for u in self.vertices if abs(u[0]-v[0])==1 and
                    (u[1]==v[1] or self.orbits[u[0]]==1 or self.orbits[v[0]]==1)]
                  for v in self.vertices}
        self.delta=tuple(sum(u-1 for u in D[:i]) for i in self.nodes)
        # Recursion on the short-to-long path with a Laurent polynomial on each node.
        self.P={}
        for j in self.nodes:
            cur=[Counter() for i in self.nodes]
            prev=cur
            for d in range(1,h+3):
                nxt=[]
                for i,a in enumerate(D):
                    z=Counter()
                    if i==j and d in (2,h+2):
                        for k in range(a):z[2*k+(K if d==h+2 else 0)]+=1
                    add(z,prev[i],2*(a-1),-1)
                    for k in (i-1,i+1):
                        if k in self.nodes:
                            m=max(1,a//D[k])
                            for v in range(1-m,m,2):add(z,cur[k],v+a-1)
                    assert min(z.values(),default=0)>=0
                    nxt.append(+z)
                    self.P[i,j,d]=+z
                prev,cur=cur,nxt
            assert not any(cur) and not any(prev)
    def period(self,i,j):
        return 2*self.e//max(self.D[i],self.D[j])
    def raw(self,i,j,d):
        return self.P.get((i,j,d),{})
    def ends(self,i,j,d,l):
        """All direct upper and crossed lower ends in the integer-translate class."""
        def keep(s):
            return sorted(k for k,m in self.raw(i,j,s).items()
                          if (k-l)%(2*self.e)==0 for _ in range(m))
        return keep(d),keep(d+2)
    def order(self,i,j,d,l):
        if not 0<=d<=self.h:return 0
        a,b=self.ends(i,j,d,l)
        return sum(x>=l for x in a)+sum(x<=l for x in b)
    def origin(self,v):
        i,s=v
        return self.delta[i]+2*s
    def phase(self,v,u):
        return self.origin(u)-self.origin(v)
    def endpoints(self,i,j,d,l):
        """Choose sheets at slots 0 and d. Remaining simultaneous sheet choice is a symmetry."""
        for v in [(i,s) for s in range(self.orbits[i])]:
            for u in [(j,s) for s in range(self.orbits[j])]:
                if (self.phase(v,u)-l)%self.period(i,j)==0:return v,u
        raise ValueError('No compatible sheets')
    def tails(self,v,u,d):
        return tuple(map(len,self.ends(v[0],u[0],d,self.phase(v,u))))
    def root(self,v,u,d):
        # Read the initial dimension vector for u[d] from the upper tails.
        return {x:self.tails(x,u,d-((v[0]-x[0])%2))[1] for x in self.vertices}
    @cache
    def reflect(self,v,u,d):
        """The input letters are v[0],u[d], with positive gap in the contact direction."""
        assert 0<d<=self.h and (v[0]-u[0]+d)%2==0
        if d==self.h:
            assert self.tails(v,u,d)[0]==1
            return ()
        return tuple(Letter(*x,p) for x,p in
                     decompose(self.adj, self.root(v,u,d), v, d,
                               lambda x:(x[0]-v[0])%2))
    def word(self,L):
        """L contains cover labels ((node,sheet),slot) in one component.
        For the algebraic reduction only. See REPORT.md for the ordering
        and hypotheses for a leading image."""
        v,d0=min(L,key=lambda z:z[1])
        d=max(t for x,t in L)-d0
        assert d<self.h
        total=Counter({x:0 for x in self.vertices})
        for x,t in L:
            assert (t-d0+v[0]-x[0])%2==0
            total.update(self.root(v,x,t-d0))
        return tuple((x,t+d0) for x,t in
                     decompose(self.adj,total,None,d,lambda x:(x[0]-v[0])%2))
    def affine(self,i,j,d,l):
        """Species and evaluation phases relative to low leg, modulo individual periods."""
        if not self.order(i,j,d,l):raise ValueError('No pole')
        v,u=self.endpoints(i,j,d,l)
        if d==0:
            return ((self.names[i],0,0),(self.names[j],0,l%(2*self.orbits[j])))
        # A moving output relative to a fixed low leg requires an absolute sheet
        # choice for that leg. Match the given l, allowing a simultaneous shift.
        low=(self.origin(u)-l) if self.orbits[i]==1 else self.origin(v)
        return tuple((self.names[a.node],a.slot,
                      (self.origin((a.node,a.sheet))-low)%(2*self.orbits[a.node]))
                     for a in self.reflect(v,u,d))
    def rank(self,out):
        return prod(self.dims[self.names.index(a)] for a,_,_ in out)
    def classes(self):
        for i,j in combinations_with_replacement(self.nodes,2):
            for d in range(self.h+1):
                step=self.period(i,j)
                for l in range(step):
                    a,b=self.ends(i,j,d,l)
                    if a or b:yield i,j,d,l
    def family(self,i,j,d,l):
        # Maximal intervals on the arithmetic progression, including infinite tails.
        S=self.period(i,j)
        a,b=self.ends(i,j,d,l)
        assert a or b
        prod_range=range(l-S*((l+S)//S+1),self.K+2*S+1,S)
        out=[]
        for t in prod_range:
            p=self.order(i,j,d,t)
            if not out or p!=out[-1][2]:out.append([t,t,p])
            else:out[-1][1]=t
        out[0][0]=out[-1][1]=None
        return [tuple(x) for x in out if x[2]]

def decompose(adj,root,v,d,parity):
    """Also works directly on ADE. Use the dimension vector of the last
    letter on a slice with v a sink. No quantum or cluster data are read."""
    a=dict(root)
    if v is not None:a[v]+=1
    answer=[]
    for p in range(d+1):
        for x in adj:
            if parity(x)!=p%2:continue
            z=a[x]-sum(a[y] for y in adj[x])
            if z>0:answer.extend([(x,p)]*z)
            a[x]=max(0,-z)
    assert not any(a.values())
    return tuple(answer)
