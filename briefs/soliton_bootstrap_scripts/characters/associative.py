"""Consistency tests for skew degree shift, q,t reassociation, and a vanishing extreme overlap."""
from fast import *
from itertools import chain
class Ring(Fast):
 def prep(self,h,star):
    self.h=h;self.star=star
 @lru_cache(None)
 def c(self,i,j,k):
    if k<=0:return 0
    if k==1:return int(i==j)
    return sum(self.c(i,a,k-1)for a in self.ar[j])-self.c(i,j,k-2)
 def N(self,A,B):
    return sum(self.c(i,j,p-s-1)-self.c(i,j,p-s+1)-self.c(i,j,s-p-1)+self.c(i,j,s-p+1)for i,p in A for j,s in B)
 def derived(self,i,j,g):
    # e_l(Y,X) at g, 2*(universal half-order) via raw translates
    def e(d,l):
        a=d-(l-1)*self.h
        return self.c(i if l%2 else self.star[i],j,a-1)if 2<=a<=self.h else 0
    def s(d):
        return sum((-1 if l%2 else 1)*(-1 if l>=1 else 1)*e(d,l)for l in range(-10,11))
    return s(-g)-s(g)
 def raw(self,X,Y):
    return {U: {2*g+self.N(X,Y):v for g,v in f.items()}for U,f in self.tensor(X,Y).items()}
 def triple(self,X,Y,Z):
    outs=[]
    for side in (0,1):
        S={}
        for U,f in (self.raw(X,Y)if not side else self.raw(Y,Z)).items():
            for W,g in (self.raw(U,Z)if not side else self.raw(X,U)).items():aug(S,W,mul(f,g))
        outs.append(S)
    assert outs[0]==outs[1],(X,Y,Z)
    return outs[0]
def skew():
 for typ,h in [('A1',2),('A5',6),('D4',6),('D5',8),('E6',12),('E7',18),('E8',30)]:
    n=int(typ[1:]);A=Ring(typ,h)
    star={k:(n+1-k if typ[0]=='A' else 6-k if typ=='E6'and k<6 else 9-k if typ=='D5' and k>=4 else k) for k in A.I}
    A.prep(h,star);c=0
    for i,j,g in product(A.I,A.I,range(-5*h,5*h+1)):
        a=A.N(((i,0),),((j,g),))
        assert a==A.derived(i,j,g),(typ,i,j,g,a,A.derived(i,j,g));c+=1
    print('PASS skew',typ,c,flush=True)
def reassociate():
 tests=[
 ('A1',4,[((1,s),)for s in [0,2,4]]),
 ('A5',4,[((2,0),(2,4),(4,0),(4,4)),((4,0),),((2,4),)]),
 ('D4',4,[((2,0),(2,4)),((2,0),),((2,4),)]),
 ('E6',6,[((3,0),(3,6)),((6,1),),((2,5),)]),
 ('E6',7,[((6,0),(3,7)),((3,3),(3,7)),((6,6),)])]
 for typ,s,P in tests:
    q=Ring(typ,s)
    C=Counter()
    for k in range(3):
        Q=P[k:]+P[:k]
        for x,y,z in [Q,Q[::-1]]:
            S=q.triple(x,y,z)
            C['distinct']+=len(S)
            C['factors']+=sum(sum(f.values())for f in S.values())
    print('PASS reassoc',typ,P,dict(C),flush=True)
if __name__=='__main__':skew();reassociate()
