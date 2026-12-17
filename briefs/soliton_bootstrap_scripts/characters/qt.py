"""Small independent (q,t) character calculator for simply laced quantum loop categories.
Only roots whose two incident end slots lie in the requested window are retained.
Tuples W of letters, V of deducted simple roots, Laurent polynomials as dicts exponent:coefficient.
"""
from itertools import product
from collections import Counter,defaultdict
from functools import lru_cache
from heapq import heappush,heappop
def union(x,y):return tuple(sorted(x+y))
def shift(f,d):
    if d==0:return f
    return {s+d:b for s,b in f.items()}
def mul(f,g,d=0):
    if len(f)==1 and f.get(0)==1:return shift(g,d)
    if len(g)==1 and g.get(0)==1:return shift(f,d)
    r=defaultdict(int)
    for a,b in f.items():
        for c,e in g.items():r[a+c+d]+=b*e
    return {a:c for a,c in r.items() if c}
def add(f,g,sgn=1):
    if not g:return f
    r=dict(f)
    for k,h in g.items():
        z=r.get(k,0)+sgn*h
        if z:r[k]=z
        elif k in r:del r[k]
    return r
def aug(M,v,f,sign=1):
    f=add(M.get(v,{}),f,sign)
    if f:M[v]=f
    elif v in M:del M[v]
def fmt(x):return '*'.join(f"{i}[{s}]" for i,s in x)or '1'
def poly(f):return '+'.join((str(b)if a==0 else (str(b)+'*' if b!=1 else '')+'t^'+str(a))for a,b in sorted(f.items()))
unit={0:1}
identity={():unit}
class Qt:
 def __init__(self,name,end):
    n=int(name[1:]);self.name=name;self.n=n;self.I=range(1,n+1);self.end=end
    branch={'A':n-1,'D':n-2,'E':3}[name[0]]
    self.ar={i:[j for j in self.I if (max(i,j)<n and abs(i-j)==1) or {i,j}=={branch,n}]for i in self.I}
    self.traces=Counter()
 @lru_cache(maxsize=120000)
 def mon(self,X,v):
    r=Counter(X)
    for i,p in v:
        r[i,p-1]-=1;r[i,p+1]-=1
        for j in self.ar[i]:r[j,p]+=1
    return {k:z for k,z in r.items()if z}
 def power(self,X,v,Y,w):
    a=self.mon(X,v)
    return sum(Y.count((i,p+1))-Y.count((i,p-1))for i,p in v)+sum(a.get((i,p-1),0)-a.get((i,p+1),0)for i,p in w)
 def charprod(self,X,F,Y,G,through=None):
    Z=union(X,Y)
    R={}
    for v,f in F.items():
        for w,g in G.items():
            u=union(v,w)
            if through is not None and any(c<0 and s<=through for (i,s),c in self.mon(Z,u).items()):continue
            aug(R,u,mul(f,g,self.power(X,v,Y,w)))
    return R
 @lru_cache(None)
 def singlecolour(self,Y):
    H=identity;Z=()
    for i,p in Y:
        if p+1>=self.end:
            H=self.charprod(Z,H,((i,p),),identity);Z+=((i,p),);continue
        H=self.charprod(Z,H,((i,p),),{():unit,((i,p+1),):unit})
        Z+=((i,p),)
    return H
 @lru_cache(None)
 def fundamental(self,x):
    X=(x,)
    def zero():return {}
    heap=[(0,())];known={()}
    pred={i:defaultdict(zero)for i in self.I}
    F={}
    while heap:
        l,v=heappop(heap);m=self.mon(X,v)
        neg={i for (i,s),a in m.items() if a<0}
        if not v:f=unit
        elif neg:
            f=pred[min(neg)][v]
            assert all(f==pred[i][v]for i in neg),(x,v,m,{i:pred[i][v]for i in neg},f)
        else:f={}
        if f:
            assert all(a>0 and f.get(-d)==a for d,a in f.items()),(x,v,f)
            F[v]=f
        for i in self.I:
            if i in neg:continue
            g=add(f,pred[i][v],-1)
            if not g:continue
            Y=tuple(sorted((k,s)for (k,s),a in m.items() if i==k for c in range(a)))
            for w,h in self.singlecolour(Y).items():
                if not w:continue
                u=union(v,w)
                pred[i][u]=add(pred[i][u],mul(g,h))
                if u not in known:known.add(u);heappush(heap,(len(u),u))
    self.traces['fund']+=1
    return F
 @lru_cache(None)
 def std(self,X,dom=True):
    R=identity;Z=()
    for i,p in sorted(X,key=lambda a:a[::-1]):
        R=self.charprod(Z,R,((i,p),),self.fundamental((i,p)),p-1 if dom else None)
        Z=union(Z,((i,p),))
    if dom:R={v:f for v,f in R.items() if all(a>=0 for a in self.mon(X,v).values())}
    self.traces['std']+=1
    self.traces['terms']+=len(R)
    return R
 def label(self,X,v):
    A=self.mon(X,v)
    assert all(c>=0 for c in A.values())
    return tuple(sorted(a for a,c in A.items()for j in range(c)))
 @lru_cache(None)
 def canonical(self,X):
    """Compute dominant part of simple and expansion of simple in standards."""
    R=dict(self.std(X));C={():unit}
    heap=[(len(v),v) for v in R if v];heap.sort();done=set()
    while heap:
        l,v=heappop(heap)
        if v in done:continue
        done.add(v)
        f=R.get(v,{})
        h={abs(d):f.get(-abs(d),0)-f.get(abs(d),0)for d in f if d and f.get(d)!=f.get(-d)}
        if h:
            C[v]=h
            for w,g in self.std(self.label(X,v)).items():
                u=union(v,w);aug(R,u,mul(h,g))
                if w:heappush(heap,(len(u),u))
        assert all(R[v].get(-k)==c and c>0 for k,c in R.get(v,{}).items())
    return R,C
 def decompose(self,W,F):
    R=dict(F);C={}
    while R:
        v=min(R,key=len);f=R[v]
        A=self.label(W,v)
        assert all(c>0 for c in f.values()),(W,A,v,f)
        C[A]=f
        for w,g in self.canonical(A)[0].items():aug(R,union(v,w),mul(f,g),-1)
    return C
 @lru_cache(None)
 def simple(self,X):
    S={}
    for v,f in self.canonical(X)[1].items():
        for u,g in self.std(self.label(X,v),False).items():
            aug(S,union(v,u),mul(f,g))
    assert all(c>0 and f.get(-k)==c for f in S.values()for k,c in f.items())
    return S
 def tensor(self,X,Y):
    X=tuple(sorted(X));Y=tuple(sorted(Y))
    A=self.simple(X);B=self.simple(Y)
    R=self.charprod(X,A,Y,B,self.end)
    return self.decompose(union(X,Y),R)
if __name__=='__main__':
 for typ,i,s in [('A1',1,2),('D4',2,4),('D5',3,6),('E6',3,4),('E6',3,6),('E6',3,8)]:
    q=Qt(typ,s)
    X=((i,0),(i,s))
    print(typ,X,'truncated',len(q.fundamental(X[0])),len(q.simple(X)),'std',len(q.std(X)))
    print("elementary",[(fmt(k),poly(f))for k,f in q.decompose(X,q.std(X)).items()])
    C=q.tensor(X,X)
    print("square",len(C),q.traces,[(fmt(k),poly(f))for k,f in C.items()],flush=True)
