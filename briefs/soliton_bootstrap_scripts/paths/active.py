"""Fused highest words by ranks of multiplication in the graded preprojective algebra.
All calculations in Q or Eisenstein field Q[w]/(w^2+w+1).
"""
from diff import *
import sys
sys.path.insert(0,'../cluster')
from sweep import Sweep
class Eis:
 __slots__=('a','b')
 def __init__(self,a,b=0):self.a,self.b=Q(a),Q(b)
 def __add__(self,x):
    if not isinstance(x,Eis):x=Eis(x)
    return Eis(self.a+x.a,self.b+x.b)
 __radd__=__add__
 def __neg__(self):return Eis(-self.a,-self.b)
 def __sub__(self,x):return self+(-x)
 def __rsub__(self,x):return -self+x
 def __mul__(self,x):
    if not isinstance(x,Eis):x=Eis(x)
    a,b,c,d=self.a,self.b,x.a,x.b
    return Eis(a*c-b*d,b*c+a*d-b*d)
 __rmul__=__mul__
 def inv(self):
    a,b=self.a,self.b
    n=a*a+b*b-a*b
    return Eis((a-b)/n,-b/n)
 def __truediv__(self,x):return self*(x.inv()if isinstance(x,Eis)else 1/Q(x))
 def __rtruediv__(self,x):return self.inv()*x
 def __pow__(self,n):return Eis(1)if n==0 else self*(self**(n-1))
 def __eq__(self,x):
    if isinstance(x,Eis):return self.a==x.a and self.b==x.b
    return self.a==x and not self.b
 def __bool__(self):return bool(self.a or self.b)
 def __repr__(self):return '('+str(self.a)+'+'+str(self.b)+'w)'
def rank(rows):
    return len(rows)-len(ker({i:scale(Q(1),row)for i,row in enumerate(rows)}))
def rawpole(M,a,b):return sum(len(M.K.get((i,j,y-x),()))for i,x in a for j,y in b)
class Order(Mesh):
 def __init__(self,name):
    super().__init__(name)
    self.z=Eis(0,1)if max(self.d)==3 else Q(-1)
    dercheck(self,self.z)
    self.K={key:active(self,V,self.z) for key,V in self.pairs()}
    self.ntests=0
    self.parity={}
    for i,p in Sweep(name,1,0,1).seq:self.parity[i]=p
 def div(self,X,Y,R):
    V=Counter()
    for i in self.I:
        r=Counter({u:v for (k,u),v in R.items()if i==k and v})
        while r:
            g=max(r);t=r[g];d=self.d[i];assert t>0
            V[i,g-d]=t
            for a in range(d):
                u=g-2*a
                assert r[u]>=t,(X,Y,i,u,t,R,r)
                r[u]-=t
                if not r[u]:del r[u]
    U=Counter(X+Y)
    for (i,u),t in V.items():
        U[i,u-self.d[i]]-=t;U[i,u+self.d[i]]-=t
        for j in self.ar[i]:
            if j==i:continue
            a=max(1,self.d[i]//self.d[j])
            for k in range(1-a,a,2):U[j,u+k]+=t
    return Counter({k:v for k,v in U.items()if v}),V
 @lru_cache(None)
 def seed(self,i,x,m):
    anchor=next((j for j,t in self.parity.items()if (t-self.parity[i]-x)%2==0),i)
    S=Sweep(self.name,anchor,0,m)
    S.moves=[t for t in S.moves if t[0][-1]>x]
    assert (i,x)in S.seq
    return S
 def sweep(self,X,Y):
    u=Counter(Y)
    for i,x in reversed(X):
        if not u:u[i,x]+=1;continue
        a=min([x]+[s for j,s in u]);b=max([x]+[s for j,s in u])
        S=self.seed(i,x-a,b-a)
        U=S.head(Counter([(i,x-a)]),Counter({(j,s-a):v for(j,s),v in u.items()}))
        u=Counter({(j,p+a):v for(j,p),v in U.items()})
    return u
 def rankmap(self,X,Y,F):
    L=defaultdict(set)
    for a,b in F:
        i,x=X[a];j,y=Y[b]
        for v in range(x+2,y+1):L[v].add(b)
    R=Counter()
    for v,B in L.items():
        for k in self.I:
            rows=[]
            for b in B:
                j,y=Y[b]
                for p in self.B.get((k,j,y-v),[]):
                    h={}
                    for a in range(len(X)):
                        if (a,b)in F:
                            h.update({(a,u):c for u,c in self.comp(p,F[a,b]).items()})
                    rows.append(h)
            if rows:
                r=rank(rows)
                if r:R[k,v]=r
    return R
 def genericmap(self,X,Y):
    D={}
    for a,(i,x) in enumerate(X):
        for b,(j,y) in enumerate(Y):
            vec={}
            for v in self.K.get((i,j,y-x),[]):
                vec=axpy(vec,self.rng.randint(1,50000000),v)
            if vec:D[a,b]=vec
    return D
 def solve(self,X,Y):
    return self.div(X,Y,self.rankmap(X,Y,self.genericmap(X,Y)))
 def individual(self,info=False):
    data=self.actual()
    total=Counter()
    for key,V in self.pairs():
        i,j,d=key
        n,H=data.get(key,(0,None))
        K=self.K[key]
        assert len(K)==n,(self.name,key,K,n)
        total['raw']+=len(V);total['kernel']+=n
        if n==0:continue
        total['positions']+=1
        X=[(i,0)];Y=[(j,d)]
        assert n<=2
        # Matrix entries are affine in z in (K0 + z*K1). Enough values for all minors.
        cap=max(map(len,self.B.values()))
        R=Counter()
        for t in range(cap+1 if n==2 else 1):
            f=K[0] if n==1 else axpy(K[0],t,K[1])
            R|=self.rankmap(X,Y,{(0,0):f})
        u,v=self.div(X,Y,R)
        assert min(u.values(),default=1)>0 and fmt(u)==H,(self.name,key,H,u,v)
        if info:print(key,'raw',len(V),'kernel',n,'word',fmt(u))
    assert total['positions']==len(data)
    print('PASS exact',self.name,total)
def main():
 for name in ['G2','F4','B3','C4','B6','C7']:
    m=Order(name);m.individual(name=='G2')
if __name__=='__main__':main()
