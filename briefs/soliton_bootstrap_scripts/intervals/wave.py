"""Forward order and simple head of prefix KR products vs arbitrary highest labels.
Simply laced cover. Vertex names may be any hashable objects. Slot origin 0.
No seed construction, path bases or cluster data. See REPORT.md for hypotheses."""
from collections import Counter
from dataclasses import dataclass

def pos(x):return max(0,x)
def neg(x):return max(0,-x)

@dataclass
class Result:
    order:int
    output:Counter
    mesh:Counter
    # The per-letter and within-string contributions to lost order.
    right:int
    left:int
    bare:int

class Window:
    def __init__(self,adj,parity,h):
        self.adj=adj
        self.color=parity
        self.h=h
        assert all(parity[x]!=parity[y] for x in adj for y in adj[x])
        self.vertices=tuple(adj)
        self.row=[tuple(i for i in adj if parity[i]==t) for t in (0,1)]
        # C_0=0, C_1=I. No q-character data.
        C=[Counter(),Counter({(i,i):1 for i in adj})]
        for t in range(2,h+1):
            R=Counter({(i,j):sum(C[-1][k,j] for k in adj[i])-C[-2][i,j] for i in adj for j in adj})
            assert min(R.values())>=0
            C.append(+R)
        assert not C[h]
        self.C=C
    def f(self,x,y):
        (i,p),(j,q)=x,y
        return self.C[q-p-1][i,j] if 2<=q-p<=self.h else 0
    def hom(self,x,y):
        (i,p),(j,q)=x,y
        return self.C[q-p+1][i,j] if 0<=q-p<=self.h-2 else 0
    def slots(self,d):
        return [(i,p) for p in range(d+1) for i in self.row[p%2]]
    def forward(self,Y,d):
        """Tropical Y-system on the triangle, with simple highest label at the sloping boundary."""
        assert all(0<=p<=d and p%2==self.color[i] for i,p in Y)
        u=Counter()
        for i,p in reversed(self.slots(d)):
            last=(d-p)//2
            u[i,p,last+1]=-Y[i,p]
            for k in range(last,0,-1):
                u[i,p,k]=(sum(pos(u[j,p+1,k]) for j in self.adj[i])
                            -u[i,p+2,k]-neg(u[i,p+2,k-1])-neg(u[i,p,k+1]))
        return u
    def intervals(self,Y):
        """All starts, including those before the first letter of Y.
        Keys (node,left,right) have inclusive endpoints, in steps of two."""
        Y=Counter(Y)
        if not Y:return Counter()
        shift=2*((min(p for i,p in Y)-self.h)//2)
        y=Counter({(i,p-shift):v for (i,p),v in Y.items()})
        u=self.forward(y,max(p for i,p in y))
        return Counter({(i,p+shift,p+shift+2*k-2):v for (i,p,k),v in u.items() if v>0})
    def decode(self,I):
        """Recover the opposite simple label from all interval multiplicities."""
        if not I:return Counter()
        w=Counter()
        for (i,a,b),v in I.items():
            for p in range(a,b+1,2):w[i,p]+=v
        y=Counter()
        for p in range(max(p for i,p in w),min(p for i,p in w)-1,-1):
            for i in self.row[p%2]:
                a=w[i,p]-sum(v*self.f((i,p),z) for z,v in y.items())
                assert a>=0
                if a:y[i,p+2]=a
        return y
    def probe(self,K,Y):
        """Single KR K=(node,start,end), including if Y starts earlier."""
        i,p,t=K
        assert p%2==self.color[i] and (p-t)%2==0 and p<=t
        Y=Counter(Y)
        shifted=Counter({(j,s-p):z for (j,s),z in Y.items() if s>=p})
        w=self if p%2==0 else self.flip()
        r=w.solve([(i,s) for s in range(0,t-p+1,2)],shifted)
        H=Counter({(j,s+p):z for (j,s),z in r.output.items()})
        H.update({(j,s):z for (j,s),z in Y.items() if s<p})
        return r.order,H
    def flip(self):
        if not hasattr(self,'_flip'):
            self._flip=Window(self.adj,{i:1-x for i,x in self.color.items()},self.h)
        return self._flip
    def commute(self,K,L):
        def one(X,Y):
            i,a,b=X;j,c,d=Y
            return sum(self.f((i,b-2*s),(j,c)) for s in range(1+min((b-a)//2,(d-c)//2)))
        return one(K,L)==one(L,K)==0
    def product(self,strings,Y):
        """Any product of strongly commuting KR strings acting on a simple."""
        strings=list(strings)
        for j,S in enumerate(strings):
            assert all(self.commute(S,T) for T in strings[:j])
        I=self.intervals(Y)
        order=sum(probe_order(I,K) for K in strings)
        H=Counter(Y)
        for K in reversed(strings):
            _,H=self.probe(K,H)
        return order,H
    def solve(self,X,Y,verify=True):
        """X and Y are Counters of (vertex,slot). X is a product of prefixes."""
        X=Counter(X);Y=Counter(Y)
        assert all(v>0 for M in [X,Y] for v in M.values())
        d=max((p for i,p in X+Y),default=0)
        slots=self.slots(d)
        assert all(p>=0 and self.color[i]==p%2 and (p<2 or X[i,p-2]>=v) for (i,p),v in X.items())
        u=self.forward(Y,d)
        # Advance the change from the opposite boundary.
        r=Counter();s=Counter();mesh=Counter();out=Counter()
        order=0;within=0;defect=Counter()
        for i,p in slots:
            defect[i,p]=Y[i,p]-neg(u[i,p,1])
            last=(d-p)//2
            for k in range(1,last+2):
                a=u[i,p,k]
                if k<=last:
                    order+=pos(a)*(X[i,p]-X[i,p+2*k])
                    within+=pos(a)*X[i,p+2*k]
                incoming=(X[i,p+2*k-2]-X[i,p+2*k] if p<2 else 0)
                delta=(incoming + sum(r[j,p-1,k] for j in self.adj[i])
                       +s[i,p,k-1]+s[i,p-2,k+1]-r[i,p-2,k]-s[i,p-2,k])
                b=a-delta
                r[i,p,k]=pos(a)-pos(b)
                s[i,p,k]=neg(b)-neg(a)
                if k<=last and r[i,p,k]:
                    for t in range(p+1,p+2*k,2):mesh[i,t]+=r[i,p,k]
            assert b<=0
            out[i,p]=-b
        bare=sum(self.f(x,y)*m*n for x,m in X.items() for y,n in Y.items())
        right=bare-order-within
        if verify:
            assert min(order,right,within)>=0
            assert min(mesh.values(),default=0)>=0
            test=X+Y
            for (i,t),v in mesh.items():
                test[i,t-1]-=v
                test[i,t+1]-=v
                for j in self.adj[i]:test[j,t]+=v
            assert test==out,(test,out)
            if d<self.h:
                inv=sum(self.hom(x,y)*m*n for x,m in X.items() for y,n in defect.items())
                assert inv==right,(X,Y,inv,right,defect)
            nextu=self.forward(out,d)
            assert all(r[b]==pos(u[b])-pos(nextu[b]) and s[b]==neg(nextu[b])-neg(u[b]) for b in u)
        return Result(order,+out,+mesh,right,within,bare)


def probe_order(I,K):
    i,p,t=K
    return sum(m for (j,r,s),m in I.items() if i==j and p<=r<=t<=s)

def probe_inverse(D,i,p,t):
    """D is a callable on (i,start,end), zero for empty strings."""
    return D(i,p,t)+D(i,p+2,t+2)-D(i,p,t+2)-D(i,p+2,t)
