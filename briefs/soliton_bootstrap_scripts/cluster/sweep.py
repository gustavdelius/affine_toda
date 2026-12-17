from collections import Counter
from functools import lru_cache
from itertools import product
from tropical import boxes,diagram
class Sweep:
    def __init__(self,name,i,start,stop):
        self.name=name;d,adj=diagram(name);self.d=d;self.adj=adj
        parity={i:start%2}
        for step in range(len(d)):
            for j in list(parity):
                for k in adj[j]:
                    t=(parity[j]+min(d[j],d[k]))%2
                    if k in parity:assert parity[k]==t
                    parity[k]=t
        seq=[(j,p) for p in range(start,stop+1) for j in d if p%2==parity[j]]
        rows={(j,p):list(range(p,stop+1,2*d[j])) for j,p in seq}
        self.seq=seq
        self.suffix=[(j,p,rows[j,p][-1]) for j,p in seq]
        self.prefix=[(j,start+(p-start)%(2*d[j]),p) for j,p in seq]
        self.moves=[]
        current=set(self.suffix)
        for j,b in reversed(seq):
            h=2*d[j]
            for a in range(b-h,start-1,-h):
                old,new=(j,a+h,b),(j,a,b-h)
                sides=boxes(d,adj,j,a,b)
                same=((j,a,b),)+(((j,a+h,b-h),) if a+h<b else ())
                assert old in current and new not in current
                assert all(u in current for u in sides+same),(name,old,sides,same,current)
                self.moves.append((old,new,sides,same))
                current.remove(old);current.add(new)
        assert current==set(self.prefix)
    def g(self,Y):
        return Counter({(j,p,r):Y[j,p]-Y[j,p-2*self.d[j]] for j,p,r in self.suffix})
    def word(self,g):
        M=Counter()
        for (j,p,r),v in g.items():
            for x in range(p,r+1,2*self.d[j]):M[j,x]+=v
        assert min(M.values())>=0, M
        return +M
    def run(self,g,reverse=False):
        g=g.copy()
        for a,b,sides,same in (reversed(self.moves) if reverse else self.moves):
            if reverse:a,b,sides,same=b,a,same,sides
            v=g.pop(a,0)
            g[b]=-v
            for p in (sides if v>0 else same):g[p]+=v
        return g
    def head(self,M,N):
        A=self.run(self.g(M));B=self.run(self.g(N))
        assert all(v>=0 for v in A.values())
        A.update(B)
        return self.word(self.run(A,True))
def head(name,i,j,x):
    S=Sweep(name,i,0,x)
    return S.head(Counter({(i,0):1}),Counter({(j,x):1}))
