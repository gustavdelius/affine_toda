"""Independent ADE mesh path algebra by local relation elimination.
Compute the ranks of powers for a single sample of a generic internal map.
The finite field certificates give lower bounds, not generic upper bounds."""
from diagrams import Fold,Counter,product
from collections import defaultdict
import numpy as np
from functools import cache

P=1000003
def row_reduce(A):
    A=A.copy()%P
    pivots=[]
    r=0
    for j in range(A.shape[1]):
        candidates=np.flatnonzero(A[r:,j])
        if not len(candidates):continue
        t=r+candidates[0]
        A[[r,t]]=A[[t,r]]
        A[r]=A[r]*pow(int(A[r,j]),-1,P)%P
        v=A[:,j].copy();v[r]=0
        A=(A-v[:,None]*A[r])%P
        pivots.append(j);r+=1
    return A,pivots

def rank(A):
    if not A.size:return 0
    return len(row_reduce(A)[1])

class Algebra:
    # Extend at the left. The old relations have already been removed
    # inside the suffix. Impose the remaining backtrack sums at the start.
    def __init__(self,W,dual):
        self.w=W;self.dual=dual
        self.words=defaultdict(tuple)
        self.mul={}
        for i in W.vertices:self.words[i,i,0]=((i,),)
        for d in range(1,W.h):
            for i,j in product(W.vertices,repeat=2):
                paths=[(i,)+p for k in W.adj[i] for p in self.words[k,j,d-1]]
                if not paths:continue
                prev=self.words[i,j,d-2]
                rel=np.zeros((len(prev),len(paths)),dtype=np.int64)
                col=0
                for k in W.adj[i]:
                    for r,p in enumerate(prev):
                        vec=self.mul[k,p]
                        rel[r,col:col+len(vec)]=vec
                    col+=len(self.words[k,j,d-1])
                rr,piv=row_reduce(rel)
                keep=[x for x in range(len(paths)) if x not in piv]
                self.words[i,j,d]=tuple(paths[x] for x in keep)
                for x,path in enumerate(paths):
                    v=np.zeros(len(keep),dtype=np.int64)
                    if x in piv:v=-rr[piv.index(x),keep]%P
                    else:v[keep.index(x)]=1
                    self.mul[i,path[1:]]=v
        for i,j,d in product(W.vertices,W.vertices,range(W.h)):
            assert len(self.words[i,j,d])==W.C[d+1][i,j]
    @cache
    def compose(self,path,q):
        assert path[-1]==q[0]
        d=len(q)-1
        key=(q[0],q[-1],d)
        z=np.zeros(len(self.words[key]),dtype=np.int64)
        z[self.words[key].index(q)]=1
        for x in path[-2::-1]:
            out=np.zeros(len(self.words[x,q[-1],d+1]),dtype=np.int64)
            for coeff,p in zip(z,self.words[key]):
                if coeff:out+=coeff*self.mul[x,p]
            z=out%P
            key=(x,q[-1],d+1);d+=1
        return z
    def trial(self,Y,rng):
        W=self.w
        A=[]
        for r,(i,p) in enumerate(Y):
            for s,(j,q) in enumerate(Y):
                for path in self.words[i,j,q-p-2]:
                    A.append((r,s,path,int(rng.integers(1,P))))
        got=Counter()
        for i in W.vertices:
            dual=self.dual[i]
            lo=min(t for j,t in Y)-W.h
            hi=max(t for j,t in Y)-2
            L=list(range(lo+(lo-W.color[i])%2,hi+1,2))
            rows={t:[(r,q) for r,(j,p) in enumerate(Y) for q in self.words[j,dual,W.h+t-p]] for t in L}
            arrows={}
            for t in L[1:]:
                M=np.zeros((len(rows[t-2]),len(rows[t])),dtype=np.int64)
                for a,(r,q) in enumerate(rows[t]):
                    for l,b,path,c in A:
                        if r!=b:continue
                        js=[k for k,(u,z) in enumerate(rows[t-2]) if u==l]
                        M[js,a]+=c*self.compose(path,q)
                arrows[t]=M%P
            ranks=Counter()
            for r in L:
                z=np.eye(len(rows[r]),dtype=np.int64)
                ranks[r,r]=len(z)
                for t in range(r,hi-1,2):
                    z=z@arrows[t+2]%P
                    if not z.any():break
                    ranks[r,t+2]=rank(z)
            for r,s in list(ranks):
                v=ranks[r,s]-ranks[r-2,s]-ranks[r,s+2]+ranks[r-2,s+2]
                if v:got[i,r,s]=v
        return got

def run(f,n=4):
    M=Fold(f,n)
    rng=np.random.default_rng(9500+n)
    W=M.window(1);A=Algebra(W,M.dual)
    cases=0;hist=Counter()
    for d in [M.h-1,2*M.h+1]:
        labels=W.slots(d)
        for k in range(80):
            Y=[labels[i] for i in rng.integers(0,len(labels),size=int(rng.integers(2,14)))]
            if k<10:Y=[(1,p) for p in range(0,d+1,2)]+Y[:k]
            got=A.trial(Y,rng)
            assert got==W.intervals(Y),(f,Y,got,W.intervals(Y))
            assert W.decode(got)==Counter(Y)
            cases+=1
            for (i,r,s),m in got.items():hist[(s-r)//2+1]+=m
    print('PASS path ranks and recovery',M.name,cases,'lengths',dict(sorted(hist.items())),flush=True)
if __name__=='__main__':
    for f,n in [('G',2),('F',4),('B',6),('C',5)]:run(f,n)
