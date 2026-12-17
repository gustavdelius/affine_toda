"""Window certificate on integer degree polynomials, with no matrix rank guesses.
Run with Python assertions enabled. x=e*w. Indices k,i start at zero.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from typing import NamedTuple

class E(NamedTuple):
    k:int
    i:int
    m:int
    a:int

def times(A,B):
    out=Counter()
    for x,v in A.items():
        for y,t in B.items():out[x+y]+=v*t
    return out
def add(P,Q,f=1):
    out=P.copy()
    for i,v in Q.items():out[i]+=v*f
    return Counter({k:v for k,v in out.items() if v})

class Model:
    def __init__(self,kind,n):
        self.kind,self.n=kind,n
        self.r,self.b={'G':(3,3),'F':(6,3),'B':(n,n-1),'C':(n,1)}[kind]
        self.e=e=3 if kind=='G' else 2
        short={'G':1,'F':2,'B':1,'C':n-1}[kind]
        self.step=h=[e]*short+[1]*(n-short)
        # Compute M'=-M(C*)^-1 C by triangular elimination in ZZ[z].
        D=[Counter(range(e//u)) for u in h]
        C=[[D[j] if i<=j else Counter() for j in range(n)] for i in range(n)]
        M=C
        self.V={};self.edges={}
        for k in range(self.r):
            V=[]
            for row in M:
                out=[]
                for j,t in enumerate(row):
                    g=t.copy();q=Counter()
                    while g:
                        u=max(g)-max(D[j])
                        assert u>=0
                        q[u]=g[max(g)]
                        g=add(g,times(D[j],{u:q[u]}),-1)
                    assert all(v>0 for v in q.values())
                    out.append(q)
                V.append(out)
            for i in range(n):
                g=[]
                for j in range(n):
                    self.V[k,j,i]=V[j][i]
                    assert not (j>i+k and V[j][i])
                    g.extend(V[j][i])
                self.edges[k,i]=min(g),max(g)
            N=[]
            for row in V:
                t=Counter();new=[]
                for j in range(n):
                    follow=Counter() if j+1==n else row[j+1]
                    if j+1<n and h[j]>h[j+1]: follow=times(follow,D[j+1])
                    t=add(t,times(add(follow,row[j],-1),{max(D[j]):1}))
                    new.append(times(t,D[j]))
                N.append(new)
            M=N
        for i,j in product(range(n),repeat=2):
            assert M[i][j]==times(C[i][j],{self.b:-1})
        self.offset=[sum(e-v for v in h[:i]) for i in range(n)]
    def objects(self,p):
        for (k,i),(u,v) in self.edges.items():
            for m in range(1,2+p//self.step[i]):
                for a in range(-u,1+p-v-(m-1)*self.step[i]):
                    yield E(k,i,m,a)
    def interval(self,Y):
        k,i,m,a=Y
        u,v=self.edges[k,i]
        return a+u,a+v+(m-1)*self.step[i]
    def angle(self,Y):
        # 2e phi + eT = slope*x + offset.
        k,i,m,a=Y
        return -2*k-i,2*a+m*self.step[i]-self.offset[i]
    def bound(self,p):
        return p+1 if self.kind in 'GB' or self.n==2 else p+2-p%2
    def profile(self,p,lower=None):
        objects=list(self.objects(p))
        wall=self.bound(p)
        low=wall if lower is None else lower
        ang={Y:self.angle(Y) for Y in objects}
        weights={}
        for k,j,i in self.V:
            for m in range(1,p+2):
                weights[k,j,i,m]=times(self.V[k,j,i],Counter(range(0,m*self.step[i],self.step[i])))
        ties=defaultdict(list)
        for G in objects:
            l,j,n,c=G
            sj,zj=ang[G]
            N=n*self.step[j]
            for F in objects:
                k,i,m,a=F
                sk,zk=ang[F]
                q=int(k<l)
                W=weights[k-l+q*self.r,j,i,m]
                if not W:continue
                t=c-a+q*self.b
                # G -> F[q] and G -> F[q+1] can be nonzero only in
                # degrees t and t+N respectively. No other shift occurs.
                dom,rel=W.get(t,0),W.get(t+N,0)
                A=sj-sk+2*q*self.r
                B=zj-zk+2*q*self.b
                if dom and t+N>=m*self.step[i] and F!=G:
                    assert A>=0 and (A*low+B>0 or A>0 and A*low+B==0),(G,F,q,'Hom')
                if not rel: continue
                assert A+2*self.r>0 and (A+2*self.r)*low+B+2*self.b>0
                if (k,i)==(l,j):
                    # Same-block relation can contribute only if t<0.
                    if not dom:assert t<0 and B<0
                    continue
                if k==l and i<j:continue # not a gluing in the prescribed filtration
                assert A>0 and A*wall+B>=0,(G,F,q,A,B,wall)
                if A*low+B<=0:
                    assert dom==0 and rel==1,(G,F,q,dom,rel)
                    ties[Fraction(-B,A)].append((G,F,q))
        return len(objects),ties

def summarize(L):
    return Counter((g.k,g.i+1,f.k,f.i+1,q) for g,f,q in L)
def suite():
    for typ,n,upto in [('G',2,13),('B',2,10),('B',3,8),('B',4,7),('C',3,8),('C',4,7),('F',4,10)]:
        M=Model(typ,n)
        for p in range(upto+1):
            num,allties=M.profile(p)
            u=M.bound(p)
            L=allties[u]
            counts=summarize(L)
            if u>2*M.e:assert L
            if typ in 'BG':
                assert len(L)==4*(p//M.e)
                if L:
                    r=M.r
                    assert set(counts)=={(0,1,0,2,0),(0,2,1,1,0),(r-1,1,r-1,2,0),(r-1,2,0,1,1)}
                if typ=="G" and p==12:assert num==347 and len(L)==16
            if typ=='F':
                assert len(L)==(p if not p%2 else 7*(p-1))
                if p%2 and p>1:
                    assert len(counts)==12 and sum(q for g,f,q in L)==p-1
                    rows={}
                    for l in (0,1,3,5):
                        size=p-1 if l==0 else (p-1)//2
                        rows[l,1,l,2,0]=rows[l,2,(l+1)%6,1,int(l==5)]=size
                        if l in (0,5):
                            rows[l,2,l,3,0]=rows[l,3,(l+1)%6,2,int(l==5)]=(p-1)//2
                    assert counts==rows
            print(f'PASS {typ}{n} p={p} x={u} list={num} ties={len(L)} types={len(counts)} Ext2={sum(q for g,f,q in L)}')
            if p in [7,8]:print(' ',dict(sorted(counts.items())))
    M=Model('G',2)
    n,T=M.profile(13,Fraction(49,4))
    print("G2 p=13 down to T=13.25",[(str(k+1),len(L)) for k,L in sorted(T.items())])
    assert n==401 and len(T[14])==16 and len(T[13])==56
    print('PASS diameter 13 next tie types',dict(sorted(summarize(T[13]).items())))

if __name__=='__main__':suite()
