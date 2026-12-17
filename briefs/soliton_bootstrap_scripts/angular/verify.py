"""Independent charged divisor check from Gamma layers and denominator degrees.
All angles exact pairs (k,l) representing (k*w+l/e)/8.
Run from this directory with python3 -B verify.py (Sympy)."""
from primitive import Data,Counter,add,sub,mul,zero,product,lru_cache,sqrt
from sympy import Matrix,eye,zeros
from math import floor
class Classical(Data):
    """Generate ordinary ADE or adjacent twisted A without polynomial inversion."""
    def __init__(self,name):
        self.name=name
        g,n=name[0],int(name[1:])
        self.g=g;self.I=range(1,n+1);self.e=1;self.V=1
        self.h={'A':n+1,'D':2*n-2,'E':{6:12,7:18,8:30}.get(n),'X':2*n+1}[g]
        self.w0=(8,0);self.U=(0,8);self.T=(4*self.h,0);self.twice=(8,8)
        G=zeros(n)
        if g in 'AX':
            edges=[(i,i+1) for i in range(n-1)]
            if g=='X':G[n-1,n-1]=1
        else:edges=[(i,i+1) for i in range(n-2)]+[(2 if g=='E' else n-3,n-1)]
        for i,j in edges:G[i,j]=G[j,i]=1
        self.E={ij:[] for ij in product(self.I,repeat=2)}
        A,B=zeros(n),eye(n)
        for k in range(2,self.h+1):
            for i,j in product(self.I,repeat=2):
                assert B[i-1,j-1]>=0
                self.E[i,j].extend([(4*k,0)]*int(B[i-1,j-1]))
            A,B=B,G*B-A
        assert B==zeros(n) and A*A==eye(n)
        self.J={i:next(j for j in self.I if A[i-1,j-1]==1) for i in self.I}
        self.tables={}
        for ij in self.E:
            self.tables[ij]=Counter(sub(x,self.w0) for x in self.E[ij])
            self.tables[ij].subtract(mul(-1,x) for x in self.E[ij])
        self.set(sqrt(17))

class Probe:
    def __init__(self,t):
        self.t=t;self.T=t.T;self.U=t.U
        self.D={}
        self.J=getattr(t,'J',{i:i for i in t.I})
        for ij,terms in t.E.items():
            d=Counter(terms)
            if getattr(t,'W',True)==False:
                d-=Counter(sub(sub(t.T,self.U),x) for x in terms)
            self.D[ij]=d
    def degree(self,i,j,x):
        """Λ, Λ∞ by positive/negative dual shifts of denominator lookup.
        Solve x+h*T = ±p+n where p is an actual denominator and
        h controls conjugation in the second slot."""
        a,b,c=0,0,0
        for parity,k in enumerate((j,self.J[j])):
            for y,r in self.D[i,k].items():
                for s in (-1,1):
                    v= sub(mul(s,y),x)
                    h,z=divmod(v[0],self.T[0])
                    if z or h%2!=parity or (v[1]-h*self.T[1])%self.U[1]:continue
                    a+=(-1)**((parity+int(h<0))%2)*r
                    b+=(-1)**parity*r
                    if s>0 and h==0:c+=r
        return a,b,c
    def gamma(self,i,j,x):
        """Direct pole order of 07 Gamma product on open strip.
        Only the first denominator and numerator can contribute there."""
        n=0
        for y in self.t.E[i,j]:
            v=sub(sub(x,y),self.U)
            if v[0]==0 and v[1]>=0 and v[1]%self.U[1]==0:n-=1
            v=sub(x,sub(y,self.t.w0))
            if v[0]==0 and v[1]>=0 and v[1]%self.U[1]==0:n+=1
        return n
    def test(self):
        t=self.t;stats=Counter();T=t.value(t.T)
        # Check all relevant integer displacements in the fundamental and
        # first dual layers, plus distant returns to the strip.
        for i,j in product(t.I,repeat=2):
            roots=set()
            for h in (-4,-2,-1,0,1,2,3):
                k=self.J[j] if h%2 else j
                for y in t.E[i,k]:
                    for sign in (-1,1):
                        b=sub(mul(sign,y),mul(h,t.T))
                        n=-floor(t.value(b))
                        for m in (n,n+1,n+int(T)//2):
                            x=add(b,mul(m,self.U))
                            if 0.00001<t.value(x)<T-1.e-5:roots.add(x)
            for x in roots:
                a,b,c=self.degree(i,j,x)
                p=self.gamma(i,j,x)
                S=t.skew(t.pos,i,j,x)+t.skew(t.neg,i,j,x)
                R=t.tail(i,j,x)+t.tail(j,i,mul(-1,x))
                assert 2*(p+c)==S+a,(t.name,i,j,x,a,b,c,p,S)
                assert R==-b,(t.name,i,j,x,R,b)
                if t.g in "BCFG":
                    assert p==-t.F(i,j,x)[0],(t.name,i,j,x,p)
                stats['positions']+=1
                stats['affine']+=bool(a)
                stats['nonintegral']+=S%2==1
                stats['multi']+=int(p+c>=2)
                stats['inversion']+=int(p+c<=-1)
                stats['skew+ defect']+=int(t.skew(t.pos,i,j,x)!=p+c)
        print("PASS",t.name,dict(stats),flush=True)
        t.H.cache_clear();t.corr.cache_clear()
        return stats

if __name__=='__main__':
    results=Counter()
    for s in ('A1','A2','A5','D4','D5','E6','E7','E8','X1','X2','X5'):
        results.update(Probe(Classical(s)).test())
    for name in ['F4','G2','B2','C2','B3','C3','B5','C5']:
        for W in (True,False):results.update(Probe(Data(name,W)).test())
    print('PASS TOTAL',dict(results))
