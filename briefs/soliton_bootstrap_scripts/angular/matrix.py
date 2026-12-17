"""Independent sparse graded order calculation, including U finite orbit discriminants.
Indices 0-based from short end. All matrices are exact."""
from collections import Counter
from functools import lru_cache
from itertools import product
from sympy import Matrix
def data(f,n):
    if f=='G':return [1,3],6,3
    if f=='F':return [1,1,2,2],12,3
    if f=='C':return [1]*(n-1)+[2],2*n,1
    if f=='B':return [1]+[2]*(n-1),2*n,n-1
def add(*rows):
    res=Counter()
    for poly,xs,l in rows:
        for x in xs:
            res.update({p+x:l*c for p,c in poly.items()})
    return Counter({p:c for p,c in res.items() if c})
class Algebra:
    def __init__(self,f,n):
        d,h,b=data(f,n);self.d=d;self.h=h;self.b=b;self.n=n
        assert len(d)==n
        self.e=e=max(d)
        self.r=r=[e//a for a in d]
        self.node=[(i,t) for i in range(n) for t in range(r[i])]
        self.N={v:[u for u in self.node if abs(v[0]-u[0])==1 and (r[v[0]]!=r[u[0]] or v[1]==u[1])] for v in self.node}
        self.f=Counter({(v,v,2):1 for v in self.node})
        for k in range(3,h+2):
            for v,u in product(self.node,repeat=2):
                self.f[v,u,k]=sum(self.f[v,t,k-1] for t in self.N[u])-self.f[v,u,k-2]
        for v,u in product(self.node,repeat=2):
            assert self.f[v,u,h]==int((v[0],(v[1]+b)%r[v[0]])==u)
            assert self.f[v,u,h+1]==0
        self.rows={}
        for i,j in product(range(n),repeat=2):
            self.rows[0,i,j]=Counter(range(d[j])) if i<=j else Counter()
        # M_{k+1} = -M_k (C^*)^{-1} C.
        for k in range(h):
            for i in range(n):
                for j in reversed(range(n)):
                    col=add(*[(self.rows[k,i,t],range(d[s]-1,d[j]),a) for s in range(j+1) for t,a in ((s,-1),(s+1,1)) if t<n])
                    self.rows[k+1,i,j]=col
        for i,j in product(range(n),repeat=2):
            assert self.rows[h//2,i,j]==add((self.rows[0,i,j],[b],-1))
            assert self.rows[h,i,j]==add((self.rows[0,i,j],[2*b],1))
    def check_W(self):
        n,h,e,r=self.n,self.h,self.e,self.r
        for k,i,j in product(range(h),range(n),range(n)):
            q=self.rows[k,i,j]
            g=j-i+2*k
            if g<0:
                assert not q
                continue
            # direct Hom for g in [0,h), then cohomologically shifted by [1]
            for t in range(e):
                a=sum(v for p,v in q.items() if (p-t)%e==0)
                if g<h:
                    assert a==self.f[(i,t%r[i]),(j,0),g+2],(i,j,g,a,q)
                elif g<2*h:
                    assert -a==self.f[(i,(t-self.b)%r[i]),(j,0),g-h+2]
                else:assert not q
        for k in range(h//2):
            for i,j in product(range(n),repeat=2):
                assert not any(p<0 or v<=0 for p,v in self.rows[k,i,j].items())
        return h*n*n*e
    def check_U(self,fam):
        n,h,b=self.n,self.h,self.b
        d=h//2+b
        # coefficient of x^t in C A^{-k} contributes to functional u=k+t.
        vect=Counter()
        for k in range(h//2):
            for t,a in self.rows[k,0,0].items():
                s,u=divmod(k+t,d)
                vect[u]+=(-1)**s*a
        expect={'G':[0,2,3,5],'F':[0,3,5,8],'B':list(range(0,2*n,2)),'C':[0,n]}[fam]
        assert vect==Counter(expect),(fam,n,vect)
        R={'B':2*n-1,'C':n+1,'G':4,'F':6}[fam]
        def D(k):
            s,u=divmod(k,d);return (-1)**s*vect[u]
        m=Matrix(R,R,lambda i,j:D(i-j))
        sym=m+m.T
        assert m.det()=={'B':n,'C':2,'F':3,'G':4}[fam]
        assert sym.det()=={'B':2*n,'C':4,'F':3,'G':4}[fam]
        c=-m.inv()*m.T
        assert c**d==-Matrix.eye(R)
        return m.det(),sym.det(),c.charpoly().as_expr()
    def contact(self,i,j,k,t):
        f=self.rows[k,i,j]
        g=self.rows[k-1,i,j]
        e=self.e
        a=sum(v for p,v in f.items() if (p-t)%e==0 and t>=p)
        b=sum(v for p,v in g.items() if (p-t)%e==0 and t<=p)
        o=sum(v for p,v in g.items() if (p-t)%e==0)
        return a,b,o
if __name__=='__main__':
    for fam,n in [('F',4),('G',2)]+[(f,j) for f in 'BC' for j in range(2,10)]:
        q=Algebra(fam,n)
        print('PASS',fam+str(n),q.check_W(),'W slots; U det, sym det, charpoly',*q.check_U(fam))
        if fam in 'FG':
            i=n-1;k=q.h//4 if fam=='F' else 2
            print('middle contact',fam,i+1,'gap',2*k,q.rows[k,i,i],q.rows[k-1,i,i])
            print([(t,*q.contact(i,i,k,t))for t in range(-2,9)])
