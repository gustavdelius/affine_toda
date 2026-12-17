"""Neutral and charged signs for BCFG. New polynomial matrix inversion.
Run python3 -B mixed.py with Python 3, Sympy. No earlier modules imported.
Angles are integer pairs (u,v) standing for (u*w+v/e)/8.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product,combinations_with_replacement
from math import floor,sin,pi,log,tan,sqrt,lgamma,exp
from sympy import symbols,Matrix,cancel,expand,diag
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(n,x):return n*x[0],n*x[1]
def sub(x,y):return x[0]-y[0],x[1]-y[1]
def half(x):
    assert x[0]%2==x[1]%2==0
    return x[0]//2,x[1]//2
zero=(0,0)
def sgn(u):
    assert abs(u)>1.e-12
    return 1 if u>0 else -1
def shift(U,t):return tuple((i,add(x,t),k) for i,x,k in U)
def inv(U):return tuple((i,x,-k) for i,x,k in U)
def G(i,x=zero):return ((i,x,1),)
def fuse(i,u):return G(i,half(u))+G(i,mul(-1,half(u)))
def clean(c):return Counter({x:p for x,p in c.items() if p})
def comb(*ds):
    c=Counter()
    for d in ds:c.update(d)
    return clean(c)
def string(n):return range(1-n,n,2)
def product_sign(values):
    sd=0;sg=1
    for a,b in values:sd+=a;sg*=b
    return sd,sg
def div(a,b):return a[0]-b[0],a[1]*b[1]
def qsign(order,sign):
    assert order%2==0
    return sign*((-1)**((order//2)%2))

class Test:
    def __init__(self,name,W):
        g,n=name[0],int(name[1:])
        e=3 if g=='G' else 2
        self.W=W;self.g=g;self.e=e if W else 1
        self.name=name+('W' if W else 'U')
        I=self.I=range(1,n+1)
        self.V=n if g in 'BF' else 1
        d={i:1 if {'B':i==n,'C':i<n,'F':i>=3,'G':i==1}[g] else e for i in I}
        self.step={i:(0,8*self.e//(d[i] if W else 1)) for i in I}
        x,y=symbols('x y')
        def poly(n):return sum(y**k for k in string(n))
        def entry(i,j):
            if i==j:
                m=x*y**(d[i]-1)
                return m+1/m
            return -poly(max(1,d[i]//d[j])) if abs(i-j)==1 else 0
        def row(i,j):
            if i==j:
                a=(4,4*(d[i]-1)) if W else (4*d[i],4*(d[i]-1))
                return ((j,a,1),(j,mul(-1,a),1))
            c=(0,4) if W else (4,4)
            if abs(i-j)!=1:return ()
            return tuple((j,mul(k,c),-1) for k in string(max(1,d[i]//d[j])))
        self.cart=lambda i:sum((row(i,j) for j in I),())
        self.dual=lambda i:sum((tuple((j,t,m) for _,t,m in row(j,i)) for j in I),()) if W else self.cart(i)
        r,s={'B':(2*n,2*(n-1)),'C':(2*n,2),'F':(12,6),'G':(6,6)}[g]
        def cv(j,k):return (4*(j if W else j+k),4*k)
        self.T=cv(r,s);self.t0=half(self.T)
        self.a=(4,0);self.z=(4,4*self.e)
        def ang(p):
            p=expand(cancel(p))
            U=[]
            for term in p.as_ordered_terms():
                R=term.as_powers_dict()
                k,l=int(R[x]),int(R[y])
                c=int(term/(x**k*y**l))
                assert c>0
                U.extend([cv(k,l)]*c)
            return tuple(sorted(U))
        mat=Matrix([[entry(i,j) for j in I] for i in I])
        inv=mat.inv(method='DM')
        self.M={};self.E={};self.P={}
        for i,j in product(I,repeat=2):
            h=(1+x**r*y**s)*inv[i-1,j-1]*poly(d[j])
            self.E[i,j]=ang(x*h)
            self.M[i,j]=ang(h/poly(d[i]) if W else h)
            self.P[i,j]=ang(h*poly(e)/(poly(d[i])*poly(d[j])) if W else h)
        for i,j in product(I,repeat=2):
            assert self.P[i,j]==self.P[j,i]
            assert self.E[i,j]==self.E[j,i]
    def set(self,w):
        self.w=w
        self.R=pi/self.value(self.T)
        self.F.cache_clear();self.tangent.cache_clear()
    def value(self,x):return (x[0]*self.w+x[1]/self.e)/8
    def canon(self,x):
        d=x[0]//self.T[0];u=sub(x,mul(d,self.T))
        return u,(-1)**(d%2)
    def delta(self,i,p):return half(sub(self.T,mul(p,self.step[i])))
    def B(self,i,p,origin=zero):
        return tuple((i,add(origin,mul(k,half(self.step[i]))),1) for k in string(p))
    def expand(self,N):
        return tuple((i,add(t,mul(j,self.delta(i,1))),k) for i,t,k in N for j in (-1,1))
    def jump(self,i,x,n):
        if n==0:return ()
        s=self.step[i]
        return self.B(i,abs(n),add(x,add(self.t0,half(mul(n,s))))) if n>0 else inv(self.B(i,abs(n),add(x,add(self.t0,half(mul(n,s))))))
    def Wsig(self,N,X,t=zero,flip=False):
        # Divisor of W_{N,X}(t+epsilon) or W_{X,N} if flip,
        # in generators i tan(pi*(epsilon+u)/(2T)), u reduced modulo T.
        c=Counter()
        for i,a,m in N:
            for j,b,n in X:
                x=add(t,sub(b,a) if flip else sub(a,b))
                for r in self.M[i,j]:
                    u,k=self.canon(add(x,sub(add(r,self.z),self.t0)))
                    c[u]+=m*n*k
        return clean(c)
    def diagonal(self,X,N): # C=X+N, X is already translated
        return comb(self.Wsig(N,X+self.expand(N)),self.Wsig(N,X,flip=True))
    @lru_cache(None)
    def tangent(self,u):
        if u==zero:return 1,1
        return 0,sgn(tan(self.R*self.value(u)/2))
    def readD(self,D):
        assert sum(D.values())%2==0
        o=g=0
        for u,k in D.items():
            a,b=self.tangent(u);o+=k*a
            g+=k*(b<0)
        return o,(-1)**((g+sum(D.values())//2)%2)
    def probe(self,N,X,t):
        # Full K via the sine formula, independent of Wsig.
        o=0;g=1
        def zero_sin(y):return self.canon(y)[0]==zero and self.canon(y)[1]==1
        def coeff(y):
            if zero_sin(y):return 1,(-1)**((y[0]//(2*self.T[0]))%2)
            return 0,sgn(sin(self.R*self.value(y)/2))
        for i,a,k in N:
            for j,b,l in X:
                y=add(t,sub(a,b))
                for r in self.M[i,j]:
                    h=sub(add(r,self.z),self.t0)
                    # (sin y+sin h)/(sin y-sin h)
                    for u,n in [(add(y,h),1),(add(sub(y,h),self.T),1),
                                (sub(y,h),-1),(add(add(y,h),self.T),-1)]:
                        d,s=coeff(u);o+=k*l*n*d;g*=s if (k*l)%2 else 1
        return o,g
    def gamma(self,y,d):
        if y[0]==0 and y[1]%(8*self.e)==0 and y[1]<=0:
            return -1,d*(-1)**((-y[1]//(8*self.e))%2)
        val=self.value(y)
        return 0,1 if val>0 else (-1)**(floor(val)%2)
    @lru_cache(None)
    def F(self,i,j,t):
        assert abs(self.value(t))<self.value(self.T)-1.e-9
        o=0;g=1
        for y in self.E[i,j]:
            for x,m in [(add((0,8*self.e),y),1),(sub(self.T,y),-1)]:
                for d in (-1,1):
                    r,s=self.gamma(add(x,mul(d,t)),d)
                    o+=m*d*r;g*=s
        return o,g
def invariant(x):
    for i,j in product(x.I,repeat=2):
        assert not x.Wsig(x.dual(i),G(j))
        assert not x.Wsig(G(i),x.cart(j))
        # Agreement with independent 13 neutral tangent kernel.
        R=Counter()
        for r in x.P[i,j]:
            for t in (-1,1):
                k,p=x.canon(add(sub(x.z,r),(0,4*t)))
                R[k]+=p*t
        D=x.Wsig(G(i),x.expand(G(j)))
        assert clean(R)==D
        assert x.Wsig(G(j),x.expand(G(i)),flip=True)==D
        # Same real displacement using two possibly different evaluation periods.
        F=x.jump(i,zero,8*x.e//x.step[i][1]);J=x.jump(j,zero,-8*x.e//x.step[j][1])
        assert x.Wsig(F,G(j))==x.Wsig(J,G(i),flip=True)
        # Check the diagonal after changing one full common period.
        X=G(i)+G(j,x.a)
        P=x.jump(j,x.a,8*x.e//x.step[j][1])
        assert not x.diagonal(X,F+P)
        if x.W and x.step[i][1]>x.step[j][1]:
            # A shift by 1/e permutes the i sheets of this word.
            Y=G(j,x.a)+sum((G(i,mul(k,x.step[j])) for k in range(x.e)),())
            H=x.jump(j,x.a,1)+x.jump(i,zero,1)
            assert not x.diagonal(Y,H)

def physical(x,stats,verbose=False,maxlevel=5):
    # Downward shifts at all candidate contacts, retaining even intermediate
    # endpoints to challenge the sign before imposing a simple-pole restriction.
    for i in x.I:
        s=x.step[i]
        for v in set(x.E[i,i]):
            for p in range(maxlevel+1):
                u=sub(v,mul(p,s))
                if not 0<x.value(u)<x.value(x.T):continue
                for q in range(1,maxlevel+1):
                    low=sub(u,mul(q,s))
                    if x.value(low)<=0:continue
                    X=fuse(i,u);Y=fuse(i,low)
                    C=x.B(i,q)
                    alpha=half(mul(q,s));beta=half(sub(x.T,u))
                    t=add(alpha,beta)
                    N=shift(C,mul(-1,beta))
                    # Confirm C after exact relative shifts and crossing.
                    for j in x.I:
                        assert x.Wsig(G(j),Y)==x.Wsig(G(j),shift(X,alpha)+x.expand(N))
                    d=x.diagonal(shift(X,alpha),N)
                    raw=x.readD(d)
                    # F quotient sign uses the Gamma product, no trig factors.
                    fo=div(x.F(i,i,low),x.F(i,i,u))
                    assert (fo[0]-raw[0])%2==0
                    assert fo[1]==(-1)**(((fo[0]-raw[0])//2)%2)*raw[1],(x.name,i,u,q,fo,raw)
                    stats['pairs']+=1
                    op=x.probe(C,X,t)
                    eps=-x.F(i,i,mul(q,s))[1]
                    assert x.F(i,i,mul(q,s))[0]==-1
                    # Check direct and cyclic continuation, including
                    # the Laurent sign when the order changes.
                    assert op==(-1-fo[0],eps*fo[1]*(-1)**(fo[0]%2)),(x.name,u,low,op,eps,fo)
                    if fo[0]==0:
                        stats['simple mixed']+=1
                        assert op==(-1,eps*qsign(*raw))
                        assert x.probe(C,Y,sub(x.T,beta))==op
                        if raw[0]:
                            stats['nontrivial correction']+=1
                            if x.F(i,i,u)[0]==0:
                                if stats['regular correction']==0:print('regular corrected',x.name,i,u,q,raw,op)
                                stats['regular correction']+=1
                        if verbose and p==0 and q==1:
                            print(' pair',i,u,'ord F',x.F(i,i,u)[0],'eps_B',eps,'mixed',op[1],'D',raw,'relative',fo[1])
                    else:stats['change in order']+=1
                    if p and x.value(v)<x.value(x.T):
                        N0=shift(x.B(i,p),mul(-1,half(sub(x.T,v))))
                        N1=shift(x.B(i,p+q),mul(-1,half(sub(x.T,v))))
                        R=x.diagonal(shift(fuse(i,v),half(mul(p,s))),N0)
                        L=x.diagonal(shift(fuse(i,v),half(mul(p+q,s))),N1)
                        assert L==comb(R,d)
                        stats['rectangles']+=1
def run():
    stats=Counter()
    for name in ('B2','C2','B3','C3','B4','C4','F4','G2'):
        for W in (False,True):
            q=Test(name,W)
            invariant(q)
            for w in (sqrt(2)/3,sqrt(2),sqrt(17)):
                q.set(w)
                physical(q,stats,False,maxlevel=3)
            print('PASS',q.name,'Cartan, period invariance, absorptions',stats)
if __name__=='__main__':run()
