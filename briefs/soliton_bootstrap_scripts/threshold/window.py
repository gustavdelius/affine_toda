"""Exhaustive test of the first two-site representations and their two CT reductions."""
from hex import strict,cross,params,mp,exp,phase,cos,sin,pi,combinations
from itertools import product
from collections import Counter
from functools import lru_cache
def sites(N,d=1):
    # Use two basis coefficients directly in Z[Omega], descending angular order.
    # Pair (i,j) stands for f(e_i,e_j), with coincident leaves interpreted as e_i.
    M=(((0,-1),(1,0)),((0,0),(0,0)),((-1,1),(0,-1)))
    s=[(0,-1),(1,1)]
    @lru_cache(None)
    def word(i,j):
        z=[[0,0] for _ in range(N)]
        for t,(a,b) in zip((i,j),[(1,1),(0,-1)]):z[t][0]+=a;z[t][1]+=b
        return tuple(map(tuple,z))
    @lru_cache(None)
    def mul(a,b):return (a[0]-a[1]+b[1],a[0]-b[0]+b[1])
    inds=[(i,j) for i in range(N) for j in range(i+1)]
    basic={word(*v) for v in inds}
    counts=Counter()
    for (i,j),(g,h) in product(inds,repeat=2):
        n=i-j;m=g-h;k=i-h
        total=0
        for a,x in zip([i,j],[(1,1),(0,-1)]):
            for b,y in zip([g,h],[(1,1),(0,-1)]):
                mat=M[1+(b>a)-(b<a)]
                total+=sum(x[t]*mat[t][u]*y[u] for t,u in product(range(2),repeat=2))
        o=1+total
        expected=1-int(k<n)-int(k<m)+int(k>0)+int(k<n+m)-int(k>n+m)
        assert expected==o,(i,j,g,h,expected,o)
        if o!=1:continue
        output=tuple(map(mul,word(i,j),word(g,h)))
        if output in basic:
            counts['basic']+=1
            assert (m==0 and n==0) or k==0
        elif 0<k<min(m,n):
            assert m+n-k<N
            counts['crossed hex']+=1
        else:
            assert k>n+m and m+n
            counts['direct box' if min(m,n)==0 else 'direct hex']+=1
    print('PASS sites',N,dict(counts))
def direct(p):
    T=3*p
    def z(t):return exp(1j*pi*t/T)
    def a(j):return 2*cos(pi*(p-j/2)/T)
    count=Counter()
    for l in range(1,int(p)+1):
        for m,n in combinations(range(1,int(p-l)+2),2):
            n-=1
            t=2*p-(m+n)/2-l
            P=a(m);Q=a(n)*z(t);E=z(-m/2);H=z(t+n/2)
            D=P-E;F=Q-H;W=E+H
            assert abs(W-z(p-(m+l)/2)*a(l))<1.e-11
            assert all(cross(x,y)>0 for x,y in combinations([P,D,W,F,Q],2))
            strict(P,Q,D,W,F)
            count['hex']+=1
        for m in range(1,int(p-l)+1):
            t=2*p-m/2-l
            P=a(m);Q=z(t);E=z(-m/2);D=P-E;W=E+Q
            assert all(cross(x,y)>0 for x,y in combinations([P,D,W,Q],2))
            count['box']+=1
    print('PASS disjoint geometry',p,dict(count))
def ratio(J,w,l,m,n):
    p,Y=params(J,w);T=3*p;C=2*p
    assert p>max(m,n)+l and l>0
    cs=[mp.cos(mp.pi*(y+mp.mpf('.5'))/T) for y in Y]
    def D(r,x):
        args=[mp.cos(mp.pi*(x-i-mp.mpf('.5'))/T) for i in range(r)]
        return mp.fprod((v+c)/(v-c) for c in cs for v in args)
    def BB(x):
        def one(t):
            def block(y):return mp.sin(mp.pi*(t+y)/(2*T))/mp.sin(mp.pi*(t-y)/(2*T))
            return mp.fprod(block(y)*block(T-y)/block(y+1)/block(T-1-y) for y in Y)
        return mp.fprod(one(x+i-j+mp.mpf(n-m)/2) for i in range(m) for j in range(n))
    def test(x):
        raw=D(m,C-l+x)*D(n,C-l+x)*D(m+n,2*C-l+x)
        tree=BB(p-mp.mpf(m+n)/2-l+x)
        for r in (m,n):
            if not r:continue
            tri=x*D(r,C+r+x)
            zero=D(r,T-l+x)*D(r,p+x)/x
            tree*=-tri*zero
        return raw,tree
    x=mp.mpf('1e-22')
    a,b=test(x);c,e=test(2*x)
    err=max(abs(a/b-1),abs(a/c-1),abs(b/e-1))
    assert err<mp.mpf('1e-15'),(err,a,b)
    print('PASS disjoint coefficient',J,'w',float(w),'l m n',l,m,n,'err',mp.nstr(err,4))
if __name__=='__main__':
    for N in [1,2,3,4,5,8,13,23]:sites(N)
    for J in 'GFEU':
        w=mp.sqrt(53)
        direct(float(params(J,w)[0]))
        for l,m,n in [(1,1,0),(1,1,1),(2,3,2),(2,1,4)]:ratio(J,w,l,m,n)
