"""Angular coefficients and strict geometry for all translated contacts.
No book code. Use mpmath for the pole and two simple-zero limits.
"""
import mpmath as mp
from math import pi,sqrt,sin,cos
from cmath import exp,phase
from itertools import combinations
from functools import lru_cache
mp.mp.dps=75

def cross(x,y):return (x.conjugate()*y).imag
def strict(P,Q,D,W,F):
    # Solve supporting planes in the lifted 3D geometry, checking every cell.
    Z=P+Q;Y=D+W;X=F+W
    assert abs(X+D-Z)<1.e-10 and abs(Y+F-Z)<1.e-10
    def check(vertices,faces):
        heights={}
        for name,face in enumerate(faces):
            a,b,c=[vertices[i] for i in face[:3]]
            u=b[0]-a[0];v=c[0]-a[0];det=cross(u,v)
            if det<1.e-11:return False
            for i,(z,h) in vertices.items():
                m=h-a[1]-((b[1]-a[1])*cross(z-a[0],v)+(c[1]-a[1])*cross(u,z-a[0]))/det
                if i in face and abs(m)>1.e-6:return False
                if i not in face and m<1.e-10:return False
        return True
    for flip in [0,1]:
        # second case by central reflection
        G=W if flip else D+F
        cells=['OPD','OFQ','PZY','QXZ','DPY','FXQ']+(['ODYG','OGXF','GYZX'] if flip else ['ODGF','DYZG','FGZX'])
        loc=dict(zip('OPQZDYXFG',[0,P,Q,Z,D,Y,X,F,G]))
        for high in [20,1.e3,1.e5,1.e7]:
            pts={i:(z,high if i in 'PQ' else int(i in ('ODF' if flip else 'ZYX'))) for i,z in loc.items()}
            if check(pts,cells):break
        else:raise ArithmeticError((P,Q,D,W,F,flip))
def params(J,w):
    p={'G':w+mp.mpf(1)/3,'F':2*w+mp.mpf(1)/2,'E':3*w+1,'U':4*w+1}[J]
    return p,[w,w+p,2*p,3*p] if J!='U' else [2*w+1,6*w+2,2*p,3*p]
def geometry(J,w):
    p=float(params(J,w)[0]);T=3*p;C=2*p
    def z(x):return exp(1j*pi*x/T)
    def A(i):return 2*cos(pi*(p-i/2)/T)
    def B(i):return 2*sin(pi*i/(2*T))
    count=0
    for n in range(2,int(p)+1):
        for m in range(2,n+1):
            for r in range(1,m):
                t=p-(m+n)/2+r
                P=A(m);Q=A(n)*z(t)
                D=A(m-r)*z(r/2);F=A(n-r)*z(t-r/2)
                E=P-D;H=Q-F;W=H+E
                assert max(abs(E-B(r)*z(-(p+m-r)/2)),abs(H-B(r)*z(t+(p+n-r)/2)),abs(W-B(r)*z((p-m+r)/2)))<1.e-11
                assert all(cross(a,b)>0 for a,b in combinations([P,D,W,F,Q],2))
                strict(P,Q,D,W,F)
                count+=1
    print('PASS geometry',J,'w',float(w),'p',round(p,4),'triples',count,'strict subdivisions',2*count)
def compare(J,w,n,m,r):
    p,Y=params(J,w);T=3*p;C=2*p;eps=mp.mpf('1e-22')
    assert 1<=r<min(m,n)
    const=[mp.cos(mp.pi*(y+mp.mpf('.5'))/T) for y in Y]
    def D(s,t):
        def step(v):
            a=mp.cos(mp.pi*(v-mp.mpf('.5'))/T)
            return mp.fprod((a+b)/(a-b) for b in const)
        return mp.fprod(step(t-j) for j in range(s))
    # From 07 first-particle sine blocks, independent of the mixed ratio.
    @lru_cache(None)
    def B1(x):
        def block(t):return mp.sin(mp.pi*(x+t)/(2*T))/mp.sin(mp.pi*(x-t)/(2*T))
        return mp.fprod(block(y)*block(T-y)/block(y+1)/block(T-1-y) for y in Y)
    def BB(x):return mp.fprod(B1(x+j)**(r-abs(j)) for j in range(1-r,r))
    def K(j,x):
        return mp.fprod(D(r,x+(T+r)/2+sign*(p-mp.mpf(j)/2)) for sign in [-1,1])
    def ratio(x):
        # actual external/inner charged amplitude from integer movement of the four V leaves
        return 1/(D(r,p-m+r+x)*D(r,p-n+r+x)*D(2*r,-p+r+x))
    def coeff(x):
        tree=x*BB(C+x)
        order=[tree]
        full=BB(C+x)
        for i in (m,n):
            j=i-r
            a=x*K(j,(p+i)/2+x)
            b=K(j,(p-i)/2+x)/x
            assert abs(K(j,(T-i)/2+x)/(K(j,(p-i)/2+x)*K(j,(p+i)/2-x))-1)<mp.mpf('1e-42')
            order.extend([a,b])
            tree*=a*b
            full*=K(j,(T-i)/2+x)
        return order+[tree,ratio(x)*x],abs(full/ratio(x)-1)
    t1,e1=coeff(eps);t2,e2=coeff(2*eps)
    err=max(abs(a/b-1) for a,b in zip(t1,t2))
    assert err<mp.mpf('1e-15') and max(e1,e2)<mp.mpf('1e-42')
    agree=abs(t1[-2]/t1[-1]-1)
    assert agree<mp.mpf('1e-15')
    print('PASS coefficient',J,'w',float(w),'m n r',m,n,r,'signs [BB,outer,zero,outer,zero,tree,raw]',[int(mp.sign(x)) for x in t1],'scaling',mp.nstr(err,3),'relative',mp.nstr(agree,3),'germ',mp.nstr(e1,3))
if __name__=='__main__':
    for J in 'GFEU':
        for d in [2,11,53]:
            w=mp.sqrt(d)
            geometry(J,w);compare(J,w,2,2,1)
            if params(J,w)[0]>5:compare(J,w,5,4,3)
            if params(J,w)[0]>7:compare(J,w,7,5,2)
