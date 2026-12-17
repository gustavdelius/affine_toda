"""Add shifted copies of known simple fusion images as side lines.
All pole arithmetic in eighths, including the central amplitude for shifted copies.
Only the convexity inequalities for the conjectural excited triangles are numerical.
"""
import scan as S
from scan import *
from math import atan2,sqrt
from typing import NamedTuple
@lru_cache(None)
def gamma(i,j,u):
    # Signed scalar order of Fij. Arguments used have |u| < 3T.
    def h(z):
        def gp(v):return int(v[0]==0 and v[1]<=0 and v[1]%8==0)
        return gp(add(z,u))-gp(sub(z,u))
    ans=0
    for y in get(i,j):
        v=mul(y,2)
        r=add(v,(0,8))
        ans+=h(r)
        for k in range(1,5):ans+=(-1)**k*(h(sub(mul(unit,k),v))+h(add(mul(unit,k),r)))
    return ans
@lru_cache(None)
def raw(i,j,u):
    return gamma(i,j,u)+sum(1 for y in get(i,j) if sub(u,mul(y,2))[0]==0 and sub(u,mul(y,2))[1]%8==0)
def theta(p):
    return (sqrt(S.D)*p[0]+p[1])*pi/(sqrt(S.D)*48+12)
class Edge(NamedTuple):
    a:int
    b:int
    s:object
    delta:tuple
    # left part l of psi for side as first member, r for side as second
    l:float
    r:float
    l0:tuple
    r0:tuple
    step:tuple
    def excited(self):return self.step!=zero
    def br(self):return type(self.s)==tuple
    def source(self):return key(self.a,self.b,self.delta)
    def name(self):
        if self.br():return 'B%d.%d'%self.s
        return str(self.s)+('[-%d/8]'%self.step[1] if self.excited() else '')
    def parts(self,first,reference):
        if not self.excited():return [(self.s, self.l0 if first else self.r0)]
        shift=self.step if reference else zero
        p=sub(cross(self.delta),mul(shift,-1))
        if first:
            v=add(unit,shift if self.step[1]%(2*spacing(self.a)) else zero)
            return [(self.b,v),(self.a,sub(v,p))]
        v=add(unit,shift if self.step[1]%(2*spacing(self.b)) else zero)
        return [(self.a,v),(self.b,sub(v,p))]
def network(mode):
    a,b,c=[theta(mul(z,2)) for z in [S.a,S.b,S.c]]
    M={1:2*cos(b/2),2:1,4:2*cos(a/2)}
    M[3]=2*M[1]*cos(c/2)
    links=defaultdict(list)
    for i in M:
        for j,s,d,l,r in S.arms[i]:
            if order(i,j,cross(d))!=1:continue
            links[i].append(Edge(i,j,s,d,theta(l),theta(r),l,r,zero))
            if mode==0 or type(s)==tuple or mode==1 and max(i,j)>2:continue
            for n in range(1,10000):
                h=(0,2*min(spacing(i),spacing(j))*n)
                p=sub(cross(d),h)
                if not pos(p):break
                if order(i,j,p)!=1:continue
                alpha=atan2(M[j]*sin(theta(p)),M[i]+M[j]*cos(theta(p)))
                beta=theta(p)-alpha
                assert alpha>0 and beta>0
                links[i].append(Edge(i,j,s,cross(p),pi-beta,pi-alpha,l,r,h))
            else:raise ValueError('increase shift limit')
    return links
def rescat(A,B,mid):
    def arg(x,y):return add(add(x,mid),y)
    if not A.excited() and not B.excited():
        p=arg(A.l0,B.r0)
        assert inside(p)
        return central(A.s,B.s,p),p
    if A.br() or B.br():
        m=0
        for a,x in A.parts(True,False):
            for b,y in B.parts(False,False):
                m+=central(a,b,arg(x,y))
        return m,None
    x0=add(A.l0,A.step) if A.step[1]%(2*spacing(A.a)) else A.l0
    y0=add(B.r0,B.step) if B.step[1]%(2*spacing(B.b)) else B.r0
    p=arg(x0,y0)
    m=raw(A.s,B.s,p)
    for ref,sgn in [(True,-1),(False,1)]:
        for a,x in A.parts(True,ref):
            for b,y in B.parts(False,ref):
                m+=sgn*gamma(a,b,arg(x,y))
    return m,p
def graphs(mode=0):
    links=network(mode)
    def loop(i,j,es,phi,cs):
        for B in links[j]:
            p=add(phi,B.delta)
            if not inside(p):continue
            mid=zero
            extra=[]
            for idx in range(len(es)-1,-1,-1):
                A=es[idx]
                q=A.l+B.r+theta(mid)
                if q>=pi-1.e-10:break
                m,pt=rescat(A,B,mid)
                extra.append((idx,len(es),pt,m))
                mid=add(mid,A.delta)
            else:
                path=es+[B]
                core=cs+extra
                if len(path)>1 and i<=B.b:yield key(i,B.b,p), (path,p,core)
                yield from loop(i,B.b,path,p,core)
    for i in links:yield from loop(i,i,[],zero,[])
def simple(g):
    es,p,cs=g
    return ''.join(str(e.a) for e in es)+str(es[-1].b)+'/'+','.join(e.name() for e in es)+'@'+f(half(p))+' '+str([m for i,j,v,m in cs])
def obs(g):return len(g[0])+sum(m for i,j,v,m in g[2])
if __name__=='__main__':
    start()
    seen=set(S.trees)
    for mode in range(3):
        inc=set()
        errors=[]
        for z,g in graphs(mode):
            if len(S.roots.get(z,[]))!=obs(g):errors.append((z,g))
            else:inc.add(z)
        print(mode, 'new', Counter((z[:2],len(S.roots[z])) for z in inc-seen))
        seen.update(inc)
        print(len(errors),'errors',Counter((len(S.roots.get(z,[])),obs(g)) for z,g in errors))
        for z,g in errors[:3]:print(simple(g),z)
    print('unresolved', Counter((z[:2],len(S.roots[z])) for z in S.roots if z not in seen))
