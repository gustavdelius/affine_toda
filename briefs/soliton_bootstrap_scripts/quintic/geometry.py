"""Exhaust the specified angular fans. Test strictly positive reciprocal lifts."""
from fractions import Fraction
from itertools import combinations
from collections import defaultdict,Counter
from math import pi,cos,sqrt,e
from cmath import exp
import numpy as np
from scipy.optimize import linprog
# Angles (a*w+l)/8
T=(48,12)
w,b,c,d=(8,0),(24,4),(8,4),(32,8)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[0],x[1]-y[1]
def half(x):
    assert x[0]%2==x[1]%2==0
    return x[0]//2,x[1]//2
def reflect(x):return sub(T,x)
def require(label,ok,*args):
    print('PASS' if ok else 'FAIL',label,*args)
    if not ok:raise AssertionError(label)
angles={}
def tri(i,j,k,ij,jk,ik):
    assert add(add(ij,jk),ik)==add(T,T)
    for a,h,s,x in [(i,j,k,ij),(j,k,i,jk),(i,k,j,ik)]:
        angles[a,h,s]=angles[h,a,s]=x
for i in 'UV':tri(i,i,i,d,d,d)
for i,j,x in [('V','Y',w),('V','U',b),('U','Z',c)]:
    tri(i,i,j,x,reflect(half(x)),reflect(half(x)))
tri('V','U','Y',(20,6),(40,10),(36,8))
tri('V','Y','Z',(12,0),(44,12),(40,12))
edges=defaultdict(list)
for (a,h,s),x in angles.items():
    edges[a].append((h,s,reflect(x),angles[h,s,a]))
for i in 'UVYZ':
    step=4 if i in 'UZ' else 8
    for m in range(step,13,step):
        edges[i].append((i,'B'+i+str(m//step),(0,m),half(add(T,(0,m)))))
def restrict(interval,v):
    # Restrict to v>0. Endpoints rational, domain irrational.
    lo,hi=interval
    a,l=v
    if a>0:lo=max(lo,Fraction(-l,a))
    elif a<0:hi=min(hi,Fraction(l,-a)) if hi is not None else Fraction(l,-a)
    elif l<=0:return None
    if hi is None or lo<hi:return lo,hi
def fans(ext,t,end=None):
    def step(path,sides,remain,phis,interval):
        if remain==(0,0):
            if len(sides)>1 and path[-1]==(end or ext):
                yield path,sides,phis,interval
            return
        for j,s,delta,L in edges[path[-1]]:
            assert min(delta)>=0 and sum(delta)>0
            u=sub(remain,delta)
            if min(u)<0:continue
            phase=add(u,L)
            bounds=interval
            if phis:
                bounds=restrict(bounds,sub(phase,phis[-1]))
                if bounds:bounds=restrict(bounds,sub(T,sub(phase,phis[0])))
            if bounds:yield from step(path+j,sides+[s],u,phis+[phase],bounds)
    yield from step(ext,[],t,[],(2,None))
def find():
    results=[]
    for ext,t in [('Z',d),('Z',reflect(d)),('Z',b),('Z',reflect(b)),('U',w),('U',reflect(w))]:
        rows=list(fans(ext,t))
        print(ext,t,'fans',len(rows))
        for path,sides,phis,domain in rows:
            print(' ',path,sides,domain,'pair angles',*[sub(q,p) for p,q in combinations(phis,2)])
            results.append((path,''.join(sides)))
    require('ground rays with simple vertices and optional singlet sides',
            sorted(results)==sorted([('ZUVUZ','UVVU'),('ZYUYZ','VVVV'),('ZUYZ','UVV'),
                ('ZYUZ','VVU'),('ZUVZ','UVY'),('ZVUZ','YVU'),('ZUUZ','UUU'),('ZYUUYZ','VVBU1VV')]))
    require('no shifted UV fan',all(not list(fans('U',t,'V')) for t in [(20,2),(28,10)]))
def lift(P,cells):
    # Variables are heights plus the gradient and intercept on every cell.
    n=len(P)
    eq=[];ineq=[]
    for i,C in enumerate(cells):
        for j,x in enumerate(P.values()):
            v=np.zeros(n+3*len(cells))
            v[j]=1
            v[n+3*i:n+3*i+3]=[-x.real,-x.imag,-1]
            (eq if list(P)[j] in C else ineq).append(v)
    sol=linprog(np.zeros(len(eq[0])),A_eq=eq,b_eq=np.zeros(len(eq)),
            A_ub=-np.stack(ineq),b_ub=-np.ones(len(ineq)),bounds=(None,None),method='highs')
    assert sol.success and max(abs(eq@sol.x))<1e-6 and min(ineq@sol.x)>.99999
    return [complex(*v[:2]) for v in sol.x[n:].reshape((-1,3))]
def check(omega,t,route):
    rad=lambda a:pi*(a[0]*omega+a[1])/(48*omega+12)
    M=dict(V=1,Y=2*cos(rad(w)/2),U=2*cos(rad(b)/2))
    M['Z']=2*M['U']*cos(rad(c)/2)
    M['Z1']=2*M['U']*cos(rad(w)/2)
    path,sides,ph,_=next(f for f in fans("Z",t) if f[0]==route)
    n=len(sides)
    M['Y1']=sqrt(1+M['U']**2+2*M['U']*cos(rad((20,2))))
    s=[M[i]*exp(1j*(rad(v)-rad(t)/2)) for i,v in zip(sides,ph)]
    q=M['Z']*exp(-1j*rad(t)/2)
    P={-1:0j,-2:2*q.real}
    def vertex(mask):
        P[mask]=q+sum(x for j,x in enumerate(s) if mask>>j&1)
        return mask
    cells=[]
    for j in range(n):
        a=((1<<n)-(1<<j));h=(1<<n)-(2<<j)
        cells.extend([[-1,vertex(a),vertex(h)],[-2,vertex((1<<n)-1-a),vertex((1<<n)-1-h)]])
        assert abs(abs(P[a])-M[path[j]])<1e-10
        assert abs(abs(P[h])-M[path[j+1]])<1e-10
    assert abs(P[(1<<n)-1]-q.conjugate())<1e-10
    # A generic lifting of the four generators gives six parallelograms.
    # A generator not in the selected pair occurs if its reduced cost is negative.
    heights=[.31,-.65,.74,.82][:n]
    L=np.array([[z.real,z.imag] for z in s])
    special={'ZUVUZ':{(0,3):'Z1'},'ZYUYZ':{(1,2):'Y'},
             'ZUYZ':{(0,1):'Y1',(0,2):'Y'},'ZYUZ':{(1,2):'Y1',(0,2):'Y'}}[path]
    for i,j in combinations(range(n),2):
        g=np.linalg.solve(L[[i,j]],np.array(heights)[[i,j]])
        z=heights-L@g
        assert min(abs(z[k]) for k in range(n) if k not in (i,j))>1e-7
        m=sum(1<<k for k in range(n) if z[k]<-1e-8)
        a,h,k,l=map(vertex,[m,m+(1<<i),m+(1<<i)+(1<<j),m+(1<<j)])
        if (i,j) in special:
            key=special[i,j]
            assert abs(abs(P[a]-P[k])-M[key])<1e-10
            cells.extend([[a,h,k],[a,k,l]])
        else:cells.append([a,h,k,l])
    coords=lift(P,cells)
    shared=defaultdict(list)
    area=0.
    cross=lambda a,b:(a.conjugate()*b).imag
    for C,x in zip(cells,coords):
        area+=abs(sum(cross(P[i],P[j]) for i,j in zip(C,C[1:]+C[:1])))/2
        for i,j in zip(C,C[1:]+C[:1]):shared[tuple(sorted((i,j)))].append(x)
    assert abs(area-abs(cross(q,q.conjugate())))<1e-8
    lengths=[]
    for (i,j),v in shared.items():
        if len(v)==2:
            assert abs(((v[0]-v[1]).conjugate()*(P[i]-P[j])).real)<1e-6
            lengths.append(abs(v[0]-v[1]))
    four=sum(len(C)==4 for C in cells)
    assert len(cells)-four==10
    count=13+2*four
    assert Counter(map(len,shared.values()))=={2:count,1:4}
    require('strict lift and directed momenta '+path,len(lengths)==count and min(lengths)>0,
            omega,'trivalent 10, elastic',four,'min edge',min(lengths),'diagonals',[(a,M[a]) for a in special.values()])
if __name__=='__main__':
    find()
    for x in [sqrt(7),e,sqrt(11),2+sqrt(2)/100,12+sqrt(2)]:
        for t,route in [(d,'ZUVUZ'),(b,'ZYUYZ'),(reflect(d),'ZUYZ'),(reflect(d),'ZYUZ')]:
            check(x,t,route)
