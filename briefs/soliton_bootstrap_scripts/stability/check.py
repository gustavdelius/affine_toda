"""Independent finite tests for the filtration and the first triality wall.
Only the Python standard library is used. Run with python3 -u check.py."""
from cmath import exp, phase
from math import pi, sqrt, cos
from itertools import product
from collections import Counter

def multiply(A,B):
    Bt=list(zip(*B))
    return [[sum(x*y for x,y in zip(row,col)) for col in Bt] for row in A]

def columns(kind,n):
    # Integer evaluations. C^* is lower triangular, solved by forward substitution.
    e=3 if kind=='G' else 2
    s={'B':1,'C':n-1,'F':2,'G':1}[kind]
    r,b={'B':(n,n-1),'C':(n,1),'F':(6,3),'G':(3,3)}[kind]
    d=[1]*s+[e]*(n-s)
    x=10**4  # separate polynomial coefficients, all of which are tiny
    D=[sum(x**p for p in range(h)) for h in d]
    C=[[D[j]*int(i<=j) for j in range(n)] for i in range(n)]
    # compute -(C*)^{-1}C
    W=[]
    for i in range(n):
        u=[-v*x**(d[i]-1) for v in C[i]]
        assert all(v%D[i]==0 for v in u)
        W.append([v//D[i]-sum(row[j] for row in W) for j,v in enumerate(u)])
    bounds=[]
    M=C
    for k in range(r):
        mn=[]; mx=[]
        for j in range(n):
            support=set()
            for i in range(n):
                assert M[i][j]>=0 and M[i][j]%D[j]==0
                if i-j>k: assert M[i][j]==0
                t=M[i][j]//D[j]
                a=0
                while t:
                    assert t%x<10
                    if t%x:support.add(a)
                    t//=x
                    a+=1
            mn.append(min(support)); mx.append(max(support))
        u,v=max(mn),min(mx)
        c={'B':max(k-1,0),'C':0,'G':(0,0,1)[k%3],'F':(0,0,0,1,1,2)[k%6]}[kind]
        assert u<=c<=v
        bounds.append((u,v))
        M=multiply(M,W)
    assert M==[[-v*x**b for v in row] for row in C]
    if kind in 'FG':print('PASS',kind,'support extrema',bounds)
    # Check the left eigenvector directly from the relative Cartan matrices
    w=sqrt(17)
    T=r*w+b/e
    x=exp(1j*pi/(e*T)); u=exp(1j*pi*w/T)
    D=[sum(x**p for p in range(h)) for h in d]
    h=[0]
    for a in d[:-1]:h.append(h[-1]-(w+1-1/a)/2)
    # z C^{-1} C* = -u z. Solve by the columns in descending order.
    # More simply, (C* + u C) has a left null vector y, z=yC.
    z=[1]
    for i in range(n-1):
        prev=(z[i-1]/D[i-1]) if i else 0
        y=z[i]/D[i]-prev
        z.append(z[i]+y*D[i].conjugate()/u)
    y=z[-1]/D[-1]-z[-2]/D[-2]
    assert abs(u*z[-1]+y*D[-1].conjugate())<1e-10
    for v,a in zip(z,h):
        assert abs(phase(v*exp(-1j*pi*a/T)))<1e-11
for t,n in [('F',4),('G',2)]+[(kind,n) for kind in 'BC' for n in range(2,15)]:
    columns(t,n)
print('PASS graded periods, supports, bandwidth, charge phases for F,G and B,C ranks 2..14')

# Direct G2 models of tau^{-k}N_i(m), i=0,1. Each pair of numbers is
# (degree, dimension) on one restriction to the vertex ring.
# For V, quotient plane with moving boundary lines: composing all the
# top arrows has rank 0 exactly when the endpoint lines coincide.
def vertex(k,i,m,j,a):
    if (k,i)==(0,0):return int(j==0 and 0<=a<3*m and a%3==0)
    if (k,i)==(0,1):return int(0<=a<m)
    if (k,i)==(1,0):return int(0<=a<3*m and (j==1 or a%3!=0))
    if (k,i)==(1,1):
        if j==0:return int(1<=a<=m)
        return int(0<=a<m)+int(1<=a<=m)
    if (k,i)==(2,0):return int(1<=a<=3*m and (j==1 or a%3==0))
    if (k,i)==(2,1):return int(j==1 and 1<=a<=m)
    raise ValueError()

def linear(k,i,m,j,a,b):
    v=vertex(k,i,m,j,a);u=vertex(k,i,m,j,b)
    rank=min(v,u)
    if (k,i,j)==(1,1,1) and a==0 and b==m and m%3==0:rank=0
    return v-rank,u-rank

def name(k,i):
    return ('CB','UV','WL')[k][i]
def objects(p):
    out=[]
    for k,i,m in product(range(3),range(2),range(1,p+2)):
        support=[a for a in range(3*m+1) if any(vertex(k,i,m,j,a) for j in (0,1))]
        for s in range(-min(support),p-max(support)+1):
            out.append((k,i,m,s))
    return sorted(out,reverse=True)
def ang(Y,T):
    k,i,m,s=Y
    return 2*s-2*k*(T-1)+(m-1 if i else T+1+3*(m-1))
def space(G,F,q):
    # Hom(G,F[q]) after rotation by tau^l of domain, evaluated by multiplication
    l,j,n,c=G; k,i,m,a=F
    d=k-l
    if d<0:d+=3; a-=3; q-=1
    if q not in (0,1):return 0
    return linear(d,i,m,j,c-a,c-a+n*(1 if j else 3))[q]
def support(Y):
    k,i,m,s=Y
    v=[a+s for a in range(3*m+1) if vertex(k,i,m,0,a) or vertex(k,i,m,1,a)]
    return (name(k,i),min(v),max(v))

def check_wall(p):
    T0=p+2
    T=T0-(sqrt(5)-2 if p!=12 else 14-(3*sqrt(17)+1))
    allobjs=objects(p)
    pairs=[]
    homgap=10**5
    for ix,F in enumerate(allobjs):
        for iy,G in enumerate(allobjs):
            for q in range(3):
                dim=space(G,F,q)
                if not dim:continue
                if F!=G or q:
                    homgap=min(homgap,ang(G,T)-ang(F,T)+6*T*q)
                if not q:continue
                if q==1 and (ix>iy or F[:2]==G[:2]):continue
                gap=ang(G,T0)-ang(F,T0)+6*T0*(q-1)
                assert gap>=0
                if not gap:
                    assert dim==1
                    assert abs(ang(G,T)-ang(F,T)+6*T*(q-1)-(T-T0))<1e-8
                    pairs.append((support(G),support(F),q-1))
    assert homgap>1-1e-9
    expected=[]
    for j in range(1,p//3+1):
        expected.extend([(('C',0,3*j-3),('B',3*j,p),0),
                         (('B',0,p-3*j),('U',p-3*j+1,p),0),
                         (('W',0,3*j-1),('L',3*j,p),0),
                         (('L',0,p-3*j),('C',p-3*j+3,p),1)])
    assert sorted(expected)==sorted(pairs),(p,set(expected)^set(pairs))
    print('PASS p=%d, elementary=%d, first crossings=%d, smallest Hom gap=%.6f'%
          (p,len(allobjs),len(pairs),homgap))
    if p==12:
        print('     ',dict(Counter((a[0],b[0],q) for a,b,q in pairs)))
for p in (6,7,8,9,10,11,12,13,14,15,18,21):check_wall(p)
