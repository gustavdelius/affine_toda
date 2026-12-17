"""Additional structural inputs. Names of types follow the quantum diagram, short end first."""
from check import Model,Counter
from itertools import product
from math import pi,sqrt,cos,sin
from cmath import exp
import sympy as sp
from mixed import cds,period,T as Tf,w as wf,divisor,key
from signs import cds as gblocks,mp,div
from blocks import normal
from signs import scalar

def tables():
    for typ,ns in [('B',range(2,8)),('C',range(2,8)),('G',[2]),('F',[4])]:
        for n in ns:
            M=Model(typ,n)
            r,b,e=M.r,M.b,M.e
            d=[e//a for a in M.step]
            ck={'B':[max(0,k-1) for k in range(n)],'C':[0]*n,'G':[0,0,1],'F':[0,0,0,1,1,2]}[typ]
            for (k,i),(a,c) in M.edges.items():
                assert a<=ck[k]<=c and c<=k*(e-1)
            if typ in 'GF':
                pairs=[(k,a) for k in range(r) for a in M.V[k,0,1].elements()]
                assert sorted(pairs)==[(0,0),(1,1)]+([(2,1),(2,2),(3,2),(4,3)] if typ=='F' else [])
            for w in (sqrt(5),sqrt(14),sqrt(17),100+sqrt(2)):
                T=r*w+b/e
                a=pi/(2*e*T)
                mu=[1.]
                for i in range(n):
                    A=2*cos((e*w+e-M.step[i])*a)*mu[i]
                    if i:A-=sin(d[i]/d[i-1]*a)/sin(a)*mu[i-1]
                    mu.append(A)
                assert abs(mu.pop())<1e-11 and min(mu)>0
                v=[m*exp(-1j*a*(i*e*w+M.offset[i])) for i,m in enumerate(mu)]
                z=exp(2j*a)
                def C(x):
                    return sp.Matrix([[sum(x**j for j in range(d[k])) if i<=k else 0 for k in range(n)] for i in range(n)])
                # v is the left charge on projective multiplicities.
                err=sp.Matrix([v])*(-C(z).inv()*C(1/z).T-exp(1j*pi*w/T)*sp.eye(n))
                assert max(abs(complex(x)) for x in err)<1e-10
            print('PASS period/positivity, c_k, degree bounds, charge at four w',typ,n)
    M=Model('G',2)
    vertices=[a for a in product(range(4),repeat=6) if sum(x*x for x in a)-sum(a[i]*a[j] for i,j in [(0,1),(1,2),(0,3),(1,4),(2,5)])==1]
    counts=Counter()
    dims=set()
    for k,i,m,a in M.objects(2):
        t=tuple(sum(M.V[k,j,i][g-a-l*M.step[i]] for l in range(m)) for j in [1,0] for g in range(3))
        assert t in vertices
        dims.add(t);counts[2*k+i]+=1
    assert len(vertices)==36 and len(dims)==20 and [counts[k] for k in range(6)]==[3,6,1,3,1,6]
    print('PASS E6 36 roots, 20 distinct elementary dimensions',dict(counts))

def orders():
    for typ,M,ids in [('G',Model('G',2),[2,1]),('F',Model('F',4),[2,4,3,1])]:
        for i,cd in enumerate(ids):
            for m in range(1,8):
                target=[1+int(m>1),int(i+1<len(ids))+(min(m,M.step[i-1]//M.step[i]) if i else 0)]
                if typ=='G':
                    w=mp.sqrt(17);T=3*w+1
                    H=6*T/(T+1)
                    s=mp.mpf(M.step[i])/3
                    base=[y*T/H for y in gblocks(11*cd,H)]
                    D=div([y+s*(a-b) for y in base for a,b in product(range(m),repeat=2)],T)[1]
                    found=[D[mp.nint(x*10**52)] for x in (s,w+1-s)]
                else:
                    s=period[cd]
                    D=divisor((cds(cd,cd),s*(a-b)) for a,b in product(range(m),repeat=2))[1]
                    found=[-D[key(x)] for x in (s,wf+1-s)]
                    w=mp.sqrt(17);T=6*w+mp.mpf('1.5')
                    base=[mp.mpf(str(y.coeff(wf)))*w+mp.mpf(str(y.subs(wf,0))) for y in normal(cds(cd,cd))[1]]
                    s=mp.mpf(int(2*s))/2
                assert found==target,(typ,i,m,found,target)
                def value(x):
                    return mp.fprod(scalar(base,T,x+s*j)**(m-abs(j)) for j in range(1-m,m))
                eps=mp.mpf('1e-21')
                for x,k in zip((s,w+1-s),target):
                    assert abs(value(x+eps/2)/value(x+eps)-2**k)<mp.mpf('1e-16')
        print('PASS',typ,'CDS diagonal orders at both openings, levels 1..7')
if __name__=='__main__':
    tables()
    orders()
