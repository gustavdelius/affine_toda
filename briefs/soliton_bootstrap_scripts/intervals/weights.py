"""Whole horizontal character of the predicted UU simple by the standard expansion."""
from diagrams import here,Counter
from fast import Fast
from functools import cache
import sys,ast
files=sys.argv[1:]
sys.path.insert(0,str(here.parent/'quintic'))
from local_maps import Data,mp,daughter,build_z

def add(W):
    return Counter(map(tuple,W))

def mul(U,V):
    C=Counter()
    for a,r in U.items():
        for b,s in V.items():C[tuple(x+y for x,y in zip(a,b))]+=r*s
    return C

mp.mp.dps=45
D=Data(mp.sqrt(7))
J,U,*_=daughter(D,'U')
_,Y,*_=daughter(D,'Y')
_,Z=build_z(D,J,U)
A,B,C,F=[add(X) for X in (D.B.W,Y,Z,U)]
fund={1:A,2:B,3:C,4:B,5:A,6:F}
q=Fast('E6',8)
target=((1,3),(5,3),(6,8))
W=Counter()
for v,c in q.canonical(target)[1].items():
    factors=q.label(target,v)
    f=Counter({(0,0,0,0):1})
    for i,p in factors:f=mul(f,fund[i])
    for wt,n in f.items():W[wt]+=sum(c.values())*n
    print('term',factors,sum(c.values()),sum(f.values()))
assert min(W.values())>=0 and sum(W.values())==40911
for name in files:
    sectors={}
    for line in (here/name).read_text().splitlines():
        if not line.startswith('rank ('):continue
        a,t=line.split(') ')
        wt=ast.literal_eval(a[5:]+')')
        n,m=map(int,t.split(' x '))
        sectors[wt]=n
        assert n==W[wt],(wt,n,W[wt])
    assert len(sectors)==29
    assert all(sectors.get(tuple(sorted(map(abs,v),reverse=True)),0)==n for v,n in W.items())
    print('PASS',name,'complete horizontal character',sum(W.values()),'sectors',len(sectors))
