"""Recover the inputs for reflection from actual open-strip orders alone.
Also check mesh elimination and compatibility for small multisets."""
import csv
from pathlib import Path
from ast import literal_eval
from functools import cache
from itertools import product, combinations, combinations_with_replacement
from collections import Counter
from rule import Model,decompose
from check import graph

def read_tails():
    old=Path(__file__).resolve().parents[1]/'divisors'/'sqrt11-poles.csv'
    inventory=Counter()
    with old.open() as f:
        for row in csv.DictReader(f):
            a,b=[' U V Z Y'.split()[int(k)-1] for k in row['ij']]
            for col in ('t_quarters','cross_quarters'):
                v,l=literal_eval(row[col])
                assert v%2==0
                inventory[a,b,v//2,l]=inventory[b,a,v//2,l]=int(row['order'])
    # E6 from the path V0--Y0--Z--Y1--V1 and Z--U.
    names='VYZYVU'
    phase=[0,0,0,2,2,1]
    parity=[0,1,0,1,0,1]
    adj=[[1],[0,2],[1,3,5],[2,4],[3],[2]]
    adj=dict(enumerate(adj))
    @cache
    def tails(x,y,d):
        l=(phase[y]-phase[x])%4
        s=inventory[names[x],names[y],d,l-4] if d>0 else 0
        t=inventory[names[x],names[y],d,7+(l-7)%4] if d<12 else 0
        return s,t
    # Reconstruct the full cover in advance of reading the cluster head list.
    pred={}
    for x,y,d in product(adj,adj,range(1,13)):
        if (parity[x]+parity[y]+d)%2:continue
        m,n=tails(x,y,d)
        if not m:continue
        def offset(z):return parity[x]^parity[z]
        if d==12:out=()
        else:
            root={z:tails(z,y,d-offset(z))[1] for z in adj}
            out=decompose(adj,root,x,d,offset)
            assert len(out)==2+n-m
        pred[x+1,y+1,d]=(m,'*'.join('%d[%d]'%(z+1,r) for z,r in sorted(out)) or '1')
    wanted=Path(__file__).resolve().parent.parent/'cluster'/'E6.csv'
    with wanted.open() as f:
        for row in csv.DictReader(f):
            k=tuple(int(row[z]) for z in ('i','j','gap'))
            assert pred.pop(k)==(int(row['order']),row['head'])
    assert not pred
    print('PASS inverse F from physical strip orders to 132 E6 heads including phases')

def multi(f):
    M=Model(f)
    C=graph(M.adj,M.h)
    @cache
    def root(v,u,d):
        return Model.root(M,v,u,d)
    M.root=root
    count=0
    for parity in (0,1):
        labels=[(x,t) for t in range(M.h) for x in M.vertices if (x[0]+t)%2==parity]
        for L in combinations_with_replacement(labels,4):
            out=M.word(L)
            for (x,s),(y,t) in combinations(out,2):
                if t>s:assert not C[t-s-1][x,y]
            a,b=L[0][1],L[-1][1]
            assert all(a<=s<=b for x,s in out)
            delta=Counter(L)
            delta.subtract(out)
            for t in reversed(range(a+2,b+1)):
                for x in M.vertices:
                    k=delta[x,t]
                    if not k:continue
                    assert k>=0
                    delta[x,t]-=k;delta[x,t-2]-=k
                    for y in M.adj[x]:delta[y,t-1]+=k
            assert not any(delta.values())
            count+=1
    print('PASS',f,count,'four-letter multisets including repeats, compatibility and mesh class')
if __name__=='__main__':
    read_tails()
    for f in 'GF':multi(f)
