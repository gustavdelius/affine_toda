"""Two independent finite path reductions, with no use of inverse Cartan matrices.

Each mesh preserves the number of non-loop edges. Within an equal-length run
all loops slide to the left, and too many loops vanish. At each fixed number
of edges we insert each possible mesh between all normalized paths.
"""
from functools import cache
from fractions import Fraction
from itertools import product
from collections import defaultdict, Counter

def normalize(path,d):
    reduced=[path[0]]
    start=0
    power=0
    for i,j in zip(path,path[1:]):
        if i==j:
            power+=1
            if power>=d[i]: return None
            reduced.insert(start,reduced[start])
        else:
            if d[i]!=d[j]:
                start=len(reduced)
                power=0
            reduced.append(j)
    return tuple(reduced)

def presentation(d0,cfm):
    e=max(d0)
    d=tuple(e//i if cfm else i for i in d0)
    I=range(len(d))
    def deg(i,j):
        if cfm: return 2*d0[i] if i==j else -max(d0[i],d0[j])
        return 2 if i==j else min(d0[i],d0[j])
    def weight(w):return sum(deg(i,j) for i,j in zip(w,w[1:]))
    @cache
    def paths(i,k):
        if k==0:return [(i,)*l for l in range(1,d[i]+1)]
        R=[]
        for j in I:
            if abs(i-j)!=1:continue
            for suffix in paths(j,k-1):
                if d[i]==d[j] and len(suffix)>=2 and suffix[0]==suffix[1]:continue
                for l in range(1,d[i]+1):
                    R.append((i,)*l+suffix)
        return R
    def meshes(i):
        for j in I:
            if abs(i-j)!=1:continue
            m=max(1,d[i]//d[j])
            for a in range(m):
                # All-plus meshes are equivalent by arrow rescalings on the tree.
                yield (i,)*(a+1)+(j,)+(i,)*(m-a)
    def rows(k):
        for i,h in product(I,range(k-1)):
            for left in paths(i,h):
                a=left[-1]
                for right in paths(a,k-2-h):
                    R=Counter()
                    for mesh in meshes(a):
                        w=normalize(left[:-1]+mesh+right[1:],d)
                        if w:R[w]+=1
                    if R:yield R
    def eliminate(v,pivots):
        while v:
            w=max(v)
            if w not in pivots:break
            c=v[w]
            for j,x in pivots[w].items():
                y=v.get(j,0)-c*x
                if y:v[j]=y
                elif j in v:del v[j]
    H=Counter()
    for k in range(42):
        pivots={}
        for v in rows(k):
            w0=next(iter(v))
            assert all((w[0],w[-1],weight(w))==(w0[0],w0[-1],weight(w0)) for w in v)
            eliminate(v,pivots)
            if v:
                w=max(v)
                pivots[w]={t:Fraction(c)/v[w] for t,c in v.items()}
        live=[]
        for i in I:
            for w in paths(i,k):
                if w not in pivots:
                    H[k,i,w[-1],weight(w)]+=1
                    live.append(w)
        if not live:
            return H,k
    raise ValueError('path bound')
def test(name,d):
    e=max(d)
    P,h=presentation(d,False)
    Q,h2=presentation(d,True)
    LP=Counter()
    RQ=Counter()
    for (k,i,j,g),b in P.items():
        for n in range(e):LP[k,i,j,g-2*n]+=b
    for (k,i,j,g),b in Q.items():
        for a,c in product(range(d[i]),range(d[j])):
            RQ[k,i,j,-g+d[j]-d[i]+2*a-2*c]+=b
    assert LP==RQ and h==h2,(name,LP-RQ,RQ-LP)
    print('PASS',name,'zero from nonloop length',h,'dims Pi,CFM(1)',sum(P.values()),sum(Q.values()),'bidegree entries',len(LP),flush=True)
if __name__=='__main__':
    for name,d in [('G2',(1,3)),('F4',(2,2,1,1)),('B2',(2,1)),('B3',(2,2,1)),('C3',(1,1,2)),('B4',(2,2,2,1)),('C4',(1,1,1,2)),('A5',(1,1,1,1,1))]:
        test(name,d)
