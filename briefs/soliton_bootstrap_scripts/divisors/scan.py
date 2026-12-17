"""Angles in eighths. Accurate for irrational w=sqrt(D), D>1 nonsquare."""
import csv
from triangles import *
from math import isqrt
from collections import defaultdict
from functools import lru_cache
unit=t
zero=(0,0)
D=11
def pos(p):
    a,b=p
    if a==0:return b>0
    if b==0 or a*b>0:return a>0
    return (a>0)==(a*a*D>b*b)
def inside(p):
    return pos(p) and pos(sub(unit,p))
def cross(p):return sub(unit,p)
def key(i,j,p):return min(i,j),max(i,j),min(p,cross(p))
def f(p):
    return '(%d,%d)'%p
def start():
    global roots, trees, arms
    roots=defaultdict(list);trees=defaultdict(set);arms=defaultdict(list)
    for (i,j),ls in sorted(L.items()):
        h=min(spacing(i),spacing(j))
        for v in compress(ls,h):
            n=int(v==T)
            while True:
                p=mul(sub(v,(0,n*h)),2)
                if not pos(p):break
                assert inside(p)
                roots[key(i,j,p)].append((v,n))
                n+=1
        for z in list(roots):
            if z[:2]!=(i,j):continue
            P=z[2]
            def independent(x):
                # order counted from gamma factors and periodic R denominator
                return sum((x[0]==2*a and (x[1]-2*b)%8==0 and x[1]<=2*b) +
                           (cross(x)[0]==2*a and (cross(x)[1]-2*b)%8==0 and cross(x)[1]<=2*b)
                           for a,b in ls)
            if P==cross(P): roots[z]*=2
            assert len(roots[z])==independent(P), (z,roots[z],independent(P))
    for (i,j,k),p in angles.items():
        trees[key(i,j,p)].add(k)
        arms[i].append((j,k,cross(p),angles[j,k,i],angles[i,k,j]))
    for i in range(1,5):
        n=1
        while True:
            d=(0,2*spacing(i)*n)
            if not inside(d):break
            trees[key(i,i,d)].add((i,n))
            u=half(add(unit,d))
            arms[i].append((i,(i,n),d,u,u))
            n+=1
    assert all(z in roots for z in trees)
    assert all(len(roots[z])==1 for z in trees if any(isinstance(i,tuple) for i in trees[z]))
def order(i,j,p):return len(roots.get(key(i,j,p),[]))
@lru_cache(None)
def btable(i,n,j):
    exp=Counter()
    for m in range(n):
        shift=(0,(2*m+1-n)*spacing(i))
        for y in bsol(i,j):
            a,b=add(y,shift)
            for sign in [-1,1]:
                A,B=a*sign,b*sign
                while A<0 or A==0 and B<0:
                    A+=96;B+=24
                while A>96 or A==96 and B>=24:
                    A-=96;B-=24
                exp[A,B]+=sign
    return exp
def central(i,j,p):
    if isinstance(j,tuple):i,j=j,i
    if isinstance(i,tuple):return btable(*i,j)[p]
    return order(i,j,p)
def paths(includeB=True,maxlen=10):
    def loop(nodes,edges,phi,lines,centers):
        i=nodes[-1]
        for j,s,d,l,r in arms[i]:
            if isinstance(s,tuple) and not includeB:continue
            p=add(phi,d)
            if not inside(p):continue
            extra=[]
            for u,h0 in lines:
                psi=add(h0,r)
                if not inside(psi):break
                extra.append((u,s,psi,central(u,s,psi)))
            else:
                ns=nodes+[j];es=edges+[s]; cs=centers+extra
                if len(es)>=2 and ns[0]<=j:yield key(ns[0],j,p), (ns,es,p,cs)
                if len(es)<maxlen:
                    yield from loop(ns,es,p,[(u,add(h0,d)) for u,h0 in lines]+[(s,l)],cs)
    for i in range(1,5):
        yield from loop([i],[],zero,[],[])
def good(path):
    ns,es,p,cs=path
    return all(isinstance(s,tuple) or order(a,b,angles[a,b,s])==1 for a,b,s in zip(ns,ns[1:],es))
def expected(path):
    ns,es,p,cs=path
    return len(es)+sum(m for a,b,z,m in cs)
def nice(path):
    ns,es,p,cs=path
    def tag(i):return str(i) if type(i)==int else 'B%d.%d'%i
    return ''.join(map(tag,ns))+'/'+','.join(map(tag,es))+' @'+f(half(p))+' '+' '.join(tag(i)+tag(j)+f(z)+'^'+str(m) for i,j,z,m in cs)
if __name__=='__main__':
    start()
    for z,k in sorted(trees.items()):
        if len(roots[z])>1:print('overlap',z,k,roots[z])
    print('fundamental only')
    for z,path in sorted(paths(False)):
        if not good(path):continue
        print(z[:2],len(roots.get(z,[])),expected(path),nice(path))
    print('breathers')
    print(Counter((len(path[1]),len(roots.get(z,[])),expected(path),good(path)) for z,path in paths() if any(type(s)==tuple for s in path[1])))
    for ij in sorted(L):
        print(ij,Counter(len(v) for z,v in roots.items() if z[:2]==ij))
