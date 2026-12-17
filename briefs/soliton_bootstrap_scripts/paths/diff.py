"""q-derivative on truncated preprojective path algebra."""
from horizontal import *
def qder(m,p,q):
    b=0;R=Counter()
    for k,(i,j)in enumerate(zip(p,p[1:])):
        if i==j:
            for v,l in m.nf(p[:k+1]+p[k+2:]).items():R[v]+=l*q**b
            b=(b+1)%max(m.d)
        elif i<j:b=(b+m.deg(i,j))%max(m.d)
    return {p:t for p,t in R.items() if t}
def lin(m,v,q):
    R=Counter()
    for p,t in v.items():
        for u,b in qder(m,p,q).items():R[u]+=t*b
    return {p:t for p,t in R.items()if t}
def scale(t,v):return {a:t*b for a,b in v.items()}
def axpy(v,t,w):
    D=Counter(v);D.update(scale(t,w))
    return {u:b for u,b in D.items()if b}
def ker(rows):
    piv={};K=[]
    for p,B in rows.items():
        v={p:1}
        while B:
            a=max(B)
            if a not in piv:
                piv[a]=(B,v)
                break
            R,U=piv[a]
            c=-B[a]/R[a]
            B=axpy(B,c,R);v=axpy(v,c,U)
        if not B:K.append(v)
    return K
def active(m,V,q):
    return ker({p:scale(Q(1),qder(m,p,q))for p in V})
def dercheck(m,q):
 for a,L in m.rel.items():
    for r in L:assert not lin(m,r,q)
 for key,V in m.pairs():
    for p in V:
        s={p:1}
        for _ in range(max(m.d)):s=lin(m,s,q)
        assert not s
def test(name,q=Q(-1),verbose=True):
 m=Mesh(name);D=m.actual();dercheck(m,q);cnt=Counter()
 for key,V in m.pairs():
    T=active(m,V,q)
    W={}
    for u in T:W=axpy(W,m.rng.randrange(1,100000),u)
    y=m.test(*key,W) if W else None
    o,target=D.get(key,(0,None))
    a=(len(T)==o);b=(fmt(y)==target if T else target==None)
    cnt[a,b]+=1
    if verbose and (not a or not b):
        print(key,'expected',o,target,'observed',len(T),fmt(y),T)
 print(name,cnt)
if __name__=='__main__':
 for name in ['B3','C4','F4','B6','C7']:test(name)
