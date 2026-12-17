from functools import lru_cache
from collections import defaultdict,Counter
from itertools import product
def diagram(name):
    g,n=name[0],int(name[1:])
    nodes=list(range(1,n+1));d={j:1 for j in nodes}
    edges=[(j,j+1) for j in nodes[:-1]]
    if g in 'DE':edges[-1]=(n-2 if g=='D' else 3,n)
    if g in 'BCFG':
        for i in nodes:
            if {'B':i<n,'C':i==n,'F':i<3,'G':i==2}[g]:d[i]=3 if g=='G' else 2
    adj={j:[] for j in nodes}
    for i,j in edges:adj[i].append(j);adj[j].append(i)
    return d,adj
def boxes(d,adj,j,l,r):
    # Exchange between [l,r-2d] and [l+2d,r].
    tmp=defaultdict(list)
    for k in adj[j]:
        u=max(1,d[j]//d[k])
        for z in range(l+d[j],r,2*d[j]):
            for t in range(z+1-u,z+u,2):
                tmp[k,t%(2*d[k])].append(t)
    out=[]
    for (k,_),terms in tmp.items():
        terms=sorted(terms)
        assert terms==list(range(min(terms),max(terms)+1,2*d[k]))
        out.append((k,min(terms),max(terms)))
    return tuple(sorted(out))
def solve(d,adj,S,lower=1):
    m=Counter((j,z) for j,a,b in S for z in range(a,b+1,2*d[j]))
    @lru_cache(None)
    def D(j,a,b):
        if a>b:return 0
        l=a-2*d[j]
        assert a>=lower
        if l<lower:return 0
        side=sum(D(*box) for box in boxes(d,adj,j,l,b))
        u=max(D(j,l,b)+D(j,a,b-2*d[j]),side+m[j,l]-m[j,b])-D(j,l,b-2*d[j])
        assert u>=0,(S,j,a,b,u)
        return u
    return D
def test_node(name,i):
    d,adj=diagram(name);z=2*d[i]
    S=boxes(d,adj,i,0,z);Q=boxes(d,adj,i,z,2*z)
    D=solve(d,adj,S)
    vals=[D(*p)for p in Q]
    return S,Q,vals
