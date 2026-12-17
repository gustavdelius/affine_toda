"""Full elementary wall graph in the B,C,F sample. Test all shifts, both orders."""
from collections import Counter,defaultdict
from itertools import product
from check import Model,times
def wall(M,p):
    L=list(M.objects(p))
    x=M.bound(p)
    period=2*(M.r*x+M.b)
    z={e:u*x+v for e in L for u,v in [M.angle(e)]}
    rows={(d,j,i,m):times(v,Counter(range(0,m*M.step[i],M.step[i])))
          for (d,j,i),v in M.V.items() for m in range(1,p+2)}
    edges=set()
    for G,F in product(L,repeat=2):
        h,rem=divmod(z[F]-z[G],period)
        if rem:continue
        l,j,n,c=G
        k,i,m,a=F
        q=int(k<l)
        W=rows[(k-l)%M.r,j,i,m]
        t=c-a+q*M.b
        N=n*M.step[j]
        dom,rel=W[t],W[t+N]
        if dom and t+N>=m*M.step[i]:
            assert h+1!=q and (h!=q or G==F),(G,F,'kernel')
        if rel:
            assert h!=q+1
            if h==q:
                if (l,j)==(k,i) and dom:continue
                assert dom==0 and rel==1,(G,F,'rank')
                edges.add((G,F,h))
    assert edges==set(M.profile(p)[1][x])
    adj=defaultdict(set)
    out=Counter()
    for g,f,h in edges:
        adj[g].add(f);adj[f].add(g);out[g]+=1
        assert M.angle(g)[0]-M.angle(f)[0]+2*M.r*h==1
    seen=set();sizes=Counter()
    for v in adj:
        if v in seen:continue
        group={v};todo=[v]
        while todo:
            a=todo.pop()
            assert out[a] in (0,len(adj[a]))
            for b in adj[a]-group:
                group.add(b);todo.append(b)
        seen.update(group)
        assert max(len(adj[a]) for a in group)<=2
        assert sum(len(adj[a]) for a in group)==2*len(group)-2
        sizes[len(group)]+=1
    if M.kind=='B': assert sizes==Counter({2:4*(p//2)})
    if M.kind=='F':
        assert sizes==(Counter({2:3*(p-1),3:2*(p-1)}) if p%2 else Counter({2:p}))
    if M.kind=='C' and M.n==3 and p%2:assert sizes==Counter({2:p-1,3:3*(p-1)})
    print('PASS',M.kind+str(M.n),'p',p,'x',x,'edges',len(edges),'components A_n',dict(sizes))
if __name__=='__main__':
    for kind,n,P in [('B',2,10),('B',3,8),('B',4,7),('C',3,8),('C',4,7),('F',4,10)]:
        M=Model(kind,n)
        for p in range(3,P+1):
            if M.bound(p)>4:wall(M,p)
