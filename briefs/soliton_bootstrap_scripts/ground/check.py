"""Independent checks from ordinary graph walks, cluster data and matrix logs."""
from collections import Counter, defaultdict
import csv, re, ast
from pathlib import Path
from itertools import combinations, product
from rule import Model,decompose

here=Path(__file__).resolve().parent

def graph(adj,h):
    C=[Counter(),Counter({(v,v):1 for v in adj})]
    for t in range(2,h+1):
        row=Counter({(v,u):sum(C[-1][x,u] for x in adj[v])-C[-2][v,u]
                      for v in adj for u in adj})
        assert min(row.values())>=0
        C.append(+row)
    assert not C[h]
    return C

def verify(adj,C,v,u,d,word):
    h=len(C)-1
    m=C[d-1][v,u]
    n=C[d+1][v,u] if d<h else 0
    if d==h:
        assert m==1 and not word
        return
    assert len(word)==(2+n-m if m else 2)
    if m:assert all(0<p<d for x,p in word)
    else:assert Counter(word)==Counter([(v,0),(u,d)])
    for (x,p),(y,q) in combinations(word,2):
        if q!=p:assert not C[abs(q-p)-1][x,y]
    # Reduce the class difference by the interior relations. No inverse solve.
    diff=Counter([(v,0),(u,d)])
    diff.subtract(word)
    for p in reversed(range(2,d+1)):
        for x in adj:
            k=diff[x,p]
            if not k:continue
            assert k>0
            diff[x,p]-=k
            diff[x,p-2]-=k
            for y in adj[x]:diff[y,p-1]+=k
    assert not any(diff.values())

def compared(M):
    C=graph(M.adj,M.h)
    total=0
    for v,u in product(M.vertices,repeat=2):
        i,j=v[0],u[0]
        for d in range((i-j)%2,M.h+1,2):
            m=C[d-1][v,u] if d else 0
            n=C[d+1][v,u] if d<M.h else 0
            assert (m,n)==M.tails(v,u,d),(v,u,d,m,n)
            if not (m or n) or d==0:continue
            labels=M.reflect(v,u,d)
            verify(M.adj,C,v,u,d,[((x.node,x.sheet),x.slot) for x in labels])
            total+=1
    # Check every integer-translate class, even zero tails. Recover the
    # tails only from actual low and high intercepts inside the strip (w>2).
    step=2*M.e
    for i,j,d in product(M.nodes,M.nodes,range(M.h+1)):
        P=M.raw(i,j,d)
        assert P==M.raw(j,i,d)
        assert P==Counter({M.K-k:z for k,z in M.raw(i,j,M.h+2-d).items()})
        assert all(0<=k<=M.K and (d-i+j)%2==0 for k in P)
        for l in range(step):
            a,b=M.ends(i,j,d,l)
            if not (a or b):continue
            v,u=M.endpoints(i,j,d,l)
            assert (len(a),len(b))==M.tails(v,u,d)
            if d:
                assert M.order(i,j,d,l-step)==len(a)
            if d<M.h:
                assert M.order(i,j,d,M.K+1+(l-M.K-1)%step)==len(b)
            for t in range(l-step,M.K+step+1,step):
                p=M.order(i,j,d,t)
                assert p==M.order(j,i,M.h-d,M.K-t)
                if not p:continue
                w=M.affine(i,j,d,t)
                rev=M.affine(j,i,d,t)
                assert sorted(w)==sorted((s,d-x,(t-y)%(2*M.orbits[M.names.index(s)]))
                                          for s,x,y in rev),(i,j,d,t,w,rev)
    # Sharp maximum, including order losses on ladders with separated ends.
    stats=Counter()
    for i,j,d,l in M.classes():
        m,n=map(len,M.ends(i,j,d,l))
        peak=max(x for _,_,x in M.family(i,j,d,l))
        loss=int((M.f=='B' and m==n==2) or (M.f=='F' and
                 (i,j,d,l) in [(1,1,4,0),(1,1,8,2),(2,2,6,0)]))
        assert peak==m+n-loss,(M.f,M.n,i,j,d,l,m,n,peak)
        stats[peak]+=1
    assert max(stats)==dict(G=3,F=5,C=2,B=2 if M.n==2 else 3)[M.f]
    print('PASS',M.f,M.n,'cover pairs',total,'unordered ladders by peak',dict(sorted(stats.items())))
    M.reflect.cache_clear()

def ade(name):
    family=name[0]
    n=int(name[1:])
    h={'A':n+1,'D':2*n-2,'E':{6:12,7:18,8:30}.get(n)}[family]
    vertices=range(1,n+1)
    adj={v:[] for v in vertices}
    col={1:0}
    for v in range(2,n+1):
        k= v-1 if v<n or family=='A' else (n-2 if family=='D' else 3)
        adj[k].append(v);adj[v].append(k)
        col[v]=1-col[k]
    C=graph(adj,h)
    # All predictions are made before opening the archived cluster table.
    want={}
    for v,u,d in product(vertices,vertices,range(2,h+1)):
        m=C[d-1][v,u]
        if not m:continue
        def parity(x):return (col[v]-col[x])%2
        word=() if d==h else decompose(adj,{x:C[d+1-parity(x)][x,u] for x in adj},v,d,parity)
        verify(adj,C,v,u,d,word)
        want[v,u,d]=(m,sorted(word))
    with open(here.parent/'cluster'/(name+'.csv')) as f:
        for row in csv.DictReader(f):
            key=tuple(int(row[s]) for s in ('i','j','gap'))
            matches=re.findall(r'(\d+)\[(\d+)\]',row['head'])
            assert want[key]==(int(row['order']),sorted((int(x),int(t)) for x,t in matches)),row
            del want[key]
    assert not want
    print('PASS ordered cluster archive',name,sum(len(i) for i in C[1:h]))

def inventory():
    M=Model('F')
    def pos(a,b):
        # a*sqrt(11)+b > 0, exactly.
        if a>0:return b>=0 or a*a*11>b*b
        if a<0:return b>0 and b*b>11*a*a
        return b>0
    f=here.parent/'divisors'/'sqrt11-poles.csv'
    data={}
    with f.open() as stream:
        for row in csv.DictReader(stream):
            for k in ('t_quarters','cross_quarters'):
                a,l=ast.literal_eval(row[k])
                assert a%2==0
                data[row['ij'],a//2,l]=int(row['order'])
    # K+2*h*sqrt(11)<86, all open-strip translates lie in this range.
    pred={}
    for pair in ['11','12','13','14','22','23','24','33','34','44']:
        i,j=[M.names.index(' U V Z Y'.split()[int(x)-1]) for x in pair]
        for d,l in product(range(13),range(-86,87)):
            if not pos(2*d,l) or not pos(24-2*d,6-l):continue
            p=M.order(i,j,d,l)
            if p:pred[pair,d,l]=p
    assert data==pred,(list(data.items()-pred.items())[:3],list(pred.items()-data.items())[:3])
    print('PASS F sqrt(11) full open strip',len(pred),'points by order',dict(sorted(Counter(pred.values()).items())))
    ranks=defaultdict(dict)
    with (here.parent/'data'/'f4_ranks.csv').open() as stream:
        for row in csv.DictReader(stream):
            key = row['pair'], int(row['contact'])
            sector = int(row['sector'])
            assert sector not in ranks[key]
            ranks[key][sector] = int(row['dimension'])*int(row['multiplicity'])
    idx=Counter()
    for row in csv.DictReader((here.parent/'data'/'f4_orders.csv').read_text().splitlines()):
        pair=row['pair']
        i,j=map(M.names.index,pair)
        a,l=int(row['a']),int(row['intercept'])
        d=a//2
        sector=ranks[pair,idx[pair]]
        assert set(sector)==set(range(dict(YY=14,UZ=16,ZY=19,ZZ=29)[pair]))
        assert sum(sector.values())==M.rank(M.affine(i,j,d,l))
        assert [M.order(i,j,d,l-r*M.period(i,j)) for r in range(6)]==[int(row['order_'+str(k)]) for k in range(6)]
        idx[pair]+=1
    assert sum(idx.values())==10 and sum(map(len,ranks.values()))==217
    print('PASS F 10 archived ranks from 217 sectors and 60 formal orders')
if __name__=='__main__':
    for f in 'GF':compared(Model(f))
    for f in 'BC':
        for n in range(2,13):compared(Model(f,n))
    for name in 'A4 D4 D5 D8 E6 E7 E8'.split():ade(name)
    inventory()
