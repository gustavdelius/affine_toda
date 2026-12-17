"""Check both specializations at every node against root monomials.
For twisted types also compare the full oriented sheet data to the ADE cover."""
from cartan import *

def origins(q,fold):
    E=q.e if fold else 1
    nodes=list(q.I)[::1 if q.V==1 else -1]
    sig={q.V:0}
    for i,j in zip(nodes,nodes[1:]):
        f=lambda k:q.d[k] if fold else 1
        sig[j]=(sig[i]+E//f(i))%(2*E//f(j))
    return sig
def centers(q,fold):
    E=q.e if fold else 1
    sig=origins(q,fold)
    for i in q.I:
        m=2*E//q.d[i] if fold else 2
        for j in q.I:
            n=2*E//q.d[j] if fold else 2
            def conv(k,l):
                return (k,l+sig[j]-sig[i]+m//2-k*E) if fold else (k+l,l+sig[j]-sig[i]+1-(k+l))
            def image(sheet):
                dat=Counter()
                for (k,l),b in q.L(i,j).items():
                    t,u=conv(k,l)
                    dat[t,(u+sheet*m)%n]+=b
                return dat
            pred=Counter()
            if i==j:
                d=1 if fold else q.d[i]
                pred[(d,0)]=pred[(-d,0)]=1
            elif abs(i-j)==1:
                if fold:
                    for h in range(n//min(n,m)):pred[0,h*m]=-1
                else:
                    for h,l in q.edge(i,j):pred[l,0]=-1
            assert image(0)==image(1)==pred,(q.name,fold,i,j,sig,image(0),pred)

def cover(q):
    n=q.n
    if q.g=='C':
        return list(zip(range(1,2*n-1),range(2,2*n))),{i:[i,2*n-i] if i<n else [n] for i in q.I}
    if q.g=='B':
        return (list(zip(range(1,n),range(2,n+1)))+[(n-1,n+1)],
                {i:[i] if i<n else [n,n+1] for i in q.I})
    if q.g=='G':return [(1,2),(2,3),(2,4)],{1:[1,3,4],2:[2]}
    return [(1,2),(2,3),(3,4),(4,5),(3,6)],{1:[6],2:[3],3:[2,4],4:[1,5]}
def mesh(q):
    edges,orb=cover(q)
    sig=origins(q,True)
    nodes=sum(orb.values(),[])
    adj={k:[] for k in nodes}
    for x,y in edges:
        adj[x].append(y);adj[y].append(x)
    H=q.T[0]
    volume=0
    for i in q.I:
        prev=Counter(); cur=Counter([orb[i][0]]); expect=Counter()
        for k in range(2,H+1):
            for j in q.I:
                for m,u in enumerate(orb[j] if len(orb[i])>1 else orb[j][:1]):
                    if cur[u]:expect[j,k,m]=cur[u]
            prev,cur=cur,Counter({u:sum(cur[v] for v in adj[u])-prev[u] for u in nodes})
        assert not any(cur.values())
        actual=Counter()
        for j in q.I:
            r=min(len(orb[i]),len(orb[j]))
            for k,l in q.Wpair(i,j).elements():
                v=l+sig[j]-sig[i]-q.e*k
                assert v%2==0,(q.name,i,j,k,l)
                actual[j,k,(v//2)%r]+=1
        assert actual==expect,(q.name,i,actual-expect,expect-actual)
        volume+=actual.total()
    print('PASS',q.name,'U and W centers, W projected ADE data incl. sheet, total',volume)
def compare():
    p=Path(__file__).resolve()
    from exact import get
    from lift import reduced
    q=Diagram('F4');idx=[0,1,3,4,2]
    for i,j in product(q.I,repeat=2):
        assert sorted((2*k,l) for k,l in q.sol(i,j).elements())==sorted(get(idx[i],idx[j]))
        assert sorted(Ured(q,i,j).elements())==reduced(i,j)[0]
    q=Diagram('G2')
    spec={(1,1):[(6,0),(12,2),(12,4),(18,6)],(1,2):[(9,4),(15,6)],(2,2):[(6,4),(12,4),(12,6),(18,6)]}
    for i,j in product(q.I,repeat=2):
        assert sorted((3*k,l) for k,l in q.Wpair(i,j).elements())==spec[min(i,j),max(i,j)]
    print('PASS F4 U and W + G2 W, all previously obtained exceptional endpoints with integer lifts')
if __name__=='__main__':
    for name in names():
        q=Diagram(name)
        centers(q,False);centers(q,True)
        mesh(q)
    compare()
