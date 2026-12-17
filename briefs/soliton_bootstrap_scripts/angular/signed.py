"""Independent Euler + ADE Ext versus direct Gamma and denominator count on W.
slope in units of a, shifts in units of c. Test positive and negative windings.
"""
from helix import Test,nxt,Counter,product
def check(name):
    M=Test(name,True)
    e=M.e
    nd=list(M.I)[::1 if M.V==1 else -1]
    n=len(nd)
    d=[8*e//M.step[i][1] for i in nd]
    h,b=[t//4 for t in M.T]
    # finite Dynkin cover with the actual number of sheet vertices
    J=[(i,t) for i in range(n)for t in range(e//d[i])]
    def bar(v,m):
        i,t=v
        return i,(t+m*b//2)%(e//d[i])
    def neighbors(v):
        i,t=v
        return [(j,s)for j,s in J if abs(i-j)==1 and (d[i]!=d[j]or t==s)]
    f=Counter()
    for v in J:
        f[v,v,2]=1
        for g in range(3,h+2):
            for u in J:f[v,u,g]=sum(f[v,j,g-1]for j in neighbors(u))-f[v,u,g-2]
        assert all(f[v,u,h+1]==0 and f[v,u,h]==(u==bar(v,1))for u in J)
    # expand the graded Hom pairing and recurrence from projectives
    C=[[Counter(range(d[j]))if i<=j else Counter() for j in range(n)] for i in range(n)]
    data=[C]
    for _ in range(h-1):data.append(nxt(data[-1],d))
    def plus(i,j,k,l):
        q,r=divmod(k,h)
        return sum(v for p,v in data[r][i][j].items() if l>=p+q*b and (l-p-q*b)%e==0)
    def pos(v,u,g):
        return sum((-1)**l*f[bar(v,l-1),u,g-(l-1)*h] for l in range(1,7))
    tot=deep=0
    for i,j in product(range(n),repeat=2):
        edges=[(a//4,c//4) for a,c in M.E[nd[i],nd[j]]]
        s0=sum(1-a for a in d[:i])-sum(1-a for a in d[:j])
        # Exact signed Gamma factors, evaluated only on a bounded slope set
        gam=Counter()
        for p,q in edges:
            gam[p,q+2*e]+=1
            for m in range(1,7):
                gam[m*h-p,m*b-q]+=(-1)**m
                gam[m*h+p,m*b+q+2*e]+=(-1)**m
        bys={}
        for (p,q),t in gam.items():bys.setdefault(p,[]).append((q,t))
        def zero(a,c):
            return sum(t for p,t in bys.get(a,[])if c>=p and (c-p)%(2*e)==0)
        den=Counter((p,q%(2*e))for p,q in edges)
        for k in range(-2*h,2*h+1):
            g=j-i+2*k
            for l in range(-2*b-2,2*b+3):
                v=i,l%(e//d[i]);u=j,0
                c=s0+2*l
                direct=zero(-g,-c)-zero(g,c)
                o=den[g,c%(2*e)]
                assert o==f[v,u,g],(name,v,u,k,l,g,c,o,f[v,u,g])
                pred=plus(i,j,k,l)-plus(j,i,-k,-l)-pos(u,v,-g)+pos(v,u,g)
                assert direct==pred,(name,i,j,k,l,g,c,direct,pred)
                tot+=1;deep+=int(abs(g)>h and direct!=0)
    print('PASS',name,'pairs',tot,'nonzero scalar beyond h',deep)
if __name__=='__main__':
    for name in ['G2','F4','B2','B3','B4','B5','C2','C3','C4','C5']:
        check(name)
