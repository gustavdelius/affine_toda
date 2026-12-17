from connection import *
def twist(m,p):
 return m.z**(sum(1 if i==j else m.deg(i,j) if i<j else 0 for i,j in zip(p,p[1:]))%max(m.d))
def solve2(m,X,Y):
    A=mat(m,Y);B=mat(m,X);rows={}
    for l,(i,t)in enumerate(X):
     for b,(j,s)in enumerate(Y):
        for p in m.B.get((j,i,m.h+t-s),[]):
            row={(b,l,v):r for v,r in qder(m,p,m.z).items()}
            for a in range(len(Y)):
                if (a,b)in A:row.update({(a,l,v):r for v,r in prod(m,A[a,b],{p:1}).items()})
            for k in range(len(X)):
                if (l,k)in B:row.update({(b,k,v):r for v,r in prod(m,{p:-twist(m,p)},B[l,k]).items()})
            rows[b,l,p]=scale(Q(1),row)
    K=ker(rows);G={}
    for u in K:G=axpy(G,m.rng.randint(1,1000000),u)
    W=defaultdict(dict)
    for (b,l,p),v in G.items():W[l,b][p]=v
    H,_=m.div(X,Y,m.rankmap(X,Y,W))
    return len(K),H
def sweep2(S,X,Y):
 C=Counter(X);g=S.g(Counter(Y));o=0
 for a,b,sides,same in S.moves:
    v=g.pop(a,0)
    if v>0:o+=v*(C[a[0],b[1]]-C[a[0],a[2]])
    g[b]=-v
    for z in(sides if v>0 else same):g[z]+=v
 return o,S.head(C,Counter(Y))
def test2(name,ct):
 m=Order(name);stats=Counter()
 S=Sweep(name,1,0,m.h+4)
 for _ in range(ct):
    X=[]
    for i,a,b in m.rng.choices(S.prefix,k=m.rng.randint(1,2)):
        X.extend((i,t)for t in range(a,b+1,2*m.d[i]))
    Y=m.rng.choices(S.seq,k=m.rng.randint(1,7))
    o,H=sweep2(S,X,Y);p=rawpole(m,X,Y)
    v,U=solve2(m,X,Y)
    if v!=o or H!=U:
        if stats['wrong']<2:print('counter',name,X,Y,p,o,v,fmt(H),fmt(U))
        stats['wrong']+=1;stats['o']+=o!=v
    stats['cases']+=1;stats['unsat']+=p>o;stats['pos']+=o>0
 print('RESULT',name,stats)
if __name__=='__main__':
 for name in ['C2','G2','C4','B3','F4','B6','C7']:test2(name,300)
