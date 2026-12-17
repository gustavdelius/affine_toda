"""Check root congruence and absence of interactions for quoted outputs.
Do not import the head or degree algorithms. Dynkin drawings as in 34."""
from collections import Counter
from csv import DictReader
import re
for name in ('A4','D4','D5','D8','E6','E7','E8'):
    n=int(name[1:])
    h={'A':n+1,'D':2*n-2,'E':{6:12,7:18,8:30}.get(n)}[name[0]]
    edges=[(i,i+1)for i in range(1,n)]
    if name[0]=='D':edges[-1]=n-2,n
    if name[0]=='E':edges[-1]=3,n
    nodes=range(1,n+1)
    adj={i:[] for i in nodes}
    for i,j in edges:adj[i].append(j);adj[j].append(i)
    f=Counter({(i,i,2):1 for i in nodes})
    for t in range(3,h+1):
        for i in nodes:
            for j in nodes:
                f[i,j,t]=sum(f[i,k,t-1] for k in adj[j])-f[i,j,t-2]
    counts=Counter()
    for row in DictReader(open('../cluster/'+name+'.csv')):
        i,j,d,p=[int(row[k]) for k in ('i','j','gap','order')]
        assert f[i,j,d]==p>0 and d<=h
        X=[tuple(map(int,v)) for v in re.findall(r'(\d+)\[(\d+)\]',row['head'])]
        assert all(0<=r<=d for l,r in X)
        if any(f[a,b,t-s] for a,s in X for b,t in X):
            counts['resonant']+=1
            continue
        u=Counter([(i,0),(j,d)])
        u.subtract(X)
        c=Counter()
        for s in range(1,d):
            for k in nodes:
                a=u[k,s-1]
                c[k,s]=a
                u[k,s-1]-=a
                u[k,s+1]-=a
                for l in adj[k]:u[l,s]+=a
        assert not any(u.values()),(name,row,u)
        for k in nodes:
            for r in range(d+1):
                assert f[k,j,d-r]-sum(f[k,l,t-r] for l,t in X)==c[k,r+1],(name,row,k,r)
        counts[p]+=1
        if (name,i,j,d) in (('D4',2,2,2),('D4',2,2,4),('E6',6,6,6),('E6',3,3,6)):
            print('PASS',name,i,j,d,X,'root certificate',+c)
    print('PASS',name,dict(counts))
