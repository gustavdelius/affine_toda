import sys
from pathlib import Path
here=Path(__file__).resolve().parent
for dirname in ('ground','cluster','characters'):
    sys.path.insert(0,str(here.parent/dirname))
from collections import Counter
from itertools import product,combinations,combinations_with_replacement
from functools import cache
from check import graph
from rule import Model
from wave import Window
def label(L):
 return ''.join(str(i)+'['+str(p)+']' for i,p in sorted(L,key=lambda a:a[1])) or '-'
class Fold(Model):
 def __init__(self,f,N=4):
    super().__init__(f,N)
    self.C=graph(self.adj,self.h)
    self.lab={'G':(1,3,4,2),'F':(1,5,2,4,3,6),'B':(N,N+1,*range(N-1,0,-1)),'C':tuple([a for j in range(1,N) for a in (j,2*N-j)]+[N])}[f]
    self.name={'G':'D4','F':'E6','B':'D'+str(N+1),'C':'A'+str(2*N-1)}[f]
    self.v=dict(zip(self.lab,self.vertices))
    self.inv={v:k for k,v in self.v.items()}
    self.dual={i:next(j for j in self.lab if self.C[self.h-1][self.v[i],self.v[j]]) for i in self.lab}
 def par(self,i):
    return self.v[i][0]%2
 def F(self,x,y):
    i,p=x;j,q=y
    return self.C[q-p-1][self.v[i],self.v[j]] if 2<=q-p<=self.h else 0
 def H(self,x,y):
    i,p=x;j,q=y
    return self.C[q-p+1][self.v[i],self.v[j]] if 0<=q-p<=self.h-2 else 0
 def reduce(self,L):
    if not L:return ()
    return tuple((self.inv[x],p) for x,p in self.word([(self.v[i],p) for i,p in L]))
 @cache
 def pair(self,x,y):
    if not self.F(x,y):return (x,y)
    if y[1]-x[1]==self.h:return ()
    return self.reduce((x,y))
 @cache
 def sweep(self,i):
    from sweep import Sweep
    return Sweep(self.name,i,0,self.h-1)
 def actual(self,x,L):
    S=self.sweep(x[0])
    g=S.g(Counter(L));o=0
    for a,b,sides,same in S.moves:
        r=g.pop(a,0)
        if r>0 and (b[0],b[1])==x:o+=r
        g[b]=-r
        for t in (sides if r>0 else same):g[t]+=r
    g[x[0],0,0]+=1
    return o,tuple(S.word(S.run(g,True)).elements())
 def triples(self):
    for i in self.lab:
        x=i,0
        labels=[(j,t) for t in range(self.h) for j in self.lab if (self.par(i)+self.par(j)+t)%2==0]
        for b,c in combinations(labels,2):
            if self.F(b,c) and self.F(x,c): yield x,b,c
 def comp(self,b,c):return self.pair(c,(self.dual[b[0]],b[1]+2+self.h))
 @cache
 def window(self,i):
    return Window({j:[self.inv[v] for v in self.adj[self.v[j]]] for j in self.lab},
                  {j:(self.par(j)+self.par(i))%2 for j in self.lab},self.h)
