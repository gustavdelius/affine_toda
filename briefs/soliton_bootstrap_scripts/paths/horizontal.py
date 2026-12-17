"""Attempt by maximal path length among the nonloop arrows."""
from algebra import *
def length(p):return sum(i!=j for i,j in zip(p,p[1:]))
def parts(V):
 t=defaultdict(list)
 for p in V:t[length(p)].append(p)
 return t
def ranktest(name,verbose=False):
 m=Mesh(name);D=m.actual();cnt=Counter()
 for key,V in m.pairs():
    T=parts(V)
    z=max(T)
    W=T[z]
    y=m.test(*key,m.generic(W));expected=D.get(key,(0,None))[1]
    t=fmt(y)==expected
    if not expected:
        cnt['fake','possible' if y!=None and min(y.values(),default=1)>0 else 'no']+=1
    else:
        cnt['real',t]+=1
    if verbose and expected and not t:
        print(key,'expected',expected,'by length',[(g,len(A),fmt(m.test(*key,m.generic(A))))for g,A in T.items()])
 print(name,cnt)
if __name__=='__main__':
 for name in ['B3','C4','F4','G2','C7','B6']:ranktest(name,True)
