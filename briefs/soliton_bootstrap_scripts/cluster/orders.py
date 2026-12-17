import sys
sys.path[:0]=['../angular']
from verify import Probe, Classical, Data
from mixed import add,mul,sub,zero,half,string
from collections import Counter

from tropical import *
def den(name):
    g=name[0]
    t=Data(name,False) if g in "BCFG" else Classical(name)
    d,adj=diagram(name)
    base=Probe(t)
    return {(i,j):Counter(y[0]//4 for y,m in a.items() for _ in range(m)) for (i,j),a in base.D.items()},t.T[0]//4
def check(name,hmax=5):
    d,adj=diagram(name)
    D,H=den(name)
    c=Counter()
    for i in d:
        for m in range(1,hmax+1):
            R=solve(d,adj,[(i,0,(m-1)*2*d[i])],0)
            for j,n in product(d,range(1,hmax+1)):
                if d[i]!=d[j] and (m,n)!=(1,1):continue
                if not D[i,j]:continue
                for l in range(min(D[i,j])%2,H+2+2*m*d[i],2):
                    b=l+2*(n-1)*d[j]
                    r=R(j,l,b)
                    x=l+(n-1)*d[j]-(m-1)*d[i]
                    pred=sum(D[i,j][x-d[j]*(abs(m-n)+2*k)]for k in range(min(m,n)))
                    if m==n==1 and r!=pred:print('fundamental mismatch',name,i,j,x,r,pred);return
                    if r!=pred:
                        if c['failure']==0:print('Counterexample to naive extension',name,i,j,m,n,x,r,pred)
                        c['failure']+=1
                    c['test']+=1;c['positive']+=r>0
    if name[0] in 'ADEB':assert not c['failure']
    print('PASS fundamental check and equal-spacing scan',name,c,flush=True)
if __name__=='__main__':
  for name in ('A1','A2','A5','D4','D5','E6','E7','E8','B2','B3','B4','C3','C4','F4','G2'):
    check(name)
