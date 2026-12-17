"""Check each asserted sign and exchange column against full matrix mutation."""
from sweep import Sweep,diagram
import numpy as np
def run(name,i,n):
    d,adj=diagram(name)
    S=Sweep(name,i,0,n)
    elems=list(S.suffix)
    B=np.zeros((len(elems),len(elems)),dtype=int)
    for a,(j,p,_) in enumerate(elems):
        for b,(k,q,_) in enumerate(elems):
            if j==k:shift=2*d[j]
            elif k in adj[j]:shift=-max(d[k],d[j])
            else:continue
            if q-d[k]==p-d[j]+shift:B[b,a]=1;B[a,b]=-1
    for old,new,pos,neg in S.moves:
        k=elems.index(old)
        bp=np.zeros(len(elems),int)
        for t in pos:bp[elems.index(t)]+=1
        for t in neg:bp[elems.index(t)]-=1
        assert np.array_equal(B[:,k],bp),(name,old,[elems[j] for j in range(len(elems)) if bp[j]!=B[j,k]])
        col=B[:,k].copy()
        x,y=np.maximum(col,0),np.maximum(-col,0)
        B+=np.outer(x,y)-np.outer(y,x)
        B[:,k]*=-1;B[k,:]*=-1
        elems[k]=new
    return len(S.moves)
for name in ['A2','A5','B2','B4','C4','D4','D6','E6','E7','E8','F4','G2']:
    print('PASS exchange columns',name,sum(run(name,i,16) for i in diagram(name)[0]))
