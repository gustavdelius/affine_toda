"""Generate normalized triple tables, then add physical orders to selected lifts."""
from diagrams import Fold,Counter,label
from wave import probe_order
from pathlib import Path
import csv
def tables(f):
    M=Fold(f)
    rows=0
    with Path(__file__).with_name(f+'.csv').open('w',newline='') as out:
        log=csv.writer(out,lineterminator='\n')
        log.writerow('x b c naive loss normalized head complement'.split())
        for x,b,c in M.triples():
            w=M.window(x[0])
            r=w.solve([x],[b,c]);U=M.comp(b,c)
            log.writerow([label([x]),label([b]),label([c]),r.bare,r.right,
                          r.order,label(r.output.elements()),label(U)])
            rows+=1
    print('PASS',f,rows,'triples')

def physical(f,i,p,u,q,v,orders):
    M=Fold(f)
    W=M.window(i)
    x=(i,0);Y=[(i,p),(i,q)]
    R=W.solve([x],Y);j=M.v[i][0]
    I=W.intervals(Y)
    pairs=[M.order(j,j,p,u),M.order(j,j,q,v)]
    internal=M.order(j,j,q-p,v-u)
    true=sum(pairs)-R.right
    assert (*pairs,internal,true)==orders
    assert probe_order(I,(i,0,0))==R.order
    print('PASS',f,M.names[j],label([x]),label(Y),'internal',internal,'parent',pairs,
          'bare',R.bare,'normalized',R.order,'physical',true,'image',label(R.output.elements()))
    print('intervals for vertex',i,[(l,r,n) for (k,l,r),n in sorted(I.items()) if k==i])
    print('mesh',label(R.mesh.elements()))
if __name__=='__main__':
    for f in 'GF':tables(f)
    physical('G',2,2,2,4,2,(3,3,2,4))
    physical('F',1,6,4,8,4,(1,1,1,1))
    physical('F',6,6,2,8,4,(2,1,1,2))
