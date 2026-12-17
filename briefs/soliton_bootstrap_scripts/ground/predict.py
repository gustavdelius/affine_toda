"""Export the full symbolic open-strip rule. One row per constant-order
interval on a progression l = residue mod 2e, intersected with 0<t<T."""
import csv
from itertools import product
from pathlib import Path
from collections import Counter
from rule import Model
here=Path(__file__).resolve().parent

def rows(M):
    step=2*M.e
    for i,j,d,l in product(M.nodes,M.nodes,range(M.h+1),range(step)):
        A,B=M.ends(i,j,d,l)
        if not (A or B):continue
        # An end in A ceases to contribute one step later. B enters at its end.
        cuts=sorted(set([a+step for a in A]+B))
        intervals=[]
        for left,right in zip([None]+cuts,cuts+[None]):
            t=left if left is not None else right-step
            p=M.order(i,j,d,t)
            if not p:continue
            end=None if right is None else right-step
            if intervals and intervals[-1][2]==p and intervals[-1][1]==left-step:
                intervals[-1][1]=end
            else:intervals.append([left,end,p])
        for start,end,p in intervals:
            t=start if start is not None else end if end is not None else l
            out=M.affine(i,j,d,t)
            for k in range(l-3*step,M.K+3*step+1,step):
                if (start is None or start<=k) and (end is None or end>=k):
                    assert p==M.order(i,j,d,k) and out==M.affine(i,j,d,k)
            word=' '.join('%s[%d,%d]'%(a,k,r) for a,k,r in out) or 'unit'
            yield [M.names[i],M.names[j],d,l,step,
                   '-inf' if start is None else start,'+inf' if end is None else end,
                   p,len(A),len(B),word,M.rank(out)]

def trace(M,i,j,d,l):
    v,u=M.endpoints(i,j,d,l)
    r=M.root(v,u,d)
    def name(x):return M.names[x[0]]+str(x[1])
    def vector():return ' '.join(str(r[x]) for x in M.vertices)
    r[v]+=1
    print(name(v),name(u),'d',d,'l',l,'columns',' '.join(map(name,M.vertices)))
    print('    ',vector())
    emits=[]
    for k in range(d+1):
        show=[]
        for x in M.vertices:
            if (x[0]-v[0]-k)%2:continue
            surplus=r[x]-sum(r[y] for y in M.adj[x])
            r[x]=max(0,-surplus)
            if surplus>0:
                show.append(name(x))
                emits.append((*x,k))
        print('  ',k,vector(),' '.join(show))
    assert emits==[(a.node,a.sheet,a.slot) for a in M.reflect(v,u,d)]
    word=M.affine(i,j,d,l)
    print('PASS',word,'rank',M.rank(word),'order',M.order(i,j,d,l))
if __name__=='__main__':
    for f in ('G','F'):
        M=Model(f)
        total=Counter()
        with (here/(f+'.csv')).open('w',newline='') as stream:
            out=csv.writer(stream,lineterminator='\n')
            out.writerow('low high d residue step first_l last_l order m n image rank'.split())
            for row in rows(M):
                total[row[7]]+=1
                out.writerow(row)
        print('PASS',f,'intervals by order',dict(sorted(total.items())))
        if f=='G':
            for d in [2,4]:trace(M,1,1,d,2)
            trace(M,0,1,3,2)
        else:
            for d in [4,6,8]:trace(M,2,2,d,4 if d==8 else 2)
            trace(M,1,2,5,2)
