"""Full deformation of the skew derivative by generic degree -2 matrices."""
from contraction import *
def mat(m,Y):
    return {(a,b):m.generic(m.B.get((i,j,t-s-2),[]))for a,(i,s) in enumerate(Y)for b,(j,t) in enumerate(Y)if t>=s+2}
def conn(m,x,Y):
    i,t=x
    A=mat(m,Y);rows=[]
    for b,(j,s)in enumerate(Y):
        for p in m.B.get((j,i,m.h+t-s),[]):
            row={(b,v):r for v,r in qder(m,p,m.z).items()}
            for a in range(len(Y)):
                if (a,b)in A:
                    row.update({(a,v):r for v,r in prod(m,A[a,b],{p:1}).items()})
            rows.append(row)
    return len(rows)-rank(rows)
def test(name,ct):
 m=Order(name);stats=Counter()
 D={k:v for k,v in m.K.items() if v};trip=[]
 for (i,j,d),V in D.items():
    for (k,l,e) in D:
        if l==j:trip.append(((i,0),(j,d),(k,d-e)))
 for _ in range(ct):
    x,y,z=m.rng.choice(trip);Y=[y,z]
    seq=[(j,t)for t in range(-3,m.h+3)for j in m.I if (m.parity[j]-m.parity[x[0]]-t)%2==0]
    Y+=m.rng.choices(seq,k=m.rng.randint(1,9))
    o=order(m,x,Y);p=rawpole(m,[x],Y);v=conn(m,x,Y)
    if o!=v:
        if stats['wrong']<3:print('counter',name,x,Y,p,o,v,conn(m,x,Y))
        stats['wrong']+=1
    stats['trials']+=1;stats['unsat']+=p>o;stats['pos']+=o>0
 print('RESULT',name,stats)
if __name__=='__main__':
 for name in ['C2','G2','F4','C4','B3','B6','C7']:test(name,1000)
