"""Against a fundamental, test the rank of a generic contraction by the
internal incident block. Nonzero primitive paths stand for quotient duals."""
from triples import *
def defect(m,x,Y):
 i,t=x
 F={(a,l):u for a,(j,z) in enumerate(Y)
       for l,u in enumerate(m.K.get((i,j,z-t),()))}
 G={(b,l):v for b,(k,z) in enumerate(Y)
       for l,v in enumerate(m.K.get((k,i,m.h-z+t),()))}
 weights={}
 rows=[]
 for (a,l),p in F.items():
    r={}
    for (b,k),q in G.items():
        val=0
        for w,c in prod(m,p,q).items():
            if (a,b,w)not in weights:weights[a,b,w]=m.rng.randrange(1,20000000)
            val+=weights[a,b,w]*c
        if val:r[b,k]=val
    rows.append(r)
 return rank(rows)
def trials(m,count):
 C=Counter();D={k:v for k,v in m.K.items()if v};trip=[]
 for (i,j,d),V in D.items():
    for (k,l,e) in D:
        if l==j:trip.append(((i,0),(j,d),(k,d-e)))
 for n in range(len(trip)+count):
    if n<len(trip):x,y,z=trip[n];Y=[y,z]
    else:
        x,y,z=m.rng.choice(trip);Y=[y,z]
        seq=[(j,t)for t in range(m.h+1)for j in m.I if (m.parity[j]-m.parity[x[0]]-t)%2==0]
        Y+=m.rng.choices(seq,k=m.rng.randint(1,8))
    p=rawpole(m,[x],Y)
    o=order(m,x,Y)
    r=defect(m,x,Y)
    wrong=('wrong3'if n<len(trip)else'wrongN')
    if r!=p-o:
        if C[wrong]<2:print('counter',m.name,x,Y,p,o,r,defect(m,x,Y))
        C[wrong]+=1
    C['triple'if n<len(trip)else'sample']+=1
    C['overlap']+=p-o>1
 print('RESULT',m.name,C)
 m.seed.cache_clear()
if __name__=='__main__':
 for name in ['G2','F4','C4','B3','C7','B6']:trials(Order(name),1200)
