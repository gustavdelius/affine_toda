"""Check the full elementary extension graph at the second G2 wall.
All shifts are in units pi/(6T), modulo *cohomological shift*, not 2pi.
"""
from collections import Counter,defaultdict
from itertools import product
from fractions import Fraction
from check import Model,times

M=Model('G',2)
def ab(E):
    u,v=M.angle(E)
    return u+1,v-u-2  # remove N_2(1) after x=T-1
def phase(E,T):
    a,b=ab(E)
    return a*T+b
def profile(p):
    letters=list(M.objects(p))
    T=p+1
    period=6*T
    weights={(d,j,i,m):times(v,Counter(range(0,m*M.step[i],M.step[i])))
             for (d,j,i),v in M.V.items() for m in range(1,p+2)}
    arrows=set()
    for G,F in product(letters,repeat=2):
        shift,rem=divmod(phase(F,T)-phase(G,T),period)
        if rem:continue
        l,j,n,c=G
        k,i,m,a=F
        q=int(k<l)
        W=weights[(k-l)%3,j,i,m]
        x=c-a+3*q
        N=n*M.step[j]
        if shift+1==q and W[x] and x+N>=m*M.step[i]:
            raise ValueError(('kernel needs rank',G,F,shift))
        if shift==q and W[x+N]:
            if (l,j)==(k,i) and W[x]:continue
            assert W[x]==0 and W[x+N]==1,(G,F,shift)
            arrows.add((G,F,shift))
    expected=M.profile(p,Fraction(4*p-3,4))[1]
    assert arrows==set(expected[p])
    old=expected[p+1]
    slots=[]
    for G,F,q in old:
        t=phase(G,T)%period
        assert (phase(F,T)-phase(G,T)-q*period)==1
        slots.append(t)
        # Reverse Hom(F[q],G) must vanish as well.
        rev=int(G.k<F.k)
        P=weights[(G.k-F.k)%3,F.i,G.i,G.m]
        a=F.a-G.a+3*rev
        assert -q!=rev or not P[a] or a+F.m*M.step[F.i]<G.m*M.step[G.i]
    assert len(set(slots))==len(slots)
    assert not any((t+1)%period in slots for t in slots)
    # Check separation of the old intervals at the wall and all elementary
    # Hom gaps. Endpoints sharing the same wall angle are separately allowed.
    for G,F in product(letters,repeat=2):
        if F==G:continue
        l,j,n,c=G
        k,i,m,a=F
        q=int(k<l)
        W=weights[(k-l)%3,j,i,m]
        x=c-a+3*q
        N=n*M.step[j]
        gap=phase(G,T)-phase(F,T)+q*period
        if W[x] and x+N>=m*M.step[i]: assert gap>=1
        if W[x+N]:assert gap+period>=1
    # No other edge joins a star. Leaves have identical affine phases.
    adjacent=defaultdict(set)
    outs=Counter()
    for G,F,q in arrows:
        assert ab(G)[0]-ab(F)[0]+6*q==1
        adjacent[G].add(F);adjacent[F].add(G)
        outs[G]+=1
    count=Counter()
    for obj,near in adjacent.items():
        assert 1<=len(near)<=2
        if len(near)==2:
            assert outs[obj] in (0,2)
            assert all(len(adjacent[y])==1 for y in near)
            assert len({ab(y) for y in near})==1
            count['source' if outs[obj] else 'sink']+=1
        elif len(adjacent[next(iter(near))])==1 and outs[obj]:count['edge']+=1
    print('PASS',p,'elementary',len(letters),'old disjoint slots',len(old),'tied arrows',len(arrows),
          'components',dict(count),'local list size',len(letters)+len(old)+len(arrows)+count['source']+count['sink'])
    if p==13:
        assert len(arrows)==56 and count==Counter(edge=24,source=8,sink=8)
        assert sum(M.interval(G)[0]==0 and M.interval(F)[1]==p for G,F,q in arrows)==24
        inherited=sum(max(M.interval(G)[1],M.interval(F)[1])-min(M.interval(G)[0],M.interval(F)[0])==12 for G,F,q in arrows)
        assert inherited==32
        print('PASS T=14, 32 inherited arrows and 24 using both extremes')
if __name__=='__main__':
    profile(13)
