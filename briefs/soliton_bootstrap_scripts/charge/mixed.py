"""Signed F4 bootstrap. Angles in units of pi/T. No mass-shell or image assumptions tested."""
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'first'))
from blocks import w,T,half,probe,period,normal,from_fusions,cds,pair,inverse
from sympy import expand

l=(w+half)/2
def compact(last):
    raw=[]
    for center,nu in [(l,0),(T/6+l,half),(T/3+l,0),(T/2+last*l,half)]:
        for s in (-1,1):
            raw+=pair(center+s*(l-nu/2))
            raw+=inverse(pair(center+s*(l+(nu+1)*half)))
    return normal(raw)

@cache
def key(y):
    # e^(i pi y/T), constant and slope at w=infinity. EXACT modulo 2T.
    y=expand(y)
    a,b=y.coeff(w),y.subs(w,0)
    k=a//12
    return (a-12*k,b-3*k)

def divisor(terms):
    # For (y)(xi+d) the zero is at -y-d, pole y-d, value at infinity exp(i pi y/T).
    c=Counter()
    high=0
    for L,d in terms:
        for y in L:
            c[key(-y-d)]+=1
            c[key(y-d)]-=1
            high+=y
    return key(high),{k:v for k,v in c.items() if v}

nodes=range(1,5)
def test():
    assert compact(11)!=normal(cds(3,3))==compact(1)
    print('PASS CDS (4.6) S33, +11 fails and +1 agrees with expanded list')
    # Complementary angle pi-u_{ab}^c = pi-u_{ba}^c.
    triangles=[(1,1,2,T/3+2*l,5*T/6-l,5*T/6-l),
               (1,1,3,2*l,T-l,T-l),(2,2,4,T/3-2*l,5*T/6+l,5*T/6+l),
               (1,2,3,T/2-l,5*T/6,2*T/3+l),(1,3,4,3*l,T-l,T-2*l)]
    triangles.extend((i,i,i,2*T/3,2*T/3,2*T/3) for i in nodes)
    F=from_fusions()
    K={ij:probe(ij[0],L) for ij,L in F.items()}
    for species,M in [('charged',K),('neutral',{ij:cds(*ij) for ij in K})]:
        count=0
        for i,j,k,u,v,t in triangles:
            assert expand(u+v+t-2*T)==0
            for _ in range(3):
                for s,sign in product(nodes,(-1,1)):
                    assert divisor([(M[i,s],sign*(T-t)),(M[j,s],-sign*(T-v))])==divisor([(M[k,s],0)]),(species,i,j,k,s,sign)
                    count+=1
                i,j,k,u,v,t=j,k,i,v,t,u
        print('PASS',species,'spectators, 9 triples incl. all cyclic orders and reflections',count,'comparisons')
    def shifts(i,n):
        return [(2*k+1-n)*period[i]*half for k in range(n)]
    # Compress one string of mixed amplitudes against a second bound-state pair.
    # Compare with two independent centred strings of CDS amplitudes.
    for i,j in product(nodes,repeat=2):
        for n,m in product(range(1,5),repeat=2):
            d=(T-m*period[j])/2
            left=divisor((K[i,j],s+t) for s,t in product(shifts(i,n),(d,-d)))
            C=cds(i,j)
            right=divisor((C,s+t) for s,t in product(shifts(i,n),shifts(j,m)))
            assert left==right,(i,j,n,m)
    print('PASS 256 two-string scalar comparisons, n,m=1..4 all ordered species')
if __name__=='__main__':test()
