"""Structural orders at the second gaps for irrational w>2. Pole order is positive."""
from common import require
from blocks import w,T,half,V,U,Y,Z,from_fusions,period,names,cds,order
import sympy as s
from itertools import product

def integer(x):
    return bool(s.expand(x).is_Integer)

def gamma(x):
    x=s.expand(x)
    return int(bool(x.is_Integer) and bool(x<=0))

def count(t,y):
    term=lambda z: gamma(z+t)-gamma(z-t)
    # For k>=4 the arguments are positive (affine functions on w>2).
    for z in [4*T-y,4*T+1+y]:
        for e in (1,-1):
            u=(z+e*t).expand()
            assert u.coeff(w)>0 and u.subs(w,2)>0
    return term(1+y)+sum((-1)**k*(term(k*T-y)+term(k*T+1+y)) for k in range(1,4))

b=3*w+half
c=w+half
def v(t,r):return int(integer(r-t))-int(integer(r+t))
def g_uv(t):return v(t,w-b/2)+v(t,b/2)
def g_uu(t):return g_uv(t-b/2)+g_uv(t+b/2)
def g_yv(t):return v(t,w/2)
def g_zu(t):return sum(g_uu(t+x*c/2) for x in (-1,1))+v(t,w/2-half/2)+v(t,w/2+half/2)
def run():
    ends=from_fusions()
    for i in (V,U,Y,Z):
        h=period[i]
        t=T-2*h
        mult={V:0,U:g_uu(t),Y:g_yv(t-w/2)+g_yv(t+w/2),Z:g_zu(t-c/2)+g_zu(t+c/2)}[i]
        shifts={V:[0],U:[-b/2,b/2],Y:[-w/2,w/2],Z:[(k*b+l*c)/2 for k,l in product((-1,1),repeat=2)]}[i]
        hits=0
        for a,d in product(shifts,repeat=2):
            z=(t+a-d).expand()
            hit=[y for y in ends[V,V] if integer(z-y)]
            if hit:
                assert hit==[T] and a==d
                hits+=1
            assert all(count(z,y)==0 for y in ends[V,V]),z
        orders=[sum(count(T-k*h,y) for y in ends[i,i]) for k in (0,1,2)]
        print(names[i],'VV contacts',hits,'g order',mult,'F_ii orders at T, T-s, T-2s',orders)
        require('regular nonzero constituent and fused scalars at T-2s',
                hits==len(shifts) and not mult and orders==[-1,0,0])
        require('first neutral pair has simple pole at s',order(cds(i,i),h)==1)
    # UU at c uses a single VV pole. Around T-1 +/- c all four factors are regular.
    for t in [c,T-1+c,T-1-c]:
        for z in [t+b,t,t,t-b]:
            assert sum(count(z,y) for y in ends[V,V])==0
            hits=[y for y in ends[V,V] if integer(z-y)]
            assert hits==([2*T/3] if t==c and z==t+b else [])
    print('PASS intermediate UU contacts for the 3732')
if __name__=='__main__':run()
