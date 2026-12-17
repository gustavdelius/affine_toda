"""Highest-word lifts of the two-output contacts. Scalar orders are exact.
The positive centre test is numerical. No inference of a particle spectrum.
"""
import sys,cmath
from pathlib import Path
from math import pi,sqrt,cos
from binary import adjoint
from scan import records,extreme,exceptional
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'ground'))
from rule import Model

def check(f):
    R = exceptional(f)
    M = Model(f)
    if f=='F':
        X,Y = ((6,0),(3,7)),((3,3),(3,7))
        path = {6:3,3:2}
        tests = [(0,-2,-1,1),(0,-1,0,0),(0,0,-1,2),(1,-1,0,3),(1,0,0,4),(0,3,1,-3)]
    else:
        X,Y = ((2,0),(2,4)),((2,6),(2,10))
        path = {2:1}
        tests = [(-22,0,0,1),(0,-22,0,2),(0,-22,-1,3)]
    C = next(D if X==A else {z:adjoint(g) for z,g in D.items()}
             for A,B,D in records(f+'.jsonl') if {X,Y}=={A,B})
    n,heads = extreme(C)
    assert n==1 and len(heads)==2
    w = sqrt(17)
    T = M.h*w/2+M.K/(2*M.e)
    h = pi/T
    U = 2*cos((3*w+.5)*h/2)
    Z = 2*U*cos((w+.5)*h/2)
    def scalar(i,j,d,l):
        # Each inner divisor is the number of crossed starts reached
        # minus the number of direct ends passed in this translate class.
        if not d and not l:
            return 0
        if d*w/2+l/(2*M.e)<0:
            return -scalar(j,i,-d,-l)
        if d<0 or d>M.h:
            return 0
        ends,starts = M.ends(path[i],path[j],d,l)
        contact = R.c(i,j,d-1)
        assert len(ends)==contact
        return sum(s<=l for s in starts)-sum(e<l for e in ends)
    for k,m,r,expected in tests:
        # Positions are given separately so that the four gaps
        # and the repeated-slot contribution follow by subtraction.
        if f=='F':
            P,Q = [(7,1+2*(k+m)),(0,2*k)],[(4,2*r),(0,0)]
            masses = [U,Z]
        else:
            P,Q = [(10,2*(k+m)),(6,2*k)],[(4,2*r),(0,0)]
            masses = [1,1]
        def angle(p):
            return p[0]*w/2+p[1]/(2*M.e)
        v,t = map(lambda A:list(map(angle,A)),(P,Q))
        assert 0<v[0]-v[1]<T and 0<t[0]-t[1]<T
        assert all(abs(x-y)<T for x in v for y in t)
        alpha = sum(mass*cmath.exp(1j*h*pos) for mass,pos in zip(masses,v))
        beta = sum(cmath.exp(1j*h*pos) for pos in t)
        center = cmath.phase(alpha/beta)/h
        assert 0<center<T
        S = []
        for (i,p),(u,v) in zip(X,P):
            for (j,q),(s,t) in zip(Y,Q):
                assert q-p==u-s
                S.append(scalar(i,j,u-s,v-t))
        assert n+sum(S)==expected
        print('PASS',f,'k,m,n',k,m,r,'scalar',S,'order',expected,'centre',round(center,9))
if __name__=='__main__':
    check('F')
    check('G')
