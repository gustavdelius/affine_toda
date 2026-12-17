"""Test full e6^(2) channels with the F4 fundamental character labelling.
Coordinates p,q denote p*w/2+q/2. Node numbers are quantum affine."""
from collections import Counter
from itertools import product
from pathlib import Path
import sys
from catalogue import den
def add(*x):return tuple(map(sum,zip(*x)))
def sub(x,y):return (x[0]-y[0],x[1]-y[1])
w=(2,0)
b=(8,2)
c=(12,4)
T=(18,6)
initial=[w,b,c,T]
def pm(z):return [z,(-z[0],-z[1])]
V={4:[(0,0)],3:pm((1,0)),1:pm((4,1)),2:[(0,0)]+pm((2,0))}
def reduce0(i,j):
    raw=Counter(add(x,y,z) for x,y,z in product(V[i],V[j],initial))
    cut=[]
    for r in sorted(raw):
        k=min(raw[r],raw[add(T,r)])
        raw[r]-=k
        raw[add(T,r)]-=k
        cut.extend([r]*k)
    return sorted(raw.elements()),cut
