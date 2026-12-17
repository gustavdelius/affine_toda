"""Integral periods, including the short-period relations on non-elementary nodes."""
from cartan import *
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

def lifts(q):
    seq=list(q.I)[::1 if q.V==1 else -1]
    A={seq[0]:X(O)}
    for k,i in enumerate(seq):
        nxt=combine(*(times(q.L(i,j),A[j]) for j in A))
        if k+1<len(seq):A[seq[k+1]]=nxt
        else: assert nxt==q.det
    if q.g=='F':assert A=={4:X(O),3:D(a),2:num(3,a),1:D(add(scale(2,a),q.b))}
    if q.g=='G':assert A[2]==D(a)
    if q.g=='B':assert all(A[i]==D(add(a,scale(q.n-i-1,q.b))) for i in seq[1:])
    if q.g=='C':assert all(A[i]==num(i,a) for i in seq)
    return A
