"""Doubly fused F4 matrix, weight by weight. Includes each of the four
constituent crossings. Avoid allocating any full square of the fused space."""
import sys,itertools,time
from pathlib import Path
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'divisors'))
from witness import Witness,sp,pack,pairs,np,kron,eye,roots
from scipy.linalg import svdvals
from scipy.linalg.lapack import zgeqrf
from scipy.fft import fft
from functools import lru_cache
def assemblepair(M,N):
    return Counter({w:len(v) for w,v in pack(pairs(M,N)).items()})
def convolve(A,B):
    C=Counter()
    for a,p in A.items():
        for b,q in B.items():
            C[tuple(x+y for x,y in zip(a,b))]+=p*q
    return C
def wt(d):return Counter(map(tuple,d))
def listweights(w,pair):
    letter={'U':1,'V':2,'Z':3,'Y':4}
    i,j=map(letter.get,pair)
    x,y=w.pieces[i][0],w.pieces[j][0]
    p,q=wt(w.ws[x]),wt(w.ws[y])
    row=convolve(wt(w.ws[i]),wt(w.ws[j]))
    aux=convolve(convolve(p,p),convolve(q,q))
    target={'ZY':['ZV','YV','Y'],'ZZ':['VZV','YY','Z','U'],'YY':['Z','Y'],'UZ':['Z']}[pair]
    def product(f):
        m=Counter({(0,0,0,0):1})
        for z in f:m=convolve(m,wt(w.ws[letter[z]]))
        return m
    preds=[product(f) for f in target]
    return sorted((n,aux[v],tuple(int(x) for x in v),*[p[v] for p in preds]) for v,n in row.items() if np.all(roots[1:]@v>=0))
if __name__=='__main__':
    w=Witness(3+np.sqrt(2)/50)
    for pair in ['YY','ZY','ZZ']:
        for i,r in enumerate(listweights(w,pair)):print(pair,i,*r)
