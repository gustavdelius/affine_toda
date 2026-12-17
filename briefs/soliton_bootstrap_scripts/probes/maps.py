"""Exact ranks of incidence maps in C^2. Probe conditions are independent of ambient window.
GPT-6, 15 Dec 2026. Scratch work at original computation.
"""
from functools import lru_cache
from collections import Counter
from itertools import product
from cmath import exp,phase
from math import sqrt,pi
from typing import NamedTuple
# All spaces are subquotients J/K of a common plane. Fixed lines u,v,h and zero & plane.
O,u,v,h,B=range(5)
dim=[0,1,1,1,2]
def meet(a,b):return a if a==b or b==B else b if a==B else O
def join(a,b):return a if a==b or b==O else b if a==O else B
def le(a,b):return meet(a,b)==a
class Space(NamedTuple):
    J:int
    K:int=O
    @property
    def d(self):return dim[self.J]-dim[self.K]
zero=Space(B,B)
@lru_cache(None)
def rank(A,*targets):
    k=A.J
    for T in targets:
        assert le(A.J,T.J) and le(A.K,T.K),(A,T)
        k=meet(k,T.K)
    return dim[A.J]-dim[k]
def factors(M,D):
    sub=[];quo=[]
    for (J,K),s in zip(M,D):
        assert le(K,s) and le(s,J)
        sub.append(Space(s,K));quo.append(Space(J,s))
    return tuple(sub),tuple(quo)
def at(S,i):
    return zero if i<0 else S[min(i,len(S)-1)]
def bars(row):
    # rank [i,j] counts intervals born at or before i and alive at j
    n=len(row)
    def f(i,j):return rank(row[j],at(row,i)) if 0<=i<=j<n else 0
    for c in range(n):
        for j in range(c,n):
            m=f(c,j)-f(c-1,j)-f(c,j+1)+f(c-1,j+1)
            assert m>=0,(c,j,m)
            if m:yield c,(j+1 if j+1<n else None)
def orient(M):
    S,T=M
    ker=tuple(Space(meet(x.J,y.K),x.K) for x,y in zip(S,T))
    cok=tuple(Space(y.J,join(y.K,x.J)) for x,y in zip(S,T))
    return (ker,S,T),(S,T,cok)
@lru_cache(None)
def hom(M,p,exc=True):
    S,T=M;L=len(S)-1
    assert all(le(x.J,y.J) and le(x.K,y.K) for x,y in zip(S,T))
    src=[];tgt=[]
    for j,(A,R) in enumerate(zip(*orient(M))):
        a=(j-2)*p
        for c,d in bars(A):
            lo=a-c if d is None else a-c+(3*p-min(d-c,int(3*p)))/2
            src.append((lo,('SPT'[j],c,d or 0)))
        for c,d in bars(R):
            hi=a-c if d is None else max(a-c,a-d+(3*p+min(d-c,int(3*p)))/2)
            tgt.append((hi,('SPT'[j],c,d or 0)))
    if exc:
        for i in range(L+1):
            for j in range(i+1,i+int(2*p)+1):
                if S[-1].d>rank(S[-1],at(S,i-1),at(T,j-1)):
                    src.append((-p-(i+j)/2,('AS',i,j)))
                if at(T,i).d>rank(at(S,j),at(T,i)):
                    tgt.append((-(i+j)/2,('AT',i,j)))
                if at(S,i).d+at(T,j).d>rank(at(S,j),at(S,i),at(T,j)):
                    tgt.append((-p-(i+j)/2,('AS',i,j)))
                A=at(S,j-1)
                K=meet(A.J,at(S,i-1).K)
                D=meet(T[-1].J,at(T,i-1).K)
                W=at(T,j-1).K
                if dim[K]-dim[A.K]+dim[D]-dim[T[-1].K]>dim[join(join(K,D),W)]-dim[W]:
                    src.append((-(i+j)/2,('AT',i,j)))
    return min(src),max(tgt)
def charge(M,p):
    r=exp(1j*pi/3);z=exp(-1j*pi/(3*p));prev=0
    total=0
    for j,(x,y) in enumerate(zip(*M)):
        a=y.d-r*x.d
        total+=(a-prev)*z**j;prev=a
    return total
def split(M,F):
    S,T=M
    a,b=factors(S,F[0])
    c,d=factors(T,F[1])
    return (a,c),(b,d)
def cross(a,b,c):
    n=a+b;m=b+c;L=n+c
    def sig(x,y,z,t):return (x,)*a+(y,)*b+(z,)*c+(t,)
    M=(tuple(Space(*v) for v in sig((B,u),(B,),(B,),(h,))),
       tuple(Space(*j) for j in sig((B,B),(B,v),(B,),(B,))))
    return M,dict(D=(sig(B,h,h,h),sig(B,B,h,h)),NF=(sig(B,B,h,h),sig(B,B,h,h)),
                  E=(sig(u,O,O,O),sig(B,v,v,v)),NG=(sig(B,v,v,O),sig(B,v,v,v)))
def sep(m,n,l):
    N=m+l;M=N+n
    C=((Space(u),)*M+(Space(O),),(zero,)*m+(Space(B,v),)*l+(Space(B),)*n+(Space(h),))
    def fp(a,diag=False):
        return ((u,)*a+(O,)*(M+1-a),(B,)*m+(B if diag else v,)*l+(h if diag else O,)*(n+1))
    cuts={'D':fp(0,True),'NF':((u,)*M+(O,),(B,)*N+(u,)*n+(O,))}
    if m:cuts['E']=fp(m)
    if n:cuts['NG']=fp(N,True)
    return C,cuts
def check(case,params,p,exc):
    a,b,c=params
    if case=='I':
        C,cuts=cross(a,b,c);x=-a-(b+c)/2;y=-p-(a+b)/2
    else:
        C,cuts=sep(a,b,c);x=p-a-c-b/2;y=-p-a/2
    Z=charge(C,p);delta=pi/(3*p);ang=lambda w: y+phase(w*exp(-1j*delta*y))/delta
    phi=ang(Z)
    assert y<phi<x
    if case=='I':
        d=-phi-a;ok=max(b,p-a/2)<d<min(p,b+c/2)
    else:
        s=-phi;ok=a<s<a+c and (a==0 or (p+a)/2<s) and (b==0 or s<a+c+(b-p)/2)
    lo,hi=hom(C,p,exc)
    passes=(hi[0]<phi-1.e-10 and phi<lo[0]-1.e-10)
    witnesses=[]
    for name,F in cuts.items():
        U,Q=split(C,F)
        dc=charge(U,p);qc=charge(Q,p)
        assert abs(dc+qc-Z)<1.e-9
        if (Z.conjugate()*dc).imag>=-1e-9:continue
        y1,x1=ang(dc),ang(qc)
        left=hom(U,p,exc)[1];right=hom(Q,p,exc)[0]
        yes=left[0]<phi-1.e-10 and phi<right[0]-1.e-10
        witnesses.append((name,yes,y<y1<phi<x1<x,left,right))
    return ok,passes,any(q and v for _,q,v,*_ in witnesses), (phi,lo,hi,witnesses)
def run(maxp,extra):
    for case in 'IS':
        bad=Counter();cnt=Counter()
        for p in maxp:
            for a,b,c in product(range(int(case=='I'),int(2*p)+1),range(int(case=='I'),int(2*p)+1),range(1,int(2*p)+1)):
                if (max(a+b,b+c,a+c) if case=='I' else c+(a+b)/2)>=2*p:continue
                ok,passed,found,rec=check(case,(a,b,c),p,extra)
                cnt[ok,passed,found]+=1
                if ok!=passed or ok==found:
                    key=ok,passed,found
                    if bad[key]<2:print('check',case,p,(a,b,c),key,rec)
                    bad[key]+=1
        print(case,'exc',extra,'total',sum(cnt.values()),cnt)
        hom.cache_clear()
if __name__=='__main__':
    pp=(sqrt(5/3)+1/3,sqrt(2)+1/3,sqrt(3)+1/3,sqrt(7)+1/3,2*sqrt(2)+.5,4*sqrt(2)+1)
    for extra in [False,True]:run(pp,extra)
