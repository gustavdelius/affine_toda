"""Independent checks. Exact angular orders from CDS, then non-simply laced T indices.
Run from this directory with python3 -B checks.py. No book code or data imports.
"""
from collections import Counter
from fractions import Fraction as Q
from math import sqrt,pi,cos,sin
import cmath

# A shift is a pair of rational coefficients of (T,1). Reduce modulo 2T.
def plus(a,b): return tuple(i+j for i,j in zip(a,b))
def times(k,a): return tuple(i*k for i in a)
def mod(a): return a[0]%2,a[1]
def minus(a,b): return plus(a,times(-1,b))
def cds(e,label):
    # Corrigan, Dorey and Sasaki, hep-th/9304065, (3.9)-(3.10), expanded list on p.9.
    # U=T/H. B*T/H = -1/e in both cases.
    U=(Q(1,6),Q(1,6)) if e==3 else (Q(1,12),Q(1,8))
    B=(0,Q(-1,e))
    D=Counter()
    def bracket(c,nu):
        for sign in (-1,1):
            for k,mult in ((nu,1),(-1-nu,-1)):
                v=plus(c,times(sign,plus(U,times(k,B))))
                D[mod(v)]+=mult
                D[mod(times(-1,v))]-=mult
    if e==3:
        if label==1:
            bracket(U,0)
            bracket((Q(1,2),0),Q(1,2))
            bracket(minus((1,0),U),0)
        else:
            for a in [1,2]:
                for b in [-1,1]: bracket(plus((Q(a,3),0),times(b,U)),1)
    else:
        # each list gives c*H/3+d with c=0 then c=1
        blocks={1:([1],[1]),2:([1],[-3,1,3]),3:([1,3],[-1,1,1,3]),
                4:([1,3,5],[-3,-1,-1,1,1,1,3,3,5])}
        for c,ds in enumerate(blocks[label]):
            for d in ds:
                y=plus((Q(c,3),0),times(d,U))
                bracket(y,0)
                bracket(minus((1,0),y),0)
    return D

def cds_check():
    count=0
    for e,labels in [(3,[2,1]),(2,[2,4,3,1])]:
        r=3 if e==3 else 6
        w=Q(1,r),Q(-3,e*r)
        for pos,label in enumerate(labels):
            s=Q(1,e) if label in (1,3) else Q(1)
            D=cds(e,label)
            a,b=(0,s),plus(w,(0,1-s))
            def order(u,m):
                return sum((m-abs(j))*D[mod(plus(u,(0,j*s)))] for j in range(1-m,m))
            def through(u):
                # Find every displacement along the vertical string with nonzero coefficient.
                return {int((t-u[1])/s):v for (c,t),v in D.items()
                        if c==u[0] and v and ((t-u[1])/s).denominator==1}
            hv=through(a),through(b)
            for m in range(1,49):
                got=order(a,m),order(b,m)
                q=e if pos and labels[pos-1] in (2,4) and label in (1,3) else 1
                want=1+(m>1),int(pos+1<len(labels))+(min(q,m) if pos else 0)
                assert got==want,(e,label,m,got,want)
                count+=2
            # Beyond the last displacement both functions are affine in m.
            for row in hv:
                assert sum(row.values())==0 and max(map(abs,row))<47
            print('PASS',('G2' if e==3 else 'F4'),'CDS node',label,
                  'signed orders along vertical/horizontal strings',hv)
    print('PASS',count,'pole orders from CDS with exact tails')

def lengths(e,n,jump):
    # First jump nodes have grading step e, the rest have step 1.
    return [e]*jump+[1]*(n-jump)
def index_check(r):
    total=0
    for i,t in enumerate(r):
        for m in range(1,49):
            # Direct decomposition into strings under the neighbour's variable
            got=[]
            if i:
                prev=r[i-1]
                for a in range(0,min(m*t,prev),t):
                    length=len(range(a,m*t,prev))
                    got.append((i-1,length,2*a+(length-1)*prev-t-(m-2)*t))
            if i+1<len(r):
                nxt=r[i+1]
                u=m*t//nxt
                got.append((i+1,u,-2*t+(u-1)*nxt+nxt-(m-2)*t))
            # Independently enter KNS (2.7)-(2.10), in units of 1/e.
            want=[]
            if i+1<len(r):
                want.append((i+1,m*t//r[i+1],0))
            if i:
                k,b=divmod(m,r[i-1]//t)
                q=r[i-1]//t
                if q==1: terms=[(m,0)]
                elif q==2: terms=[(k,0),(k+1,0)] if b else [(k,-1),(k,1)]
                elif not b: terms=[(k,-2),(k,0),(k,2)]
                elif b==1: terms=[(k,-1),(k,1),(k+1,0)]
                else: terms=[(k,0),(k+1,-1),(k+1,1)]
                want.extend((i-1,l,z) for l,z in terms if l)
            assert sorted(got)==sorted(want),(r,i,m,got,want)
            total+=1
    return total

def phases():
    # Verify phase conservation on both triangles using CDS masses, node order from short quantum end.
    count=0
    for e,labels in [(3,[2,1]),(2,[2,4,3,1])]:
        r=lengths(e,len(labels),len(labels)//2)
        h=6 if e==3 else 12
        for w in (sqrt(5),sqrt(11),sqrt(17),sqrt(71),sqrt(127)):
            T=h*w/2+3/e
            x=pi*(w+1-1/e)/(2*T)
            y=pi*w/(2*T)
            assert abs(x+y-2*pi/h)<1e-14
            M=[0,1,2*cos(x)] if e==3 else [0,1,2*cos(pi/6+x),2*cos(x),1+2*cos(2*x)]
            phase=[0]
            for u in r[:-1]:phase.append(phase[-1]-(w+1-u/e)/2)
            def Z(i,m,shift=0):
                s=r[i]/e
                return M[labels[i]]*sin(m*pi*s/(2*T))/sin(pi*s/(2*T))*cmath.exp(1j*pi*(phase[i]+m*s/2+shift)/T)
            for i,t in enumerate(r):
                s=t/e
                for m in range(1,int(T/s)+1):
                    assert abs(Z(i,m)+Z(i,m,-s)-Z(i,m+1,-s)-Z(i,m-1))<1e-11
                    out=0
                    if i+1<len(r):out+=Z(i+1,m*t//r[i+1],w+1-s)
                    if i:
                        for j in range(0,min(t*m,r[i-1]),t):
                            out+=Z(i-1,len(range(j,t*m,r[i-1])),j/e)
                    assert abs(out-Z(i,m)-Z(i,m,w+1-s))<1e-11
                    count+=2
    print('PASS',count,'complex momentum identities at five irrational couplings per type')

if __name__=='__main__':
    cds_check()
    cases=[lengths(3,2,1),lengths(2,4,2)]+[lengths(2,n,j) for n in range(2,13) for j in (1,n-1)]
    print('PASS',sum(map(index_check,cases)),'T-system neighbourhoods')
    phases()
