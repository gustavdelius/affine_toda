"""Exhaust smaller boxes for both stage-86 estimates using the original incidence solver."""
from pathlib import Path
import sys
from itertools import product
from math import sqrt
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'probes'))
from maps import cross,sep,split,hom

def check(M,flags,p,lower,upper):
    for name,v in lower.items():
        U,Q=split(M,flags[name])
        assert hom(Q,p)[0][0]>=v-1e-8,(p,name,v)
    for name,v in upper.items():
        U,Q=split(M,flags[name])
        assert hom(U,p)[1][0]<=v+1e-8,(p,name,v)
    return len(lower)+len(upper)

for p in [sqrt(2)+1/3,sqrt(3)+1/3,sqrt(7)+1/3,2*sqrt(2)+.5]:
    for kind in ('cross','sep'):
        total=count=0
        r=range(int(2*p)+1)
        for a,b,c in product(r,r,r):
            if not c:continue
            L=a+b+c
            if kind=='cross':
                if not a*b or L-min(a,b,c)>=2*p:continue
                n=a+b
                x,y=-a-(b+c)/2,-p-n/2
                w,t=-(p+a+n)/2,-(p+L)/2
                lower=dict(D=min(w,-n,x),E=min(t,-p-a/2,x))
                upper=dict(NF=max(w,-p-a,y),NG=max(t,-n-c/2,y))
                M,flags=cross(a,b,c)
            else:
                if c+(a+b)/2>=2*p:continue
                N=a+c
                x,y=p-N-b/2,-p-a/2
                u,v,h=-(p+N)/2,(p-a-L)/2,-(a+N)/2
                lower=dict(D=u)
                upper=dict(NF=max(v,y))
                if a:lower['E']=min(-a,v,h,x)
                if b:upper['NG']=max(-N,u,h,y)
                M,flags=sep(a,b,c)
            total+=check(M,flags,p,lower,upper)
            count+=1
        print('PASS',kind,p,count,'triples',total,'bounds in the stated finite box')
        hom.cache_clear()
