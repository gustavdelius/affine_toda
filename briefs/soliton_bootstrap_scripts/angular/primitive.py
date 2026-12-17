"""Integral step kernels for charged classes. Angles (k,l)=(k*w+l/e)/8.
Checks compare exact order polynomials, raw charged endpoints and mixed
charges from an independent polynomial inverse. Usage python3 -B primitive.py.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import lcm,sqrt
import sys
from mixed import Test,add,mul,sub,zero,half,shift,G
class Data(Test):
    def __init__(self,name,W):
        super().__init__(name,W)
        self.name=name+('W' if W else 'U')
        self.set(sqrt(17))
        self.U=(0,8*self.e)
        self.w0=(8,0)
        self.twice=mul(2,self.z)
        self.h=self.T[0]//4
        self.tables={}
        for i,j in product(self.I,repeat=2):
            a=Counter()
            for p in self.E[i,j]:
                a[sub(self.T,p)]+=1
                a[mul(-1,p)]-=1
            self.tables[i,j]=a
        self.R3=(self.T[0]//3,self.T[1]//3) if self.g in 'FG' else None
    def canonT(self,x):
        r=x[0]//(2*self.T[0])
        return sub(x,mul(2*r,self.T))
    @lru_cache(None)
    def H(self,i,j,t):
        # First primitive and its full two-sided tail.
        count=full=0
        for u,n in self.tables[i,j].items():
            x,y=self.canonT(sub(t,u))
            if x==0 and y%self.U[1]==0:
                if y>=0:count+=n
                full+=n
        return count,full
    def pos(self,i,j,t):return self.H(i,j,t)[0]
    def neg(self,i,j,t):return self.pos(j,i,sub(mul(-1,self.twice),t))
    def tail(self,i,j,t):return self.H(i,j,t)[1]
    def integral(self,i,j,t):return self.neg(i,j,t)+self.tail(i,j,add(t,self.R3))
    @lru_cache(None)
    def corr(self,i,j,t):
        return Fraction(sum(k*self.tail(i,j,add(t,(8*k,0))) for k in range(self.h)),self.h)
    def fixed(self,i,j,t):return self.pos(i,j,t)+self.corr(i,j,t)
    def skew(self,f,i,j,t):return f(i,j,t)-f(j,i,mul(-1,t))
    def diag(self,f,i,t):return 2*f(i,i,zero)+f(i,i,t)+f(i,i,mul(-1,t))
    def horiz(self,i,j):
        # Representatives for all orbits modulo w and 1 and 2T
        return {(x%8,y%self.U[1]) for x,y in self.tables[i,j]}
    def alltail(self,i,j):
        for u in sorted(self.horiz(i,j)):
            for r in range(self.h):
                yield add(u,(8*r,0))
    def checks(self):
        data=Counter()
        for i,j in product(self.I,repeat=2):
            step=self.step[i]
            B=self.delta(i,1)
            for x in self.alltail(i,j):
                assert self.neg(i,j,x)==self.pos(i,j,x)-self.tail(i,j,x)
                assert self.tail(i,j,x)==self.tail(i,j,add(x,step))
                assert self.tail(i,j,x)==self.tail(i,j,add(x,self.step[j]))
                assert self.corr(i,j,x)==self.corr(j,i,mul(-1,x))
                assert self.fixed(i,j,x)==self.fixed(j,i,sub(mul(-1,self.twice),x))
                if self.R3:
                    assert self.integral(i,j,x)==self.integral(j,i,sub(mul(-1,self.twice),x))
                data[self.corr(i,j,x).denominator]+=1
            # Test mixed hook directly at the prescribed centres and their mirrors.
            roots=set()
            for r in self.M[i,j]:
                for k in (-1,1):
                    roots.add(self.canonT(sub(mul(k,self.t0),add(r,self.z))))
            # Include spurious pairs of charged half-steps and vertical neighbours.
            for x in self.tables[i,j]:
                for k in (-1,1):
                    t=add(x,mul(k,B))
                    for n in (-1,0,1):
                        roots.add(self.canonT(add(t,mul(n,step))))
            for t in roots:
                mixed=0
                for r in self.M[i,j]:
                    u=add(add(t,r),self.z)
                    if self.canonT(sub(u,self.t0))==zero:mixed-=1
                    if self.canonT(add(u,self.t0))==zero:mixed+=1
                assert mixed==self.pos(i,j,sub(t,B))+self.pos(i,j,add(t,B))
        den=lcm(*data)
        def Q(f):return ','.join(str(f(i,i,zero)) for i in self.I)
        print('PASS',self.name,'den',den,'q+',Q(self.pos),'q-',Q(self.neg),'qfix',Q(self.fixed),'q3',Q(self.integral) if self.R3 else 'n/a')
    def show(self,i,j):
        for x in self.alltail(i,j):
            if not self.tail(i,j,x) and not self.corr(i,j,x): continue
            print((i,j),x[0]/8,x[1]/(8*self.e),'delta',self.tail(i,j,x),'C',self.corr(i,j,x))
if __name__=='__main__':
    for F in ('F4','G2','B2','C2','B3','C3','B4','C4','B5','C5','B6','C6'):
        for W in [True,False]:
            t=Data(F,W)
            if t.R3:t.show(t.V,t.V)
            t.checks()
