"""Witness that every proposed denominator root attains its multiplicity.
All matrices are constructed on demand without materializing the large fused square."""
import sys
from pathlib import Path

from fuse import *
import exact as E
from functools import lru_cache
from itertools import product

class Witness:
    def __init__(self,w):
        f=self.f=Model(w)
        f.z()
        self.val=lambda p:(w*p[0]+p[1])/4
        self.ws={1:f.U,2:W,3:f.Z,4:f.Y}
        self.pieces={1:(1,0),2:(2,0),3:(1,f.c/2),4:(2,f.a/2)}
        self.basis={1:eye(79),2:eye(27),3:f.L,4:f.K}
        self.table={}
    def raw(self,i,j,t):
        if i==j==2:return self.f.R(t)
        if i==j==1:return self.f.uu(t)
        return self.f.uv(t,rev=i==2)
    def den(self,i,j,t):
        return prod(phase(t)-phase(self.val(p)) for p in E.get(i,j))
    def num(self,i,j,t):
        if (i,j) not in self.table:
            N=1+len(E.get(i,j))
            nodes=(np.arange(N)+.317)/N
            mats=[self.raw(i,j,r)*self.den(i,j,r) for r in nodes]
            self.table[i,j]=nodes,mats
            r=.164-.22j
            sample=self.raw(i,j,r)
            err=sp.linalg.norm(self.num(i,j,r)/self.den(i,j,r)-sample)/sp.linalg.norm(sample)
            check('numerator interpolation %s %s'%(i,j),err,2.e-7)
        nodes,mats=self.table[i,j]
        return sum(A*(sum(phase(k*(t-u)) for k in range(len(nodes)))/len(nodes)) for A,u in zip(mats,nodes))
    def spin(self,i):
        return highest(self.ws[i]),highest(-self.ws[i])
    def vec(self,i,k):
        return self.basis[i][:,k]
    def ctr(self,i,j,t,ki,kj):
        # Only proportional to the cleared fused matrix. Track the scalar
        # separately in test. The two-split case uses sparse reshapes.
        A,u=self.pieces[i]
        B,v=self.pieces[j]
        a,b=len(self.ws[A]),len(self.ws[B])
        x,y=self.vec(i,ki),self.vec(j,kj)
        z=kron(x,y)
        if u==0 and v==0:return self.num(A,B,t)@z
        if v==0:
            z=(z.reshape(a,a*b)@self.num(A,B,t+u).T)
            return self.num(A,B,t-u)@z.reshape(a*b,a)
        if u==0:
            z=self.num(A,B,t+v)@z.reshape(a*b,b)
            return z.reshape(b,a*b)@self.num(A,B,t-v).T
        # aabb -> abab -> baba -> bbaa
        def middle(z,angle):
            z=z.reshape(a,a*b*b).tocoo()
            xy=sp.coo_matrix((z.data,(z.col//b,z.row*b+z.col%b)),shape=(a*b,a*b))
            m=(self.num(A,B,angle)@xy).tocoo()
            return sp.csr_matrix((m.data,((m.col//b)*b+m.row//a,(m.row%a)*b+m.col%b)),shape=(a*b,a*b))
        z=middle(z,t+u+v)
        z=self.num(A,B,t-u+v)@z@self.num(A,B,t+u-v).T
        # b a b a. Outer dimensions now b, a.
        z=z.tocoo()
        z=sp.coo_matrix((z.data,((z.row%a)*b+z.col//a,(z.row//a)*a+z.col%a)),shape=(a*b,a*b))
        return self.num(A,B,t-u-v)@z
    def test(self,i,j):
        def probe(t,k,l):return sp.linalg.norm(self.ctr(i,j,t,k,l))
        k,l=self.spin(i)[0],self.spin(j)[1]
        for p in sorted(set((x,y%4) for x,y in E.get(i,j))):
            t=self.val(p)
            m=sum(x==p[0] and (y-p[1])%4==0 for x,y in E.get(i,j))
            # An earlier normalization removes r,r+T in the ZU or YV step.
            # Their cleared numerator has extra roots -r,r+T. Count on all shifts.
            extra=[]
            if i==j and i in (3,4):
                v=E.half(E.c if i==3 else E.a)
                for r in ([(2,-1),(2,1)] if i==3 else [(2,0)]):
                    for y in (E.mul(r,-1),E.add(E.T,r)):
                        extra.extend((E.add(y,v),E.sub(y,v)))
            elif (i,j) in [(1,3),(2,4)]:
                for r in ([(2,-1),(2,1)] if j==3 else [(2,0)]):
                    extra.extend((E.mul(r,-1),E.add(E.T,r)))
            z=sum(x==p[0] and (y-p[1])%4==0 for x,y in extra)
            assert z==int(i==j and i in (3,4) and p[0]==24)
            den=probe(t+.004,k,l)/.004**z
            a=probe(t+1.e-5,k,l)/1.e-5**z
            b=probe(t+1.e-6,k,l)/1.e-6**z
            ratio=(b if z else probe(t,k,l))/den
            # For a denominator with multiplicity m the raw ratio tends to 10^m.
            raw=b/a*abs(self.den(i,j,t+1.e-5)/self.den(i,j,t+1.e-6))
            label='%d%d %s m=%d extra=%d cols=%d,%d witness=%.6g raw_ratio=%.8g rel_error'%(i,j,p,m,z,k,l,ratio,raw)
            check(label,max(float(ratio<1.e-4),abs(raw/10**m-1)),.015)
if __name__=='__main__':
    w=Witness(np.sqrt(int(sys.argv[1]) if len(sys.argv)>1 else 11))
    for i,j in [(3,3),(3,4),(4,4),(1,3),(2,3),(1,4),(2,4),(1,1),(1,2),(2,2)]:
        w.test(i,j)
