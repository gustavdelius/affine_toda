"""Scalar bootstrap around every mass triangle, using integer eighths."""
from exact import *
from math import sin,cos,pi
from itertools import permutations
V,U,Y,Z=2,1,4,3
t=mul(T,2)
r=mul(a,2)
s=mul(c,2)
angles={}
def triangle(i,j,k,x,y,z):
    assert add(add(x,y),z)==mul(t,2)
    for A,B,C,p in [(i,j,k,x),(i,k,j,y),(j,k,i,z)]:
        angles[A,B,C]=angles[B,A,C]=p
for i in range(1,5):
    triangle(i,i,i,(32,8),(32,8),(32,8))
for i,j,x in [(V,Y,r),(V,U,mul(b,2)),(U,Z,s)]:
    triangle(i,i,j,x,sub(t,half(x)),sub(t,half(x)))
triangle(V,U,Y,half(sub(t,r)),add((32,8),half(r)),(40,10))
triangle(V,Y,Z,mul(half(r),3),sub(t,r),sub(t,half(r)))
def shifted(L,u):
    return [(add(u,x),1) for x in L]+[(sub(u,x),-1) for x in L]
def normalize_sines(pairs):
    m=Counter()
    sign=1
    for p,k in pairs:
        while p>t:
            p=sub(p,mul(t,2));sign*=-1
        while p<=mul(t,-1):
            p=add(p,mul(t,2));sign*=-1
        m[p]+=k
    return sign,dict((z,n) for z,n in m.items() if n)
def test():
    count=0
    for (i,j,k),p in angles.items():
        x=sub(t,angles[i,k,j]);y=sub(t,angles[j,k,i])
        assert add(x,y)==p
        for n in range(1,5):
            lhs=shifted(bsol(n,i),x)+shifted(bsol(n,j),mul(y,-1))
            rhs=shifted(bsol(n,k),(0,0))
            assert normalize_sines(lhs)==normalize_sines(rhs),(i,j,k,n)
            count+=1
    check('%d directed B-soliton fusion identities'%count,True)
    for w0 in [2**.5,5**.5,2.718281828459045]:
        val=lambda z: (w0*z[0]+z[1])/8
        rad=lambda z:pi*val(z)/val(t)
        M={V:1,Y:2*cos(rad(r)/2),U:2*cos(rad(mul(b,2))/2)}
        M[Z]=2*cos(rad(s)/2)*M[U]
        err=max(abs(M[i]**2+M[j]**2+2*M[i]*M[j]*cos(rad(p))-M[k]**2) for (i,j,k),p in angles.items())
        check('mass triangles %.8g'%w0,err<1.e-12)
        m=[2*M[i]*sin(pi*spacing(i)/(8*val(t))) for i in [1,2,3,4]]
        u=pi*(w0+.5)/(2*val(t));v=pi*w0/(2*val(t))
        cds_mass=[sin(u)*sin(2*v),sin(3*u)*sin(v),sin(2*u)*sin(2*v),sin(3*u)*sin(2*v)]
        check('breather mass ratios %.8g'%w0,max(abs(x/m[0]-y/cds_mass[0]) for x,y in zip(m,cds_mass))<1.e-12)
    # Check the endpoint of the first singlet via the centered shift ratio.
    for i in range(1,5):
        p=sub(T,(0,spacing(i)))
        Y0=clean(bsol(i,i))[1]
        assert Y0.get(p)==1
        assert not any(k[0]==T[0] and p<k<T for k in Y0)
        check('simple ratio pole at T-h for %d'%i,True)
if __name__=='__main__':test()
