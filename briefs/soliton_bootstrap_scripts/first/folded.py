"""Fold E6 by its order-two symmetry. No imported transmission data."""
from collections import Counter
import sympy as s
from tree import check, m2

h = 12
#       5
#       |
#  2--1-0-3--4
adj = s.zeros(6)
for i,j in [(0,1),(1,2),(0,3),(3,4),(0,5)]:
    adj[i,j]=adj[j,i]=1
col = [-1,1,-1,1,-1,1]
# Orbit order U,V,Z,Y, i.e. in order of *particle* masses.
orbits = [(2,4),(5,),(1,3),(0,)]
# Perron vector, norm fixed by the lightest vacuum eigenvalue.
A = 2*s.eye(6)-adj
I = s.eye(6)
def reflect(c):
    return I-s.diag(*[int(k==c) for k in col])*A
cox = reflect(-1)*reflect(1)
gamma = (I-cox.inv())*A.inv()
def orders(orbit,b):
    # Chapter 13 in simple-root coordinates. Directly accumulate
    # exponents of (z - cos(j*pi/h)) via chapter 19.
    n = Counter()
    for p in range(1,h+1):
        g=cox**p*gamma
        for a in orbit:
            x=2*p-1+(col[b]-col[a])//2
            for k,f in ((x-1,-1),(x+1,1)):
                j=min(k%(2*h), (-k)%(2*h))
                n[j]+=f*g[a,b]/2
    return [n[j] for j in range(h+1)]

def simp(x):
    return s.simplify(s.expand(s.radsimp(x)))

def folded():
    assert cox**h==I
    masses = [1, s.sqrt(2), (s.sqrt(6)+s.sqrt(2))/2, 1+s.sqrt(3)]
    assert all(simp(m*m*m2[0]-u)==0 for m,u in zip(masses,m2))
    pf = s.zeros(6,1)
    for orb,mu in zip(orbits,masses):
        for b in orb: pf[b]=mu
    check("particle order and E6 Perron masses", all(simp(x)==0 for x in adj*pf-2*s.cos(s.pi/12)*pf))
    f=[]   # relative one-loop shifts in orbit order
    for i,oa in enumerate(orbits):
        total = 0
        for j,ob in enumerate(orbits):
            n = orders(oa,ob[0])
            assert all(n==orders(oa,b) for b in ob)
            assert all(int(t)==t and n[h-k]==-t for k,t in enumerate(n))
            # arcsin(cos(j*pi/12)) = pi/2 - j*pi/12.
            print("orbit",oa,"channel",ob,"orders 0..5",n[:6])
            for k in range(h//2):
                u=s.pi*(s.Rational(1,2)-s.Rational(k,h))
                total+=n[k]*masses[j]*(u*s.cos(u)-s.sin(u))/s.pi
        f.append(simp(total/(2*h*len(oa)*masses[i])))
    print("relative soliton shifts U,V,Z,Y", f)
    # V,U,Y,Z are in CDS soliton order. x=pi/H_s, y=pi/6-x.
    # d log m_i / dx from the four sine products.
    ct = lambda n:s.cot(s.pi*n/12)
    d=[ct(1)-2*ct(2),3*ct(3)-ct(1),0,3*ct(3)-2*ct(2)]
    for k,i in enumerate([0,3,2],1):
        dx=simp((f[i]-f[1])/(d[k]-d[0]))
        # dx/d beta^2 = -pi/144 * dH_s/d beta^2.
        print("4*pi*dH_s/d(beta^2) from",["U","V","Z","Y"][i]+"/V =",simp(-576*dx))
        check(f"folded soliton ratio {k+1}/1", simp(dx+s.Rational(1,192))==0)
    M=[len(o)*mu for o,mu in zip(orbits,masses)]
    assert min(M)==M[1]
    # Leading m_B = 24 |orbit| mu / beta^2 * pi s / T
    check("classical scale fixes B_27 to particle 2",simp(M[1]-s.sqrt(2))==0)
    check("classical limit of all four breathers",all(simp(M[i]*[s.S.Half,1,s.S.Half,1][i]-masses[i])==0 for i,o in enumerate(orbits)))
    from triangles import exact
    logs=exact()
    check("common additive shift in all four relative mass coefficients",
          all(simp(fi-li/2+3/(16*s.pi))==0 for fi,li in zip(f,logs)))

if __name__=='__main__':
    folded()
