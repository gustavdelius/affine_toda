"""Exact all-orders mass ratios using Laurent polynomials in exp(i*pi/H_s)."""
import sympy as s
from tree import check

z,r=s.symbols('z r')
# z=e^(iv), r=e^(i*pi/6) and r/z=e^(iu), so u+v=pi/6.
# Compare ratios after clearing overall constants.
def sine(t):
    return t-1/t
def two_cos(t):
    return t+1/t
def cds(x,y):
    return [sine(x)*sine(y**2),sine(x**3)*sine(y),
            sine(x**2)*sine(y**2),sine(x**3)*sine(y**2)]
def zero(x):
    a,b=s.fraction(s.cancel(x))
    phi=r**4-r**2+1
    return s.rem(a,phi,r)==0 and s.rem(b,phi,r)!=0

def main():
    w=s.Symbol('w')
    T=6*w+s.Rational(3,2)
    Hs,Hb=2*T/w,2*T/(w+s.S.Half)
    check("reciprocal constraint",s.cancel(1/Hb+1/Hs)==s.Rational(1,6))
    check("weak-coupling slopes",s.limit(w*(Hb-12),w,s.oo)==-3 and s.limit(w*(Hs-12),w,s.oo)==3)
    # p_U=3w+1/2=T/3+w, p_Y=w, p_Z=w+1/2. Soliton order V,U,Y,Z.
    u,v=r/z,z
    gap=u/v   # exp(i*pi/(4T))
    V=1
    U=two_cos(r*v)
    Y=two_cos(v)
    Z=U*two_cos(u)
    sol=[V,U,Y,Z]
    particles=[U*sine(gap),V*sine(gap**2),Z*sine(gap),Y*sine(gap**2)]
    for label,model,expect in [('solitons',sol,cds(v,u)),('breathers',particles,cds(u,v))]:
        for j in range(1,4):
            check(f"all orders {label} {j+1}/1",zero(model[j]*expect[0]-model[0]*expect[j]))
    check("B27/B79 fixes angle u by 2cos(pi/6+u)",zero(particles[1]-particles[0]*two_cos(r*u)))
    check("B378/B27 fixes angle v by 2cos(v)",zero(particles[3]-particles[1]*two_cos(v)))
    check("swapping parameters back spoils B27/B79",not zero(particles[1]-particles[0]*two_cos(r*v)))

if __name__=='__main__':
    main()
