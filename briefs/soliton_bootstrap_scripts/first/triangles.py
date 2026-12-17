"""Analytic evaluation of every nonzero bubble via triangle angles."""
from itertools import product
import sympy as s
from tree import m2, cubic_sq, check

def exact():
    # Work with products m_i m_j to avoid radicals from the absolute scale.
    R=[1,s.sqrt(2),(s.sqrt(6)+s.sqrt(2))/2,s.sqrt(3)+1]
    assert all(s.expand(m2[0]*R[i]**2-m2[i])==0 for i in range(4))
    angles={s.expand(2*s.cos(k*s.pi/12)):k for k in range(1,12)}
    logs=[]
    for i in range(4):
        delta=0
        for j,k in product(range(4),repeat=2):
            sq=cubic_sq(i,j,k)
            if not sq: continue
            bc=s.expand(m2[0]*R[j]*R[k])
            cosine2=s.expand(s.radsimp((m2[j]+m2[k]-m2[i])/bc))
            n=angles[cosine2]
            phi=n*s.pi/12
            delta+=s.radsimp(sq*n/(96*bc*s.sin(phi)*m2[i]))
        logs.append(s.expand(delta))
    print("d log m^2 / d(beta^2)",logs)
    # With u=pi/H_b and v=pi/6-u, d log m^2 / du.
    c=lambda n:s.cot(n*s.pi/12)
    deriv=[2*c(1)-4*c(2),6*c(3)-2*c(1),0,6*c(3)-4*c(2)]
    for i in range(1,4):
        du=s.simplify((logs[i]-logs[0])/(deriv[i]-deriv[0]))
        print("m^2 ratio",i+1,"/1, slope",s.expand((logs[i]-logs[0])*R[i]**2),
              "du/d(beta^2)",du)
        check(f"analytic bubble ratio {i+1}/1 gives 4*pi*dH_b/d(beta^2)=-3",-576*du==-3)
    return logs

if __name__=='__main__':
    exact()
