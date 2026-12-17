"""Direct chapter-22 Gamma products, with an independent asymptotic tail."""
from functools import cache
import mpmath as m
from tree import check

m.mp.dps=53

def trig(y,t,T):
    return m.sin(m.pi*(t+y)/(2*T))/m.sin(m.pi*(t-y)/(2*T))

def P(y,t,T):
    return trig(y,t,T)*trig(T-y,t,T)

@cache
def coeff(k,n,T):
    return (-1)**(k+1)*m.zeta(k,n)/((2*T)**k*k*(k+1))

def raw(y,t,T,n=10,deg=23):
    # One zero's factor relative to t=0. Chapter 22, four seed positions.
    # The r subtractions cancel in this ratio. At y=T the pair Gamma(-t) /
    # Gamma(t) divided by its limiting value is Gamma(1-t)/Gamma(1+t).
    terms=[]
    for b in [-y,1+y]:
        for u,v,f in ((0,t,1),(T,t,-1),(T,-t,1),(2*T,-t,-1)):
            terms.append((u+b,v,f))
    z=0
    for j in range(n):
        for offset,v,f in terms:
            x=2*T*j+offset
            if x==0:
                x=1
            z+=f*(m.loggamma(x+v)-m.loggamma(x))
    # Bernoulli-polynomial expansion of log Gamma(2Tj+b), summed over j>=n.
    # The log and inverse-first-power terms cancel in each four-term group
    # after including both b values. Check rather than drop a divergent term.
    assert abs(sum(f*v for b,v,f in terms))<m.mpf('1e-43')
    for k in range(1,deg+1):
        C=sum(f*(m.bernpoly(k+1,b+v)-m.bernpoly(k+1,b)) for b,v,f in terms)
        if k==1:
            assert abs(C)<m.mpf('1e-43')
        else:
            z+=coeff(k,n,T)*C
    return m.exp(z)*m.sin(m.pi*(t-y))/m.sin(-m.pi*y)

def scalar(ends,t,T,n=10,deg=23):
    return -m.fprod(raw(y,t,T,n,deg) for y in ends)

def compare(W,t):
    T=6*W+m.mpf('1.5')
    e=[W,3*W+m.mpf('.5'),2*T/3,T]
    F=lambda t:scalar(e,t,T)
    y=W+1
    def discrepancy(x,y): return abs(x/y-1)
    A=raw(y,t,T)
    down=raw(y-1,t,T)/A
    up2=raw(y+2,t,T)/A
    prev=F(t)
    Z=lambda t:1/(P(W+1,t,T)*P(3*W+m.mpf('1.5'),t,T))
    old=scalar([e[0]+1,e[1]+1,*e[2:]],t,T)
    b=prev*F(t+T-1)/(F(t+1)*F(t+T))
    block=m.fprod(P(j,t,T)/P(j+1,t,T) for j in e)
    errs=[discrepancy(down,1/P(y,t,T)),discrepancy(up2,P(y+1,t,T)*P(y+2,t,T)),
          discrepancy(prev/old,Z(t)), discrepancy(Z(t),Z(t+T/3)*Z(t-T/3)),
          discrepancy(b,block), discrepancy(prev*F(-t),1),
          discrepancy(prev,scalar(e,t,T,16,28))]
    bad=[discrepancy(down,1/P(y+1,t,T)),discrepancy(up2,P(y+1,t,T)**2)]
    print("w",m.nstr(W,14),"t",t)
    print("down, up2, Z, bootstrap, BB, unitarity, tail change",*[m.nstr(x,5) for x in errs])
    print("relative error of repeated +1 rule",*[m.nstr(x,6) for x in bad])
    check("chapter-22 scalar and shifts",max(errs)<m.mpf('1e-18') and min(bad)>m.mpf('1e-4'))

if __name__=='__main__':
    for W,t in ((m.sqrt(2),m.mpc('.37','-.62')),(+m.e,m.mpc('-.49','.83')),(m.sqrt(17),m.mpc('.22','1.37'))):
        compare(W,t)
