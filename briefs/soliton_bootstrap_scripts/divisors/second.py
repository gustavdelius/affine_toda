"""Alternative formation of a shifted fusion image by adding a breather."""
from extended import *
def candidates():
    out=defaultdict(list)
    for i,ar in network(2).items():
        for e in ar:
            if not e.excited():continue
            if e.step[1]%(2*spacing(i)):continue
            n=e.step[1]//(2*spacing(i))
            u=add(sub(e.r0,half(unit)),half(e.step))
            if not inside(u) or central((i,n),e.s,u)!=1:continue
            # beta0 - beta and pi/2 - alpha - d/2
            tau=e.l-theta(e.l0)
            sigma=e.r-pi/2-theta(e.step)/2
            if min(tau,sigma)<1.e-10:continue
            assert abs(tau+sigma-theta(u))<1.e-11
            x=half(add(unit,e.step))
            v=central((i,n),e.a,x)+central((i,n),e.b,add(x,cross(e.delta)))
            assert v==1
            out[e.source()].append((e,n,u,tau,sigma))
    return out
def check_routes(D=11):
    from scipy.special import loggamma
    import numpy as np
    from math import comb
    S.D=D
    start()
    a,b,c=[theta(mul(z,2)) for z in [S.a,S.b,S.c]]
    M={1:2*cos(b/2),2:1,4:2*cos(a/2)}
    M[3]=2*M[1]*cos(c/2)
    tmax=sqrt(D)*6+1.5
    def val(p):return theta(p)*tmax/pi
    def F(i,j,t):
        # scalar top channel (Euler sum of the logarithm)
        l=np.array([(sqrt(D)*a+b)/4 for a,b in get(i,j)])
        def h(z):
            arg=np.where(z==0,1.,z)
            return loggamma(arg+t)-loggamma(arg-t)+np.where(z==0,1j*pi,0.)
        k=np.arange(1,61)
        z=k[:,None]*tmax
        r=np.cumsum(np.sum(h(z-l)+h(z+1+l),axis=1)*(-1.)**k)
        return np.exp(np.sum(h(1+l))+sum(comb(40,j)*r[19+j] for j in range(41))/2**40)
    def block(t,p):
        f=pi/(2*tmax)
        return np.sin(f*(t+p))/np.sin(f*(t-p))
    def K(i,j,n,t):
        # Use all signed sine factors before cancellation.
        shifts=(2*np.arange(n)+1-n)*spacing(i)/8
        vals=np.array([val(p) for p in bsol(i,j)])
        return np.prod(block(t+shifts[:,None],vals))
    errs=[]; errm=[]; total=0
    dct=candidates()
    for z,lst in dct.items():
        for e,n,u,tau,sigma in lst:
            i,j,k=e.a,e.b,e.s
            x=theta(cross(e.delta))
            y=theta(e.step)
            MB=2*M[i]*sin(y/2)
            m2=M[i]**2+M[j]**2+2*M[i]*M[j]*cos(x)
            m2b=M[k]**2+MB**2+2*M[k]*MB*cos(theta(u))
            errm.append(abs(m2-m2b))
            total+=1
            for s in range(1,5):
                # Relative to the centre of the unshifted k, the i leg
                # is low by alpha_0, the j leg is unchanged.
                t=.193-.427j
                w0=t-val(cross(e.r0))
                shift=val(e.step)
                A=F(i,s,w0+shift)/F(i,s,w0)
                B=K(i,s,n,t+val(u))
                errs.append(abs(A/B-1))
    check('%d alternative routes to %d shifted sites, both breather poles simple, max mass-squared error %.4g'%(total,len(dct),max(errm)),max(errm)<1.e-11)
    check('%d spectator ratios, Euler product vs fused sine blocks. Max relative error %.4g'%(len(errs),max(errs)),max(errs)<2.e-8)
if __name__=='__main__':
    check_routes(11)
    check_routes(2)
