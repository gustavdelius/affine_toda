"""Regression test the absolute sign on a single vector, before even products."""
from local_maps import *
for x in reversed(couplings()):
    D=Data(x)
    require('single F(0)=-1',abs(scal(D,sy.Integer(0))+1)<1e-35)
    h=mp.mpf('1e-12')
    for t in [5*w+half,b,4*w+half,T-d,c,5*w+1,T,2*T-d,-w,2*b]:
        raw=[D.F(val(D,t)+a)*a**info(t)[0]/scal(D,t) for a in (-h,h)]
        err=abs(sum(raw)/2-1)
        require('F lead vs direct two-sided Gamma '+str(t),
                err<1e-18 and max(abs(x-1) for x in raw)<1e-8,mp.nstr(err,5))
