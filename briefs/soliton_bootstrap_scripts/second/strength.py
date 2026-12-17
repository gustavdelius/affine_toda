"""Absolute singlet residue normalisation from the bilinear snake and, separately, shifted blocks."""
from nested import *
from blocks import w as symbol, from_fusions, probe, cds
from blocks import period
from gamma_check import trig

def compare(D,i,C,M,f):
    n=C.shape[0]
    # Unit-normalised cap is the matrix inverse of the cup.
    # With an arbitrary outer product the missing constant is trace(C M)/n.
    r=(C@M).diagonal().sum()/n
    observed=f*complex(r)
    def evaluate(a):
        return mp.mpf(str(a.coeff(symbol)))*D.w+mp.mpf(str(a.subs(symbol,0)))
    s=mp.mpf(str(period[i]));d=(D.T-s)/2
    def value(L,t):
        return mp.fprod(trig(v,t,D.T) for v in L)
    L=[evaluate(v) for v in probe(i,from_fusions()[i,i])]
    B=[evaluate(v) for v in cds(i,i)]
    h=mp.mpf('1e-16')
    K=value(L,d-s)
    res=h*(value(L,d+h)-value(L,d-h))/2
    expected=-K*res
    neutral=h*(value(B,s+h)-value(B,s-h))/2
    ratio=abs(expected/neutral/K**2-1)
    require(str(n)+' two residue identities in blocks',ratio<mp.mpf('1e-24') and abs(mp.im(expected))<1e-30,
            'K(d-s)',mp.nstr(K,9),'neutral -i Res_theta',mp.nstr(neutral*mp.pi/D.T,12))
    err=abs(observed/expected-1)
    print('parent',n,'t residue multiplying C and inverse C, observed',mp.nstr(observed,13),
          'predicted',mp.nstr(expected,13),'error',mp.nstr(err,5))
    require(str(n)+' absolute sign and normalisation',err<1e-6)

def test(w):
    print('omega',mp.nstr(w,14))
    D=Data(w)
    compare(D,2,*split(D),D.F(D.T-2))
    U=level(D,'U')
    compare(D,1,*U[-2:],scale(D,D.b,D.T-1))
    Y=level(D,'Y')
    compare(D,4,*Y[-2:],scale(D,D.w,D.T-2))
    Z=large(D,U)
    fs=lambda t:scale(D,D.b,t)
    gap=D.T-1
    compare(D,3,*Z[-2:],fs(gap+D.c)*fs(gap)**2*fs(gap-D.c))
if __name__=='__main__':
    for w in couplings():test(w)
