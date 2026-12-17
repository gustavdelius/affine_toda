"""First-wall test using full shifted sine ratios, without the half-divisor."""
import mpmath as mp
from fractions import Fraction as Q
from collections import Counter
mp.mp.dps=85

def test(e,p,w,j):
    s=Q(1,3) if e==3 else Q(1)
    m=(p+1-3*j) if e==3 else ((p+2)//2-j)
    roots=[(1,0),(2,1)] if e==3 else [(1,0),(2,1),(3,1),(3,2),(4,2),(5,3)]
    # A rational pair (u,v) represents (u*w+v) in strip units.
    r,b=(3,Q(1)) if e==3 else (6,Q(3,2))
    T=r*w+mp.mpf(b.numerator)/b.denominator
    powers=Counter()
    # Full blocks for M_12, before antisymmetrization, on both strings.
    for i in range(j):
        for k in range(m):
            a=Q(2*i-j+1,2)+Q(2*k-m+1,2)*s
            for u,v in roots:
                d=int(1/s)
                for l in range(d):
                    y=Q(v+l,e)
                    for h in (-1,1):
                        for g in (-1,1):
                            # block (r+h(z+g*s/2)), in denominator for g=+1
                            c=u+Q(h,2)
                            o=y+h*(1+g*s)/2
                            powers[-c,a-o]+=g
                            powers[c,a+o]-=g
    def evaluate(u,v):
        return (mp.mpf(u.numerator)/u.denominator*w+
                mp.mpf(v.numerator)/v.denominator)
    args=[(evaluate(*key),v) for key,v in powers.items() if v]
    def amplitude(t):
        return mp.fprod(mp.sin(mp.pi*(t+y)/(2*T))**v for y,v in args)
    x=evaluate(-Q(1,2),(j+m*s)/2)
    assert 0<x<1/(2*e)
    # Exact order at x and numerical nearest pole/zero among all sine factors
    assert powers[Q(1,2),-(j+m*s)/2]==-1
    assert abs(amplitude(0)-1)<mp.mpf('1e-65')
    assert abs(min(abs(mp.fmod(y+T,2*T)-T) for y,v in args)-x)<mp.mpf('1e-65')
    eps=mp.mpf("1e-22")
    left=-eps*amplitude(x-eps)
    right=eps*amplitude(x+eps)
    assert abs(left/right-1)<mp.mpf("1e-16") and left<0 and right<0
    return x,mp.pi*(left+right)/(2*T)

for e in (2,3):
    n=0
    for p in ([4,6,8,10,12,14,16] if e==2 else list(range(6,17))):
        w=(mp.sqrt(14) if (e,p)==(2,6) else
           mp.sqrt(17) if (e,p)==(3,12) else
           (p+4-e-mp.sqrt(2)/2)/e)
        values=[]
        for j in range(1,p//e+1):
            x,res=test(e,p,w,j)
            values.append(mp.nstr(res,11));n+=1
        if (e,p) in [(2,6),(3,12)]:
            print('PASS p',p,'w',mp.nstr(w,9),'x',mp.nstr(x,11),'-i Res_theta',values)
    print('PASS e',e,n,'simple poles, zero-rapidity normalization, nearest divisor and sign')
