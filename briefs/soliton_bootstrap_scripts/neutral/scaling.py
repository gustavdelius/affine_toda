"""Confirm signed orders by scaling the actual products at an irrational coupling."""
from checks import cds,plus,minus,times,Q,mod
import mpmath as mp
from collections import Counter
mp.mp.dps=80
def rat(u):return mp.mpf(u.numerator)/u.denominator
w=mp.sqrt(17)
for e,labels in [(2,[2,4,3,1]),(3,[2,1])]:
    T=(6 if e==2 else 3)*w+mp.mpf(3)/e
    def angle(a):return rat(a[0])*T+rat(a[1])
    def sine(v):return mp.sin(mp.pi*v/(2*T))
    n=0
    worst=0
    for i,label in enumerate(labels):
        s=Q(1,e if label in (1,3) else 1)
        raw=cds(e,label)
        for m in range(1,8):
            poles=Counter()
            for u,v in raw.items():
                for j in range(1-m,m):
                    poles[mod(plus(u,(0,j*s)))]+=v*(m-abs(j))
            values=[(angle(p),v) for p,v in poles.items() if v]
            def invprod(t):return mp.fprod(sine(t-p)**v for p,v in values)
            q=e if i>0 and labels[i-1] in (2,4) and label in (1,3) else 1
            for z,k in [(rat(s),1+(m>1)),(w+1-rat(s),int(i+1<len(labels))+(min(q,m) if i else 0))]:
                ep=mp.mpf('1e-18')
                ratio=invprod(z+ep)/invprod(z+ep/2)
                err=abs(ratio/2**k-1)
                assert err<mp.mpf('1e-13'),(e,label,m,z,err)
                worst=max(worst,err)
                n+=1
    print('PASS',('F4' if e==2 else 'G2'),n,'scaling ratios, worst relative error',mp.nstr(worst,5))
