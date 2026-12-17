# prp-rsos-kinks (1): all su(3) quantum dimensions d_h>0 at level p-3 iff p' = +-1 mod p.
from math import sin,pi,gcd
bad=0
for p in range(4,14):
  for pp in range(p+1,4*p):
    if gcd(p,pp)!=1: continue
    br=lambda x: sin(pi*pp*x/p)/sin(pi*pp/p)
    ok=all(br(h1+1)*br(h2+1)*br(h1+h2+2)/br(2)>0 for h1 in range(p-2) for h2 in range(p-2) if h1+h2<=p-3)
    bad+= ok!=(pp%p in (1,p-1))
print("PASS" if bad==0 else "FAIL","d_h>0 iff p'=+-1 mod p, p=4..13, mismatches",bad)
