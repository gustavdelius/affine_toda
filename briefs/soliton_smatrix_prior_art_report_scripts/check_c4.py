"""Independent C4 Weyl dimension and Casimir checks for hep-th/9509007v2 §4.4."""
from fractions import Fraction
from math import prod

rho=(4,3,2,1)
def check(weight):
    x=tuple(r+sum(j>i for j in weight) for i,r in enumerate(rho))
    dim=prod(Fraction(a,b) for a,b in zip(x,rho))
    dim*=prod(Fraction(x[i]**2-x[j]**2,rho[i]**2-rho[j]**2) for j in range(4) for i in range(j))
    cas=Fraction(sum(a*a-b*b for a,b in zip(x,rho)),2)
    print(weight,'dimension',dim,'Casimir',cas)
    return dim,cas
(a,b,c,d,e,f,g)=((2,2),(1,3),(2,),(4,),(1,1),(),(1,2))
dims,C=map(dict,zip(*[((w,n),(w,v)) for w in [a,b,c,d,e,f,g] for n,v in [check(w)]]))
for w in [g,b]:
    print('middle',w,'total',sum(dims[k] for k in [a,w,c,d,e,f]),'edge labels',
          [(C[i]-C[j])/2 for i,j in [(a,w),(w,c),(a,d),(w,e),(d,e),(d,f)]])
ranks=[sum(dims[k] for k in channels) for channels in [(b,c,e),(c,),(d,e,f),(f,)]]
print('PASS' if ranks==[378,27,79,1] else 'FAIL', 'pole ranks', *ranks)
