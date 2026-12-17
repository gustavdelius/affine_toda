"""A comparison of successive extreme bin selection with full triple products.
Degrees printed are doubled, before top normalization, so all integers."""
from associative import *
q=Ring('D4',4)
x,y,z=[((2,a),)for a in (0,4,2)]
def side(X,Y,Z,left):
 A=q.raw(X,Y)if left else q.raw(Y,Z)
 d=max(max(f)for f in A.values());best=-100
 for U,f in A.items():
    B=q.raw(U,Z)if left else q.raw(X,U)
    h=max(max(g)for g in B.values())
    if max(f)==d:best=max(best,d+h)
    print("left"if left else"right",fmt(U),max(f),h,"total",max(f)+h,'outputs',[fmt(V)for V,g in B.items()if h in g])
 return best
l=side(x,y,z,True);r=side(x,y,z,False)
S=q.triple(x,y,z)
t=max(max(f)for f in S.values())
print("highest",t,[(fmt(U),f[t])for U,f in S.items()if t in f])
assert (l,r,t)==(3,1,3)
print("PASS")
