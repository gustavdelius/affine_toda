"""Recompute the reference orders directly from parent scalar and R orders."""
import csv,ast
from pathlib import Path
T=(24,6); w=3+2**.5/50
L={'V':[(4,0),(12,2),(16,4),T],
   'U':[(4,0),(4,2),(12,2),(12,4),(16,2),(16,4),(24,4),T],
   'M':[(10,1),(10,3),(18,3),(18,5)]}
cases={'YY':[(12,2,2,4),(16,4,2,2)],'UZ':[(14,5,6,3)],
       'ZY':[(10,4,3,2),(14,4,3,2),(18,6,3,2)],
       'ZZ':[(8,4,3,3),(12,4,3,3),(16,6,3,3),(20,6,3,3)]}
dims={'V':27,'U':79,'Y':378,'Z':3732}
def plus(*args):return tuple(map(sum,zip(*args)))
def neg(p):return tuple(-v for v in p)
def diff(p,q):return plus(p,neg(q))
def val(p):return (p[0]*w+p[1])/4
def step(y):return y[0]==0 and y[1]%4==0 and y[1]<=0
def order(p,E):
    norm=sum((p[0]==y[0]) and (p[1]-y[1])%4==0 for y in E)
    one=(0,4)
    # in all the selected contacts parent arguments lie strictly above -T
    # and below 2T. Include all potentially singular Gamma layers.
    assert -val(T)<val(p)<2*val(T)
    scalar=0
    for y in E:
        args=[(1,plus(one,y))]
        for k in (1,2,3):
            t=tuple(z*k for z in T)
            args.extend([((-1)**k,diff(t,y)),((-1)**k,plus(t,one,y))])
        for s,z in args:scalar+=s*(step(plus(z,p))-step(diff(z,p)))
    return norm+scalar
def physical(P,t):
    u=(2,1);v=(2,0)
    a,b,k={'ZZ':(u,u,'U'),'YY':(v,v,'V'),'ZY':(u,v,'M'),'UZ':((0,0),u,'U')}[P]
    return sum(order(plus(t,i,j),L[k]) for i in set([a,neg(a)]) for j in [b,neg(b)])

if __name__ == '__main__':
    with Path('../data/f4_orders.csv').open() as stream:
        rows = list(csv.reader(stream))[1:]
    observed = []
    for pair, contacts in cases.items():
        delta = 4 if pair == 'YY' else 2
        for r,l,_,_ in contacts:
            tower = [physical(pair,(r,l-k*delta)) for k in range(6)]
            observed.append([pair, str(r), str(l), *map(str,tower)])
    assert observed == rows
    print('PASS sixty signed orders by the parent Gamma divisors')
