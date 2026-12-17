import sys
from primitive import Data,Counter,product,mul,add,sub
def chain(P):return list(P.I)[::1 if P.V==1 else -1]
def origins(P):
    y=0,0
    c=chain(P);b={c[0]:y}
    for i,j in zip(c,c[1:]):
        e=P.e
        y=sub(y,(4,0 if P.step[i][1]==8*e else 4*(e-1)))
        b[j]=y
    return b
def matrix(P,ph):
    n=P.e
    for i in chain(P):
        a=[]
        for j in chain(P):
            # find numerator of (1-x^e)K
            z=sub(ph[i],ph[j])
            ans=Counter()
            for term,v in P.tables[i,j].items():
                q,r=divmod(z[0]-term[0],2*P.T[0])
                if r:continue
                y=term[1]+q*2*P.T[1]-z[1];assert y%8==0
                ans[y//8]+=v
            a.append({k:v for k,v in ans.items() if v})
        yield a
if __name__=='__main__':
 for name in ['C4','B4','G2','F4']:
    P=Data(name,True);b=origins(P)
    print(name,b)
    for r in matrix(P,b):print(r)
