"""In addition to period reduction, cancel the involution y -> T-1-y."""
from endpoints import *
def reduced(i,j):
    L,r=reduce0(i,j)
    raw=Counter(L)
    for x in sorted(raw):
        y=sub(sub(T,(0,2)),x)
        if x==y:raw[x]=0
        else:
            k=min(raw[x],raw[y])
            raw[x]-=k
            raw[y]-=k
    return sorted(raw.elements()),r
if __name__=='__main__':
    for i in V:
        for j in V:
            if i<j:continue
            L,r=reduced(i,j)
            print(i,j,L)
            print('PASS' if [x for x,y in L]==den('F4',i,j) else 'FAIL',den('F4',i,j))
