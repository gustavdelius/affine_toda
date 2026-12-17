"""Direct two-sided evaluation at all four points. No projected output is discarded."""
from image import *
from functools import lru_cache
def test(omega):
    print('w',omega)
    D=Data(omega)
    J,W,*_=daughter(D,'U')
    E,Z=build_z(D,J,W)
    ids=group(Z)
    @lru_cache(maxsize=44)
    def mat(t,h):
        return near(D,J,t,h) if h else coefficient(D,J,t)
    def factors(t,h):return tuple(mat(x,h) for x in (t+c,t,t-c))
    for t,wt in zip(points,[z,(8,2,2,0),(6,2,2,2),(6,2,2,2)]):
        orders=[angular(t+j*c) for j in (1,0,0,-1)]
        require('structural count '+str(t),sum(orders)==5,orders)
        H,A,K=factors(t,0)
        def braid(X,H,A,K):
            return cross23(A@cross23(X,H,79)@A.T,K,79)
        wt=np.array(wt)
        weights=[(k,tuple(wt-k)) for k in ids if tuple(wt-k) in ids]
        weights.sort(key=lambda pair:len(ids[pair[0]])*len(ids[pair[1]]))
        choices=[]
        for a,m in weights[:5]:
            i,k=ids[a][0],ids[m][0]
            seed=E[:,i]@E[:,k].T
            raw=braid(seed,H,A,K)
            choices.append((snorm(raw),i,k,seed,raw))
        s,i,k,seed,raw=max(choices,key=lambda v:v[0])
        err=relative(E@(E.conj().T@raw@E.conj())@E.T,raw)
        require('leading column contained, norm',err<2e-6,(int(i),int(k)),s,err)
        diffs=[]
        for mag in ['1e-4','1e-5']:
            pair=[]
            for sign in (-1,1):
                h=sign*mp.mpf(mag)
                pair.append(braid(seed,*factors(t,h)))
            errs=[relative(X,raw) for X in pair]
            diffs.append(errs)
            avg=relative((pair[0]+pair[1])*.5,raw)
            print('  h',mag,'errors -/+, average',*errs,avg)
        ratio=np.array(diffs[0])/diffs[1]
        require('two-sided h^5 limit '+str(t),max(diffs[1])<.002 and avg<2e-6 and np.max(abs(ratio-10))<1,ratio)
if __name__=='__main__':
    for x in reversed(couplings()):test(x)
