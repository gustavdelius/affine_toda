"""f4, 79 against the 2509 kernel. Full surviving rank by signed-permutation sectors."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'quintic'))
from local_maps import Data,daughter,b,c,d,coefficient,near,mp,blocks,snorm
from scipy import sparse as sp
from scipy.linalg import svd,svdvals,norm
import numpy as np
from collections import Counter,defaultdict
from functools import cache

def test(w):
    print('w',w,flush=True)
    D=Data(w)
    J,W,*_=daughter(D,'U')
    W=np.asarray(W,dtype=int)
    rows=blocks(W)
    A=coefficient(D,J,c)
    tol=snorm(A)*1e-10
    kernels={};ks=0;high=[];tail=[]
    for v,ix in rows.items():
        _,s,V=svd(A[ix][:,ix].toarray())
        z=sum(s>tol);ks+=len(ix)-z
        kernels[v]=V[z:].conj().T
        high.extend(s[:z]);tail.extend(s[z:])
    print('kernel',ks,'relative min kept/max zero',min(high)/max(high),max(tail)/max(high))
    assert ks==2509 and min(high)>1.e5*max(tail)
    def zeros(v):
        return tuple(int(a) for a in v)
    ctr=Counter(zeros(v) for v in W)
    sizes=Counter()
    for y,m in ctr.items():
        for z,v in kernels.items():
            sizes[zeros(np.add(y,z))]+=m*v.shape[1]
    reps=Counter()
    for weight,size in sizes.items():
        key=tuple(sorted(map(abs,weight),reverse=True))
        assert sizes[key]==size
        if size:reps[key]+=1
    print('orbits',len(reps),'max sector',max(sizes.values()),'total',sum(sizes.values()),flush=True)
    assert sum(sizes.values())==79*2509
    jet=[]
    # Zero and first Taylor coefficients of h^p UU at the two external contacts.
    r=.004
    for t in [b,d]:
        zero=coefficient(D,J,t)
        f=snorm(zero)
        av=0;first=0
        for z in np.exp(2j*np.pi*(np.arange(10)+.273)/10):
            val=near(D,J,t,mp.mpc(r*z))
            av=av+val*.1;first=first+val*(.1/z)
        err=snorm(av-zero)/f
        print('PASS' if err<1e-7 else 'FAIL','local analytic map',t,err,snorm(first)/f,flush=True)
        assert err<1e-7
        jet.extend([(zero/f).tocsr(),(first/f).tocsr()])
    @cache
    def block(v,k):
        u=rows[v]
        return jet[k][u][:,u].toarray()
    # Coordinates for right-action legs are spectator first then the pair.
    # For left-action legs they are pair then spectator in spectator-major order.
    valid=0;zero_sq=0;lead_sq=0;err_sq=0;mx=0;mn=1;mx0=0
    rng=np.random.default_rng(455)
    measured=[]
    for weight in sorted(reps,key=sizes.get):
        size=sizes[weight]
        right=[];left=[];K=[];pieces=[]
        for j,x in enumerate(W):
            v=zeros(np.subtract(weight,x))
            if v not in rows:continue
            u=rows[v]
            right.extend(j*79**2+u)
            left.extend(u*79+j)
            K.append(kernels[v])
            pieces.append(v)
        # Build pair actions by retrieving dense blocks on demand.
        def action(k):
            return sp.block_diag([sp.csr_matrix(block(v,k)) for v in pieces],format='csr')
        perm=np.argsort(right)[np.argsort(np.argsort(left))]
        assert np.array_equal(np.array(right)[perm],left)
        # The input K acts on the left pair. Move to the right coordinates.
        E=sp.block_diag([sp.csr_matrix(m) for m in K],format='csr')
        E.eliminate_zeros()
        In=E[np.argsort(perm)]
        # The last crossing returns left coordinates. Its spectator is
        # the last leg. Restore the RIGHT pair kernel in those coordinates.
        Exit=E[perm]
        Out=Exit.conj().T.tocsr()
        assert np.array_equal(np.array(left)[np.argsort(perm)],right)
        A0=action(0);A1=action(1);D0=action(2);D1=action(3)
        # Convert the intermediate result to left coordinates.
        R=(A0@In)[perm]
        raw0=D0@R
        raw=D1@R+D0@((A1@In)[perm])
        z=Out@raw
        z.eliminate_zeros()
        loss=snorm(raw0);gain=snorm(raw);leak=snorm(raw-Exit@z)
        if weight==(0,0,0,0):
            # Keep one test vector for independent real displacements.
            seed=rng.normal(size=(size,1))+1j*rng.normal(size=(size,1))
            expected=raw@seed
            testcols=In@seed
            testpieces=pieces;testperm=perm
        zero_sq+=loss**2;lead_sq+=gain**2;err_sq+=leak**2
        assert z.shape==(size,size)
        del raw0,raw,R,In,Out,Exit,E,A0,A1,D0,D1
        s=svdvals(z.toarray())
        measured.append((weight,reps[weight],s))
        mx=max(mx,s[0])
        print('sector',weight,'dim',size,'mult',reps[weight],'largest',s[0],flush=True)
    for weight,mult,s in measured:
        rank=sum(s>mx*1e-7)
        if rank:mn=min(mn,s[rank-1]/mx)
        if rank<len(s):mx0=max(mx0,s[rank]/mx)
        valid+=rank*mult
        print('rank',weight,rank,'x',mult)
    print('rank total',valid,'gap',mn,mx0,'forbidden,leak',np.sqrt(zero_sq/lead_sq),np.sqrt(err_sq/lead_sq))
    assert valid==40911 and mn>100*mx0 and max(zero_sq,err_sq)<1.e-10*lead_sq
    print('PASS double pole after projecting 79 x 2509',flush=True)
    # Test the second-order power on actual off-pole values in the zero sector.
    fb=snorm(coefficient(D,J,b,False));fd=snorm(coefficient(D,J,d,False))
    def sample(h):
        def restricted(t,f):
            U=near(D,J,t,mp.mpf(h)).tocsr()
            return sp.block_diag([U[rows[v]][:,rows[v]]/f for v in testpieces],format='csr')
        P=restricted(b,fb);Q=restricted(d,fd)
        return (Q@(P@testcols)[testperm])*(r/h)
    errors=[]
    for h in [1.e-3,1.e-4]:
        diff=(sample(h)+sample(-h))/2-expected
        errors.append(norm(diff)/norm(expected))
    print('two sided',errors)
    assert errors[1]<1.e-3 and errors[0]<.05
    print('PASS two-sided scaling')
if __name__=='__main__':
    mp.mp.dps=50
    test(+mp.e if 'e' in sys.argv else mp.sqrt(7))
