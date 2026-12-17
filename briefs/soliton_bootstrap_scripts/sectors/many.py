"""Measure residues on each entire horizontal highest-weight space."""
from complete import *
from stream import pieces
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction
import resource
def dim(key):
    simple=roots[1:]
    basis=set(map(tuple,simple))
    stack=list(basis)
    for v in stack:
        for a in simple:
            u=tuple(v-a*(2*(v@a)//(a@a)))
            if u not in basis:
                basis.add(u);stack.append(u)
    assert len(basis)==48
    rho=np.linalg.solve(simple,np.sum(simple**2,axis=1)/2).round().astype(int)
    positive=[np.array(b) for b in basis if b@rho>0]
    assert len(positive)==24 and np.array_equal(sum(positive),2*rho)
    v=prod(Fraction(int(b@(rho+key)),int(b@rho)) for b in positive)
    assert v.denominator==1
    return int(v)
def closure(Z,i,j,key,w,E,K):
    # Independent check of every E null equation, including missing boundaries
    cols,other=pack(w.ws[i]),pack(w.ws[j])
    pieces={};off=0
    for x,I in cols.items():
        y=tuple(key-np.array(x))
        if y not in other:continue
        J=other[y];n=len(I)*len(J)
        pieces[x]=Z[off:off+n].reshape(len(I),len(J),-1);off+=n
    assert off==len(Z)
    worst=0
    for x,I in cols.items():
        for l,alpha in enumerate(roots[1:]):
            y=tuple(key+alpha-np.array(x))
            if y not in other:continue
            J=other[y]
            z=tuple(x-alpha)
            if z not in pieces and x not in pieces:continue
            test=np.zeros((len(I),len(J),Z.shape[1]),complex)
            if z in pieces:
                test+=(E[i][l][I,:][:,cols[z]]@pieces[z].reshape(len(cols[z]),-1)).reshape(test.shape)
            if x in pieces:
                r=E[j][l][J,:][:,other[tuple(y-alpha)]].toarray()
                test+=K[i][l][I[0]]*(r@pieces[x])
            worst=max(worst,np.max(abs(test)))
    return worst
def solve(w,E,K,pair,ns):
    i,j=map(' UVZY'.index,pair)
    table=listweights(w,pair)
    with redirect_stdout(StringIO()):hw=weights(w,pair)
    # Only use first and third/fourth values, never the auxiliary unprojected
    # multiplicity which would require a larger Weyl support.
    totals=sum(np.array([v[0],*v[2:]])*dim(key) for key,v in hw.items())
    predicted={'ZZ':[3732**2,27*3732*27,378**2,3732,79],'ZY':[3732*378,3732*27,378*27,378],'YY':[378**2,3732,378],'UZ':[79*3732,3732]}[pair]
    assert np.array_equal(totals,predicted)
    print('PASS character totals',pair,totals,flush=True)
    get=[pieces(w,pair,r) for r in range(len(predicted)-1)]
    for n in ns:
        if n>=len(table):continue
        m,aux,key,*p=table[n]
        k0,*k=hw[key][[0]+list(range(2,len(hw[key])))]
        print('starting',pair,n,'weight',key,'full',m,'highest',k0,'target',k,flush=True)
        start=time.perf_counter()
        Z,d,gap=kernel(i,j,w,E,K,key,False)
        assert k0==Z.shape[1],(k0,Z.shape,gap)
        res=closure(Z,i,j,key,w,E,K)
        print('PASS' if res<1.e-8 else 'FAIL','highest basis',pair,n,'nseed',d,'residual %.3g'%res,'elapsed %.1f'%(time.perf_counter()-start),flush=True)
        assert res<1.e-8
        for r,build in enumerate(get):
            I,a,b,c,f,O=build(key)
            assert m==I.shape[1]
            X=Z
            for factor in (I,a,b,c.conj().T,f.conj().T,O.H):
                X=factor@X
            del I,a,b,c,f,O,factor
            sig=svdvals(X,check_finite=True,overwrite_a=True)
            del X
            rank=int(np.sum(sig>1.e-7))
            lo=sig[rank-1] if rank else 1.
            hi=sig[rank] if rank<len(sig) else 0
            valid=rank==k[r] and lo>1.e-6 and hi<1.e-8
            print('PASS' if valid else 'FAIL','RANK',pair,r,n,'dim',dim(key),'got',rank,'want',k[r],'gap %.2e %.2e'%(lo,hi),'elapsed %.2f'%(time.perf_counter()-start),'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
            if not valid:print("inspect",sig[:5],sig[max(k[r]-2,0):k[r]+3])
if __name__=='__main__':
    w=Witness(3+np.sqrt(2)/50)
    E,K=generators(w)
    for arg in sys.argv[1:] or ['YY:10:11','ZZ:12:13','ZY:18:19']:
        pair,x,y=arg.split(':')
        solve(w,E,K,pair,range(int(x),int(y)))
