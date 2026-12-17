"""Compute selected weight blocks of the full four-elementary-braid product."""
from f4sector import *
from scipy.sparse import csr_matrix,block_diag
from scipy.linalg.lapack import zgeqrf
from functools import lru_cache
from numpy import asarray as arr
def embed(a,b,Ja,Jb,colsA,colsB,rowsA,rowsB,v):
    mats=[];coords=[]
    for p,c in colsA.items():
        q=tuple(x-y for x,y in zip(v,p))
        if q not in colsB:continue
        l=rowsA[p];r=rowsB[q]
        mats.append(kron(Ja[l,:][:,c],Jb[r,:][:,colsB[q]]))
        coords.append(np.column_stack([np.repeat(l//a,len(r)),np.repeat(l%a,len(r)),np.tile(r//b,len(l)),np.tile(r%b,len(l))]))
    return block_diag(mats,format='csr'),np.vstack(coords)
def cross(M,x,y,basis,where):
    # Gather the weight-preserving columns of M, for a fixed spectator state.
    mat=M.tocsc(copy=True)
    pos=basis[:,where]*y+basis[:,where+1]
    cut=mat[:,pos].tocoo()
    c=basis[cut.col].copy()
    c[:,where]=cut.row//x
    c[:,where+1]=cut.row%x
    key=(c @ np.array([128**3,128**2,128,1],dtype=np.int64))
    _,first,indices=np.unique(key,return_index=True,return_inverse=True)
    return csr_matrix((cut.data,(indices.ravel(),cut.col)),shape=(len(first),len(basis))),c[first]
def pieces(w,pair,order):
    i,j=map(' UVZY'.index,pair)
    A,u=w.pieces[i];B,v=w.pieces[j]
    t=w.val({'ZY':[(6,2),(22,6)],'ZZ':[(4,2)],'YY':[(4,0)]}[pair][order])
    a,b=len(w.ws[A]),len(w.ws[B])
    p,q=pack(w.ws[i]),pack(w.ws[j])
    s,r=pack(pairs(w.ws[A],w.ws[A])),pack(pairs(w.ws[B],w.ws[B]))
    Ja,Jb=w.basis[i],w.basis[j]
    def num(d):
        z=w.num(A,B,d).tocsr()
        return z / np.max(abs(z.data))
    T1,T2,T3,T4=num(t+u+v),num(t-u+v),num(t+u-v),num(t-u-v)
    def matrices(key):
        I,basis=embed(a,b,Ja,Jb,p,q,s,r,key)
        A1,L=cross(T1,a,b,basis,1)
        A2,L=cross(T2,a,b,L,0)
        O,other=embed(b,a,Jb,Ja,q,p,r,s,key)
        A4,R=cross(T4.conj().T,b,a,other,1)
        A3,R=cross(T3.conj().T,b,a,R,2)
        if not np.array_equal(R,L):
            mul=np.array([128**3,128**2,128,1],dtype=np.int64)
            _,lidx,ridx=np.intersect1d(L@mul,R@mul,assume_unique=True,return_indices=True)
            A2=A2[lidx,:];A3=A3[ridx,:]
        return I,A1,A2,A3,A4,O
    return matrices
def test(w,pair,order,selected):
    table=listweights(w,pair)
    print('testing',pair,order,'indices',selected,flush=True)
    build=pieces(w,pair,order)
    for z in selected:
        start=time.perf_counter()
        n,n2,key,*preds=table[z]
        want=preds[order]
        I,A1,A2,A3,A4,O=build(key)
        assert I.shape[0]<=n2 and I.shape[1]==n and O.shape[1]==n
        # Skip formation of the n^2 output for an expected very small rank
        # ONLY in a separate optional sketch. The runs here compute full blocks.
        F=A2@(A1@I)
        G=A3@(A4@O)
        del I,O,A1,A2,A3,A4
        print('built',z,n,n2,'nnz',F.nnz,G.nnz,'time',round(time.perf_counter()-start,3),flush=True)
        if n<=3500:
            mat=(G.conj().T@F).toarray(order='F')
        else:
            # Split contracted rows into slices to control peak sparse allocation
            mat=np.empty((n,n),dtype=complex,order='F')
            F=F.tocsc()
            W=G.conj().T.tocsr()
            for j in range(0,n,512):mat[:,j:j+512]=(W@F[:,j:j+512]).toarray()
        del F,G
        if n<=450:
            values=svdvals(mat,overwrite_a=True)
        else:
            rng=np.random.default_rng(1729)
            mat*=np.exp(2j*np.pi*rng.random(n))
            mat=fft(mat,axis=1,overwrite_x=True,norm='ortho',workers=1)
            y,tau,wk,info=zgeqrf(mat,lwork=64*n,overwrite_a=True)
            assert not info
            values=np.maximum.accumulate([np.max(abs(y[u,u:])) for u in range(n-1,-1,-1)])[::-1]
            del y
        del mat
        peak=values[0]
        lo=values[want-1] if want else 1.
        hi=values[want] if want<len(values) else 0
        print('RESULT',pair,order,z,n,key,'target',want,'peak %.2e min %.2e max %.2e time %.1f'%(peak,lo,hi,time.perf_counter()-start),flush=True)
if __name__=='__main__':
    w=Witness(3+np.sqrt(2)/50)
    for item in sys.argv[1:] or ['YY:0:0:11','ZY:0:0:12','ZY:1:0:12','ZZ:0:0:15']:
        pair,order,start,stop=item.split(':')
        test(w,pair,int(order),range(int(start),int(stop)))
