"""Compute selected weight blocks of the full four-elementary-braid product."""
from f4sector import *
from scipy.sparse import csr_matrix,block_diag
from scipy.linalg.lapack import zgeqrf
from functools import lru_cache
from numpy import asarray as arr
class Embed:
    """Consecutive blocks of Kronecker products acting on column batches."""
    def __init__(self,blocks):
        self.blocks=blocks
        self.shape=tuple(sum(a.shape[k]*b.shape[k] for a,b in blocks) for k in range(2))
    def __matmul__(self,values):
        assert self.shape[1]==values.shape[0]
        h=values.shape[1]
        out=np.empty((self.shape[0],h),dtype=values.dtype)
        start=final=0
        for a,b in self.blocks:
            n,p=a.shape
            m,q=b.shape
            x=values[start:start+p*q].reshape(p,q*h)
            y=(a@x).reshape(n,q,h)
            out[final:final+n*m]=(b@y).reshape(n*m,h)
            start+=p*q;final+=n*m
        return out
    @property
    def H(self):
        return Embed([(a.conj().T,b.conj().T) for a,b in self.blocks])
def embed(a,b,Ja,Jb,colsA,colsB,rowsA,rowsB,v):
    mats=[];coords=[]
    for p,c in colsA.items():
        q=tuple(x-y for x,y in zip(v,p))
        if q not in colsB:continue
        l=rowsA[p];r=rowsB[q]
        mats.append((Ja[l,:][:,c].toarray(),Jb[r,:][:,colsB[q]].toarray()))
        coords.append(np.column_stack([np.repeat(l//a,len(r)),np.repeat(l%a,len(r)),np.tile(r//b,len(l)),np.tile(r%b,len(l))]))
    return Embed(mats),np.vstack(coords)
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
    t=w.val({'ZY':[(10,4),(14,4),(18,6)],'ZZ':[(8,4),(12,4),(16,6),(20,6)],'YY':[(12,2),(16,4)],'UZ':[(14,5)]}[pair][order])
    a,b=len(w.ws[A]),len(w.ws[B])
    p,q=pack(w.ws[i]),pack(w.ws[j])
    s,r=pack(pairs(w.ws[A],w.ws[A])),pack(pairs(w.ws[B],w.ws[B]))
    Ja,Jb=w.basis[i],w.basis[j]
    if pair=="UZ":s=p
    def num(d):
        z=w.num(A,B,d).tocsr()
        return z / np.max(abs(z.data))
    T1,T2,T3,T4=num(t+u+v),num(t-u+v),num(t+u-v),num(t-u-v)
    def matrices(key):
        I,basis=embed(a,b,Ja,Jb,p,q,s,r,key)
        A1,L=cross(T1,a,b,basis,1)
        if pair=="UZ":A2=eye(len(L),format="csr")
        else:A2,L=cross(T2,a,b,L,0)
        O,other=embed(b,a,Jb,Ja,q,p,r,s,key)
        if pair=="UZ":
            # embed: (a,b,0,c) -> (0,a,b,c), all non-dummy indices U
            assert np.all(other[:,2]==0)
            A4,R=cross(T4.conj().T,b,a,other[:,[2,0,1,3]],2)
            A3=eye(len(R),format="csr")
        else:
            A4,R=cross(T4.conj().T,b,a,other,1)
            A3,R=cross(T3.conj().T,b,a,R,2)
        if not np.array_equal(R,L):
            mul=np.array([128**3,128**2,128,1],dtype=np.int64)
            _,lidx,ridx=np.intersect1d(L@mul,R@mul,assume_unique=True,return_indices=True)
            A2=A2[lidx,:];A3=A3[ridx,:]
        return I,A1,A2,A3,A4,O
    return matrices
