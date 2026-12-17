"""Numerical affine test on the actual Laurent images at the three G contacts."""
import numpy as np
from scipy.linalg import svd,eigh,svdvals,norm
from scipy.sparse import csr_matrix
from triality import experiment
k=np.kron

def reps(w,data,J):
    H,E,F,logq=data
    def vector(t):
        res=[]
        for i,r in enumerate([3,1,1]):
            K=np.diag(np.exp(logq*r*H[i]/2))
            a=1 if i else np.exp(2j*np.pi*t)
            res.extend([(a*E[i],K),(F[i]/a,K)])
        return res+[(np.diag(10*H[1]+H[2]),np.eye(8))]
    def joint(B,C):
        return [(k(g,L)+k(np.linalg.inv(K),h),k(K,L)) for (g,K),(h,L) in zip(B,C)]
    def mod(name,t):
        if name=='V':return vector(t)
        B=joint(vector(t-w/2),vector(t+w/2))
        U=J.conj().T
        out=[(U@g@J,U@K@J) for g,K in B]
        assert max(norm(g@J-J@r) for (g,K),(r,L) in zip(B,out))<1e-8
        return out
    return mod,joint

def identify(w,data,J,coef,low,high,t,pred):
    mod,joint=reps(w,data,J)
    actual=joint(mod(low,0),mod(high,t))
    ideal=None
    for name,d,l in pred:
        module=mod(name,d*w/2+l/6)
        ideal=module if ideal is None else joint(ideal,module)
    def sparse(B):
        return [csr_matrix(np.where(abs(g)>1e-12,g,0)) for g,K in B[:-1]]
    A,B=sparse(ideal),sparse(actual)
    n=A[0].shape[0]
    image,s,_=svd(coef,full_matrices=False)
    assert s[n-1]>1e-5*s[0] and s[n]<1e-7*s[0]
    image=image[:,:n]
    return transport(A,B,ideal[-1][0],image.conj().T@actual[-1][0]@image,image,low+high,pred)

def transport(A,B,H,G,image,title,pred):
    n=H.shape[0]
    target=eigh(H)
    vals,top=eigh(G)
    assert min(vals[-1]-vals[-2],target[0][-1]-target[0][-2])>.5
    Q=target[1][:,-1:]
    X=image@top[:,-1:]
    start=0
    while Q.shape[1]<n:
        U=np.hstack([a@Q[:,start:] for a in A])
        V=np.hstack([b@X[:,start:] for b in B])
        for _ in range(2):
            R=Q.conj().T@U
            U-=Q@R
            V-=X@R
        L,s,W=svd(U,full_matrices=False)
        m=np.sum(s>1e-7)
        assert m>0 and Q.shape[1]+m<=n
        start=Q.shape[1]
        Q=np.hstack([Q,L[:,:m]])
        X=np.hstack([X,(V@W[:m].conj().T)/s[:m]])
    Z=X@Q.conj().T
    err=max(norm(b@Z-Z@a)/norm(Z) for a,b in zip(A,B))
    fit=norm(Z-image@(image.conj().T@Z))/norm(Z)
    bad=norm(B[0]@Z-np.exp(2j*np.pi/11)*Z@A[0])/norm(Z)
    sigma=svdvals(Z)
    cond=sigma[0]/sigma[-1]
    ok=max(err,fit)<1.e-6 and bad>.05 and cond<1.e6
    print('PASS' if ok else 'FAIL','affine',title,pred,'residual',err,
          'image',fit,'shifted',bad,'condition',cond,flush=True)
    assert ok
    return Z
if __name__=='__main__':
    for w in [np.sqrt(17),np.sqrt(23)]:experiment(w,True)
