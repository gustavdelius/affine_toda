"""Highest weight bases using triangular propagation on the first factor."""
from sectors import *
from hw import weights
from scipy.linalg import svd,qr
from scipy import sparse as sp
from math import prod
def generators(w):
    f=w.f
    E={2:[sp.csr_matrix(row[0]) for row in f.obj.g[1:]]}
    K={i:[f.obj.q**(wt@alpha//2) for alpha in roots[1:]] for i,wt in w.ws.items()}
    for i,a,J in [(1,2,f.J),(4,2,f.K),(3,1,f.L)]:
        E[i]=[]
        for l in range(4):
            B=(kron(E[a][l],eye(len(K[a][l])))+kron(sp.diags(K[a][l]),E[a][l]))@J
            L=J.conj().T@B
            err=sp.linalg.norm(J@L-B)/sp.linalg.norm(B)
            assert err<1.e-8,(i,l,err)
            E[i].append(L)
    return E,K
def tree(i,j,w,E,K,target):
    A,B=pack(w.ws[i]),pack(w.ws[j])
    # Keep rows also for u with missing target-u. Some give extra constraints.
    ut=sorted(A,key=lambda z:-np.dot(z,np.array([17,6,3,1])))
    def block(M,to,src):
        return M[to,:][:,src].toarray()
    sizes=[]
    empty=np.array([],dtype=int)
    info={}
    d=0
    for x in ut:
        y=tuple(target-np.array(x))
        I,J=A[x],B.get(y,empty)
        r=len(I);s=len(J)
        up=[];mats=[]
        for l,alpha in enumerate(roots[1:]):
            a=tuple(alpha+x)
            if a not in A:continue
            mats.append(block(E[i][l],A[a],I))
            if s and len(info[a][0]):
                assert len(B[tuple(y-alpha)])==len(info[a][0])
                up.append((a,K[i][l][A[a][0]],block(E[j][l],J,info[a][0])))
            else:up.append((a,None,None))
        M=np.vstack(mats) if mats else np.zeros((0,r),complex)
        if M.shape[0]:
            U,L,V=svd(M,full_matrices=True)
            rank=int(sum(L>1.e-8))
            assert np.all((L<1.e-9)|(L>1.e-6))
            pinv=(V[:rank,:].conj().T/L[:rank])@U[:,:rank].conj().T
            null=V[rank:,:].conj().T
        else:
            null=np.eye(r,dtype=complex)
            pinv=np.zeros((r,0),complex)
        info[x]=(J,M,pinv,null,d,up)
        d+=s*null.shape[1]
    return d,A,B,info
def kernel(i,j,w,E,K,target,verbose=False):
    t0=time.perf_counter()
    d,A,B,info=tree(i,j,w,E,K,target)
    work={};gram=np.zeros((d,d),complex)
    cols=0
    if verbose:print('seeds',d,'time',time.perf_counter()-t0,flush=True)
    for x,(J,M,pinv,null,begin,up) in info.items():
        r,s=len(A[x]),len(J)
        if s==0:continue
        b=np.zeros((M.shape[0],s,d),complex)
        pos=0
        for a,Kc,N in up:
            m=len(A[a])
            if N is not None:
                b[pos:pos+m]=-Kc*(N@work[a])
            pos+=m
        b=b.reshape(-1,s*d)
        X=(pinv@b).reshape(r,s,d)
        loss=(M@X.reshape(r,-1)-b).reshape(-1,d)
        if loss.size and np.max(abs(loss))>1.e-11:gram+=loss.conj().T@loss
        end=begin+null.shape[1]*s
        if end>begin:X[:,:,begin:end]=np.kron(null,np.eye(s)).reshape(r,s,-1)
        # Targets (x,y+alpha) also constrain X when x-alpha is absent.
        for l,alpha in enumerate(roots[1:]):
            if tuple(x-alpha) not in A and tuple(target+alpha-np.array(x)) in B:
                to=B[tuple(target+alpha-np.array(x))]
                N=E[j][l][to,:][:,J].toarray()
                Bx=(N@X).reshape(-1,d)
                gram+=Bx.conj().T@Bx
        work[x]=X
        cols+=r*s
    ev,V=np.linalg.eigh(gram)
    assert ev[0]>=-1.e-9*max(ev[-1],1)
    cut=max(1.e-14,ev[-1]*1.e-10)
    n=int(sum(ev<cut))
    gap=(np.max(abs(ev[:n]),initial=0), ev[n] if n<d else np.inf)
    base=V[:,:n]
    if verbose:print('highest',n,'split',gap,'time',time.perf_counter()-t0,flush=True)
    # Column order agrees with embed in sectors.py.
    Z=np.vstack([work.pop(x).reshape(-1,d)@base for x in A if x in work])
    assert Z.shape==(cols,n)
    if n:
        Z,R=qr(Z,mode='economic',overwrite_a=True)
        assert min(abs(R.diagonal()))>1.e-7
    return Z,d,gap
def checkpair(w,E,K,pair,i0):
    i,j=map(' UVZY'.index,pair)
    table=listweights(w,pair)
    hw=weights(w,pair)
    for n in i0:
        m,size,key,*v=table[n]
        print('run',pair,key,m,'want',hw[key][0],flush=True)
        d,A,B,info=tree(i,j,w,E,K,key)
        print('free',d,'MB',round(d*m*16/1e6),flush=True)
        if m*d<1.e7:
            Z,d,gap=kernel(i,j,w,E,K,key,True)
            assert Z.shape[1]==hw[key][0],(Z.shape,hw[key])
if __name__=='__main__':
    w=Witness(3+np.sqrt(2)/50)
    E,K=generators(w)
    checkpair(w,E,K,'ZY',[18])
    checkpair(w,E,K,'ZZ',[12,18,22,24,25,26,27,28])
