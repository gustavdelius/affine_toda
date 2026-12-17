"""UU and YY from a V fusion embedding. Resolve the two simultaneous VV contacts."""
from common import *
from vector import maps
from scattering import induced

def Rjet(D,t=None):
    # First Taylor coefficients of R(t+h), or h R(T-k+h) at a singlet contact.
    b=D.B
    tau=2j*np.pi
    pole=t is None
    x=b.roots[-1] if pole else np.exp(tau*float(t))
    roots=b.roots[:-1] if pole else b.roots
    den=np.prod(x-roots)*(x*tau if pole else 1)
    logder=sum(tau*x/(x-r) for r in roots)+(tau/2 if pole else 0)
    v=x**np.arange(5)/den
    def apply(c):
        return sp.csr_matrix(b.full({k:np.einsum('i,iab->ab',c,q) for k,q in b.poly.items()}))
    return apply(v),apply(v*(tau*np.arange(5)-logder))

def left(J,lo,hi,n=27,audit=True):
    eye=sp.eye(n)
    src=kron(J,eye)
    dst=kron(eye,J)
    A=kron(lo,eye)@(kron(eye,hi)@src)
    B=dst.conj().T@A
    err=relative(dst@B,A) if audit else 0.
    return B.tocsr(),err

def right(J,A,B,n):
    # D x D -> (D x P x P) -> (P x P x D) -> D x D.
    eye=sp.eye(n)
    src=kron(sp.eye(J.shape[1]),J)
    dst=kron(J,sp.eye(J.shape[1]))
    X=kron(eye,B)@(kron(A,eye)@src)
    M=(dst.conj().T@X).tocsr()
    return M,relative(dst@M,X)

def daughter(D,kind):
    i=1 if kind=='U' else 0
    B=D.B
    J,W=sparse_blocks(sp.csr_matrix(B.full(B.numer(B.roots[i]))),B.W)
    assert len(W)==(79 if i else 378)
    return J,W,D.A[i],D.T-(1 if i else 2)

def jets(D,p,J):
    # A(h) = R_DV(T-k+p/2+h) formed without scalar factors.
    # B(h) = R_DV(T-k-p/2+h). Its leading factor is on the first crossing.
    L,L1=Rjet(D)
    H,H1=Rjet(D,D.T+p)
    R,_=Rjet(D,D.T-p)
    src=kron(J,I);dst=kron(I,J)
    M=kron(I,H)@src
    N=kron(I,H1)@src
    el=kron(L,I)
    C=el@M
    A=kron(L1,I)@M+el@N
    B=kron(R,I)@(kron(I,L)@src)
    A0=(dst.conj().T@A).tocsr()
    B0=(dst.conj().T@B).tocsr()
    err=[sp.linalg.norm(C)/sp.linalg.norm(A),relative(dst@A0,A),relative(dst@B0,B)]
    require('first contact vanishes on the embedding, finite part and second residue in image',
            max(err)<1e-8,*err)
    return A0,B0

def scale(D,p,t):
    return D.F(t+p)*D.F(t)**2*D.F(t-p)

def u_test(w):
    print('omega',mp.nstr(w,14))
    D=Data(w)
    J,W,p,gap=daughter(D,'U')
    G=induced(D.B,J.toarray(),float(p))
    roots=np.array([[-2,0,0,0],[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]])
    generators=[(G[2*i][2],G[2*i+1][2],sp.diags(D.B.q**(W@r//2))) for i,r in enumerate(roots)]
    cup=copair(generators,W,float(gap))
    cap=copair(generators,W,float(gap),True)
    A,B=jets(D,p,J)
    L,leak=right(J,A,B,27)
    ids=blocks(W)
    sv=np.sort(np.hstack([svd(L[u][:,u].toarray(),compute_uv=False) for u in ids.values()]))[::-1]
    coef=np.vdot(cup,L@cap.conj())
    target=sp.csr_matrix(cup[:,None])@sp.csr_matrix(cap[None,:])*coef
    fit=relative(L,target)
    require('UU all 6241 directions, rank-one affine singlet',max(fit,leak,sv[1]/sv[0])<1e-8,
            's2/s1',sv[1]/sv[0],'fit',fit,'leak',leak,'weights',len(ids))
    scalar0=scale(D,p,gap)
    print('UU bare scalar product, physical s1, t residue trace',mp.nstr(scalar0,10),
          float(abs(scalar0))*sv[0],L.diagonal().sum()*complex(scalar0))
    errors=[]
    for mag in ('1e-4','1e-5','1e-6'):
        pair=[]
        for sign in (-1,1):
            h=sign*mp.mpf(mag)
            X=D.Vscaled(float(h))
            Ah,e1=left(J,X/float(h),D.R(gap+p+h))
            Bh,e2=left(J,D.R(gap-p+h),X)
            M,e3=right(J,Ah,Bh,27)
            pair.append(M*complex(scale(D,p,gap+h)/scalar0))
            errors.append(relative(pair[-1],L))
        print('UU h',mag,'relative errors -/+, even average',*errors[-2:],relative((pair[0]+pair[1])*.5,L),
              'embedding residuals',e1,e2,e3)
    require('UU two-sided simple pole after restriction',
            max(errors[-2:])<1e-3 and all(8<errors[k]/errors[k+2]<12 for k in range(4)))
    # Use the derived left singular vector, reconstructed in weight zero.
    zero=ids[(0,0,0,0)]
    state=svd(L[zero][:,zero].toarray())[0][:,0]
    C=sp.csr_matrix((state,(zero,np.zeros(len(zero),int))),shape=(79**2,1))
    d=gap/2
    for t in samples():
        factors=[]
        for x in (t-d,t+d):
            R,leak=left(J,D.R(x-p/2),D.R(x+p/2))
            assert leak<1e-8
            factors.append(R*complex(D.F(x+p/2)*D.F(x-p/2)))
        found,basis=maps(C,79,*factors)
        # The direct amplitude from the 27 leg and the independent compressed ends.
        predicted=D.K(t+p/2)*D.K(t-p/2)
        u=(D.T-mp.mpf('.5'))/2
        first=lambda x:mp.fprod(P(y-u,x,D.T) for y in (5*w/2+mp.mpf('.75'),9*w/2+mp.mpf('1.25')))
        target=first(t+mp.mpf('.25'))*first(t-mp.mpf('.25'))
        ref=relative(found,basis*complex(target))
        wrong=abs(predicted/first(t)-1)
        require('U2 x V full map incl. phase',ref<2e-8 and abs(predicted/target-1)<1e-38 and wrong>1e-6,
                mp.nstr(t,6),ref,'level-1 error',mp.nstr(wrong,6))
if __name__=='__main__':
    for w in couplings():u_test(w)
