"""All nine coefficients of the cleared 27 spectator identity, at each tested q."""
from common import *

def test(w):
    print('omega',mp.nstr(w,16))
    D=Data(w);b=D.B
    R=D.Vscaled(0)
    ids=b.idx[(0,0,0,0)]
    v=svd(R[ids][:,ids].toarray())[0][:,0]
    cup=sp.csr_matrix((v,(ids,np.zeros(len(ids),int))),shape=(729,1))
    src,dst=kron(cup,I),kron(I,cup)
    N=[sp.csr_matrix(b.full({k:p[i] for k,p in b.poly.items()})) for i in range(5)]
    X=b.roots[-1]
    # z=exp(2 pi i u), u=t-d. The upper crossing has argument u+T-2.
    # D(z)D(Xz)c(-u)/c(u+T) = X^2 D(z) prod(1-a_j z).
    den=np.polynomial.polynomial.polyfromroots(b.roots)
    coeffs=X**2*np.convolve(den,den[::-1])
    for flip in [False,True]:
        pred=src if flip else dst
        right=[(kron(M,I)@dst if flip else kron(I,M)@src)*X**k for k,M in enumerate(N)]
        left=[kron(I,M) if flip else kron(M,I) for M in N]
        residual=[]
        for degree in range(9):
            M=sum(left[degree-j]@right[j] for j in range(5) if 0<=degree-j<=4)
            residual.append(sp.linalg.norm(M-coeffs[degree]*pred)/sp.linalg.norm(pred))
        err=max(residual)/max(abs(coeffs))
        require('cleared identity, nine matrix coefficients, '+('right' if flip else 'left')+' fusion',
                err<1e-9,'max abs',max(residual),'relative to largest coefficient',err)
    # Independent sample of the analytic scalar crossing factor with the
    # unreflected product, to fix the convention in the cleared identity.
    u=samples()[0]-(D.T-2)/2
    z=complex(mp.expjpi(2*u))
    r=np.polynomial.polynomial.polyval(z,coeffs)/(b.den(z)*b.den(X*z))
    err=abs(r*complex(scalar(D.A,u,D.T)*scalar(D.A,u+D.T,D.T))-1)
    require('crossing factor including its constant phase',err<1e-9,err)
if __name__=='__main__':
    for w in couplings():test(w)
