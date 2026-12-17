"""Compare the shared constituent construction in G2^(1). Independent of book scripts.
Run with OPENBLAS_NUM_THREADS=1 python3 triple.py. Requires numpy and scipy.
Conventions of Takacs hep-th/9702196 (2.8), (3.3), (3.5), (4.4).
"""
import numpy as np
from scipy import sparse
from scipy.linalg import svdvals, svd

I = np.eye(8)
Id = sparse.eye(64)
k = np.kron
pi = np.pi
def check(name, okay, *args):
    print("PASS" if okay else "FAIL", name, *args)
    assert okay

def braid(w):
    # q of Takacs is 1/q of Part VI. Define both half powers consistently.
    T = 3*w + 1
    logq = 1j*pi*(T+2)/3
    q = np.exp(logq)
    d = q + 1/q
    H = np.array([[-1,-1,0,0,0,0,1,1], [1,2,1,0,0,-1,-2,-1],
                  [1,-1,-2,0,0,2,1,-1]])
    def mat(*entries):
        M = np.zeros((8,8), complex)
        for i,j,a in entries:
            M[i-1,j-1] = a
        return M
    # Zero weight basis f1|2>, f2|6> instead of Takacs's orthonormal pair.
    E = [mat((7,1,1),(8,2,1)),
         mat((1,6,1),(3,8,1),(2,4,d),(2,5,1),(4,7,1)),
         mat((1,2,1),(6,4,1),(6,5,d),(5,3,1),(7,8,1))]
    F = [E[0].T,
         mat((6,1,1),(8,3,1),(4,2,1),(7,4,d),(7,5,1)),
         mat((2,1,1),(5,6,1),(3,4,1),(3,5,d),(8,7,1))]
    W = (H[:,:,None] + H[:,None,:]).reshape(3,64)
    keep = np.flatnonzero((W[:,:,None] == W[:,None,:]).all(0))
    def equation(A,B):
        # R A = B R. Only solve for entries that conserve both weights.
        return (sparse.kron(Id,A.T,format="csr") -
                sparse.kron(B,Id,format="csr"))[:,keep]
    const, affine = [], []
    for j,r in enumerate([3,1,1]):
        K = np.diag(np.exp(logq*r*H[j]/2))
        for G in [E[j],F[j]]:
            A = k(G,K)
            B = k(np.linalg.inv(K),G)
            if j:
                const.append(equation(A+B,A+B))
            else:
                affine.append((equation(A,B),equation(B,A)))
    linear = sparse.vstack(const,format="csr")
    lin = linear[np.diff(linear.indptr)>0].toarray()
    _,s,v = svd(lin, full_matrices=False)
    basis = v[-8:].conj().T
    check("finite commutant dimension 8",s[-9]>1e-5 and s[-8]<1e-10)
    (U,V),(C,D) = [(l@basis,r@basis) for l,r in affine]
    def R(t, pole=False):
        x = np.exp(2j*pi*t)
        aff = np.vstack([x*U+V,C+x*D])
        _,s,v = svd(aff, full_matrices=False)
        assert s[-1]<1e-10 and s[-2]>1e-6
        m = np.zeros(4096, complex)
        m[keep] = basis @ v[-1].conj()
        assert (abs(m[0]) < 1e-10) == pole
        return m.reshape(64,64) if pole else m.reshape(64,64)/m[0]
    return R,H,E,F,logq
