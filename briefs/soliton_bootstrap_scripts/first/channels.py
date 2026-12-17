"""Pole orders and image checks in the U U channel on 79^2 states."""
from collections import defaultdict
import numpy as np
from numpy.linalg import norm,svd
from scipy import sparse as sp
from scattering import image, I, kron, Braid, singlet_U
from tree import check

def pole_indices(b,t):
    # Equal x up to integer shifts.
    return [i for i,r in enumerate(b.ends) if abs(t-r-round(t-r))<1e-8]

def leading_UV(b,J,t):
    # Pure R-matrix. Drop common nonzero scalar coefficients, including
    # the derivative of the denominator on the one singular crossing.
    def matrix(z):
        idx=pole_indices(b,z)
        if not idx:
            return sp.csr_matrix(b.R(z))
        assert len(idx)==1
        return sp.csr_matrix(b.full(b.numer(b.roots[idx[0]])))
    d=b.ends[1]/2
    X=kron(I,matrix(t+d))@kron(J,I)
    X=kron(matrix(t-d),I)@X
    out=kron(I,J)
    A=out.conj().T@X
    assert sp.linalg.norm(out@A-X)/sp.linalg.norm(X)<1e-9
    return A.tocsr()

def test(b):
    J,W=image(b,1)
    cup=singlet_U(b,J,W)
    unit=sp.eye(79)
    src=kron(unit,J)
    dst=kron(J,unit)
    labels=(W[:,None,:]+W[None,:,:]).reshape(-1,4)
    groups=defaultdict(list)
    for k,l in enumerate(labels):
        groups[tuple(l)].append(k)
    d=b.ends[1]/2
    for t,rank in [(b.T-.5,1),(b.w+.5,3732)]:
        contacts=[t+2*d,t,t,t-2*d]
        hits=[pole_indices(b,y) for y in contacts]
        print("UU",t,"constituent t",contacts,"denominator contacts",hits)
        # D_r = g_r/g_(T-1-r) has exponents +/-1 at H arguments
        # 1+r, kT-r and kT+1+r. Noninteger +/-t offsets exclude
        # all Gamma poles except possible integer nonpositive arguments.
        # The terms k>4 all have positive arguments at these contacts.
        for y in contacts:
            for r in b.ends:
                args=[1+r]+[a for k in range(1,5) for a in (k*b.T-r,k*b.T+1+r)]
                for x in args:
                    for z in (x+y,x-y):
                        assert z>1e-8 or abs(z-round(z))>1e-8,(y,r,z)
        check("one denominator hit with finite nonzero scalar factors",sum(map(len,hits))==1)
        A=kron(leading_UV(b,J,t+d),I)
        B=kron(I,leading_UV(b,J,t-d))
        vals=[]
        err=0
        for weight,ids in groups.items():
            out=B@(A@src[:,ids])
            target=dst[:,ids]
            mat=(target.conj().T@out).toarray()
            resid=out-target@sp.csr_matrix(mat)
            err=max(err,sp.linalg.norm(resid))
            u,s,_=svd(mat,full_matrices=False)
            vals.extend(s)
            if rank==1 and not any(weight):
                sub=cup[ids]
                print("singlet line residual",norm(u[:,0]-sub*np.vdot(sub,u[:,0])))
                check("UU residue image is the invariant used for S12",
                      norm(u[:,0]-sub*np.vdot(sub,u[:,0]))<1e-8)
        vals=np.sort(vals)[::-1]
        print("UU scaled leakage",err/vals[0],"rank boundary",vals[rank-1:rank+1]/vals[0])
        check(f"nonzero UU simple pole rank {rank}",
              err<1e-8*vals[0] and vals[rank-1]>1e-7*vals[0] and vals[rank]<1e-8*vals[0])
        del A,B

if __name__=="__main__":
    b=Braid(np.sqrt(7))
    b.interpolate()
    test(b)
