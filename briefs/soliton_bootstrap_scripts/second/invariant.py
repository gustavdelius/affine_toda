"""Exact 27-dimensional bilinear form. q is an indeterminate, x=exp(2 pi i T)=-q^(-12)."""
from itertools import product
import sympy as s
from common import Data,require,np,sp,mp,couplings,relative
from nested import split,outer

q=s.Symbol('q',nonzero=True)
x=-q**-12
roots=[(-2,0,0,0),(0,2,-2,0),(0,0,2,-2),(0,0,0,2),(1,-1,-1,-1)]
def dot(a,b):return sum(i*j for i,j in zip(a,b))//2
def neg(a):return tuple(-i for i in a)
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def equal(A):return all(s.cancel(v)==0 for v in A.todok().values())

def invariant():
    W=[tuple(int(i==j)*k for j in range(4)) for k in (2,-2) for i in range(4)]+list(product([1,-1],repeat=4))
    pos={a:k for k,a in enumerate(W)}
    edges=[(v,i,add(v,a)) for v in W for i,a in enumerate(roots) if add(v,a) in pos]
    # E fixes all 24 coefficients up to the highest one.
    c={W[0]:s.S.One}
    for _ in range(24):
        for v,i,u in edges:
            f=-(1/x if i==0 else 1)*q**(-dot(u,roots[i]))
            if v in c:c.setdefault(u,s.cancel(c[v]*f))
            if u in c:c.setdefault(v,s.cancel(c[u]/f))
    assert len(c)==24
    I=[0,3,4]
    D=q+1/q
    G=s.Matrix([[D,0,1],[0,D,1],[1,1,D]])
    diag=s.diag(*[(x if i==0 else 1)*c[roots[i]] for i in I])
    B=(-q**2*G.inv()*diag).applyfunc(s.cancel)
    C=s.zeros(27)
    for u in W:C[pos[u],pos[neg(u)]]=c[u]
    C[24:,24:]=B
    assert s.factor(G.det()-D*(D**2-2))==0 and s.cancel(B.det())!=0
    print('z coupling determinant',s.factor(G.det()),'C_zero determinant',s.factor(B.det()))
    print('c_a x^delta for i=0,3,4',list(diag.diagonal()))
    # Check all E,F,K equations on each tensor slot directly, including the
    # incoming functional solved by the inverse of the bilinear form.
    M=C.inv().applyfunc(s.cancel)
    for i,a in enumerate(roots):
        E,F=s.zeros(27),s.zeros(27)
        K=s.diag(*[q**dot(a,u) for u in W],1,1,1)
        for H,r in ((E,a),(F,neg(a))):
            for j,u in enumerate(W):
                v=add(u,r)
                if v in pos:H[pos[v],j]=1
                if not any(v):H[24+I.index(i),j]=1
            if i in I:H[pos[r],24:]=G[I.index(i),:]
        y=x if i==0 else 1
        assert equal(E*C/y+K*C*E.T)
        assert equal(y*F*C*K.inv()+C*F.T)
        assert equal(K*C*K-C)
        assert equal(y*E.T*M+K*M*E)
        assert equal(F.T*M*K.inv()/y+M*F)
        assert equal(K*M*K-M)
    require('all affine cup and cap equations identically over Q(q)',equal(M*C-s.eye(27)))
    return C,M

if __name__=='__main__':
    C,M=invariant()
    for w in couplings():
        D=Data(w)
        def evaluate(X):
            return sp.csr_matrix(np.array(s.lambdify(q,X,'numpy')(D.B.q),dtype=complex))
        X=outer(evaluate(C),evaluate(M))
        R=D.Vscaled(0)
        c=X.conj().multiply(R).sum()/sp.linalg.norm(X)**2
        err=relative(X*c,R)
        require('symbolic line versus leading coefficient '+mp.nstr(w,9),err<1e-9,err,'residue multiplier',c*complex(D.F(D.T-2)))
