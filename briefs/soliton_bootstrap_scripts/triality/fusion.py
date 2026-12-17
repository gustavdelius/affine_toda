"""Fuse the Takacs 8 twice. Use orthonormal vector-space bases only for
extracting images. No assertion that the S-matrix is unitary in these bases."""
from generators import braid, check
import numpy as np
from numpy import kron as k, pi
from scipy.linalg import svd,svdvals,norm
from scipy.special import gammaln,gammasgn,loggamma
from functools import lru_cache
I=np.eye(8)
B=np.eye(29)
def e(t): return np.exp(2j*pi*t)
def v(t,r):return np.sin(pi*(r+t))/np.sin(pi*(r-t))
def err(x,y):return norm(x-y)/max(norm(y),1e-12)
def rank(M,eps=1e-7):
    s=svdvals(M)
    return int(sum(s>s[0]*eps))
def F(w,t):
    # Takacs (4.6),(4.7), directly as printed, Richardson extrapolation.
    T=3*w+1
    plus=[1,2*T,T/3,1+5*T/3,1/3+2*T/3,2/3+4*T/3,1/3+T/3,2/3+5*T/3]
    minus=[1+T,T,4*T/3,1+2*T/3,2/3+T/3,1/3+5*T/3,2/3+2*T/3,1/3+4*T/3]
    base=np.r_[plus,minus][:,None]+np.arange(320)*2*T
    dif=loggamma(base-complex(t))-loggamma(base+complex(t))
    L=(dif[:8]-dif[8:]).sum(axis=0).cumsum()[np.array([10,20,40,80,160,320])-1]
    for j in range(1,6):L=(2**j*L[1:]-L[:-1])/(2**j-1)
    return np.exp(L[0])

def image(R):return svd(R)[0][:,:rank(R)]
def apply(G,X,axis):
    # On two consecutive legs, with known output dimensions inferred by caller
    shp=X.shape
    Z=X.reshape(np.prod(shp[:axis],dtype=int),G.shape[1],-1)
    return G@Z

def through(R,t,d,J,n,side):
    # n-dimensional spectator X. J: W -> V V, offsets (-d,d).
    # side='r': X W -> W X. side='l': W X -> X W.
    m=J.shape[1]
    M=R(t+d)
    N=R(t-d)
    if side=='r':
        Y=apply(M,k(np.eye(n),J).reshape(n,8,8,-1),0).reshape(8,n,8,-1)
        Y=apply(N,Y,1).reshape(64,n,-1)
        Z=(J.conj().T @ Y.reshape(64,-1)).reshape(m,n,-1)
        proj=(J@Z.reshape(m,-1)).reshape(Y.shape)
    else:
        Y=apply(M,k(J,np.eye(n)).reshape(8,8,n,-1),1).reshape(8,n,8,-1)
        Y=apply(N,Y,0).reshape(n,64,-1)
        Z=J.conj().T@Y
        proj=J@Z
    return Z.reshape(n*m,n*m),err(proj,Y)
def induced(t,J,H,E,G,logq):
    # generators on the image at (-t/2,t/2)
    ops=[]
    for i,r in enumerate([3,1,1]):
        K=np.diag(np.exp(logq*r*H[i]/2))
        for M,s in [(E[i],1),(G[i],-1)]:
            a=e(-s*t/2) if i==0 else 1
            Z=(a*k(M,K)+k(np.linalg.inv(K),M)/a)@J
            D=J.conj().T@Z
            assert err(J@D,Z)<1e-9
            ops.append(D)
    return ops
def transport(ops,seed,delta):
    # evaluation shift, propagate an eigenvector through the module
    U=np.array(seed,dtype=complex).reshape(-1,1)
    U/=norm(U)
    V=U.copy()
    phases=[e(delta),e(-delta),1,1,1,1]
    while U.shape[1]<U.shape[0]:
        d=U.shape[1]
        for M,x in zip(ops,phases):
            for j in range(d):
                u=M@U[:,j]
                z=x*M@V[:,j]
                a=U.conj().T@u
                u-=U@a
                z-=V@a
                if norm(u)>1e-7:
                    U=np.column_stack([U,u/norm(u)])
                    V=np.column_stack([V,z/norm(u)])
        assert U.shape[1]>d
    L=V@U.conj().T
    error=max(err(L@M,x*M@L) for M,x in zip(ops,phases))
    return L,error
class Model:
    def __init__(self,w):
        self.w=w
        self.T=T=3*w+1
        self.c=2*T/3
        self.P=2*w+1/3
        self.d=w/2
        self.s=(T-1/3)/2
        self.l=(T-1)/2
        self.h=pi/T
        R,H,E,G,logq=braid(w)
        self.raw=R
        # multiply by denominator and interpolate the degree-four polynomial
        roots=e(np.array([w,self.P,self.c,T]))
        def den(t):return np.prod(e(t)-roots)
        args=np.arange(5)/5+.13j
        coeff=np.linalg.solve(np.vander(e(args),5,increasing=True),
                np.array([den(t)*R(t).ravel() for t in args])).reshape(5,64,64)
        @lru_cache(None)
        def fast(t):
            return np.einsum('i,ijk->jk',e(t)**np.arange(5),coeff)/den(t)
        self.R=fast
        check("interpolation",err(fast(.231-.09j),R(.231-.09j))<1e-10)
        self.J=J=image(R(w,True))
        self.C=image(R(self.c,True))
        self.Q=image(R(self.P,True))
        self.top=top=J.conj().T[:,1].copy()
        self.top/=norm(top)
        ops=induced(w,J,H,E,G,logq)
        self.U,loss=transport(ops,top,1/3)
        check("third step on A",loss<1.e-8 and err(np.linalg.matrix_power(self.U,3),B)<1.e-8,loss)
    def va(self,t):return through(self.R,t,self.d,self.J,8,'r')[0]
    def av(self,t):return through(self.R,t,self.d,self.J,8,'l')[0]
    def aa(self,t):return through(self.va,t,self.d,self.J,29,'l')[0]
    def K(self,i,j,t):
        # i=1 from A, i=2 from V. Compressed endpoints.
        w=self.w
        a=1/3 if i==1 else 1
        V=[w,self.P,self.c,self.T]
        mixed=[1.5*w+2/3,2.5*w+1]
        ends={(1,1):[w+2/3,self.c,2*w+1,self.T],(1,2):mixed,
             (2,1):[u-d for u in mixed for d in [0,1/3,2/3]],(2,2):V}
        return np.prod([(np.sin(self.h*t)+np.sin(self.h*(r-(self.T-a)/2)))/
                        (np.sin(self.h*t)-np.sin(self.h*(r-(self.T-a)/2))) for r in ends[i,j]])
    def F(self,t):return F(self.w,t)
    def vaF(self,t):return self.F(t+self.d)*self.F(t-self.d)
    def aaF(self,t):return self.vaF(t+self.d)*self.vaF(t-self.d)
    def S(self,t):return self.F(t)*self.R(t)
    def VA(self,t):return self.vaF(t)*self.va(t)
    def AV(self,t):return self.vaF(t)*self.av(t)
    def AA(self,t):return self.aaF(t)*self.aa(t)
