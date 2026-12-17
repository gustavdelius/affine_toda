"""Independent fusion from the previous short-root 27. Checked matrix order.
Use OPENBLAS_NUM_THREADS=1 python3 -u fuse.py.
"""
from seed import W, spaces, Intertwiner, scalar, check, np, roots
from scipy import sparse as sp
from collections import defaultdict, Counter
from time import perf_counter
from math import prod
pi=np.pi
eye=lambda d:sp.eye(d,format="csr")
kron=lambda a,b:sp.kron(a,b,format='csr')
def pack(keys):
    D=defaultdict(list)
    for i,k in enumerate(keys):D[tuple(k)].append(i)
    return {k:np.array(l) for k,l in D.items()}
def pairs(ws,vs):
    return (ws[:,None,:]+vs[None,:,:]).reshape(-1,4)
def assemble(blocks,shape):
    r,c,v=[],[],[]
    for row,col,A in blocks:
        r.append(np.repeat(row,len(col)))
        c.append(np.tile(col,len(row)))
        v.append(A.ravel())
    return sp.coo_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c))),shape=shape).tocsr()
def restrict(M,w1,w2):
    a,b=pack(pairs(w1,w2)),pack(pairs(w2,w1))
    return assemble(((b[k],s,M[b[k],:][:,s].toarray()) for k,s in a.items()),M.shape)
def image(M,weights,label,tol=1e-8):
    'SVD in each weight block, global gap, full image with orthonormal columns.'
    blocks=pack(pairs(weights,weights))
    fac=[(k,s,*np.linalg.svd(M[s,:][:,s].toarray(),full_matrices=False)[:2]) for k,s in blocks.items()]
    peak=max(v[0] for k,s,U,v in fac)
    row=[];cols=[];lo=peak;hi=0.
    for k,s,U,v in fac:
        d=int((v>peak*tol).sum())
        if d<len(s):hi=max(hi,v[d])
        if d:
            lo=min(lo,v[d-1])
            row.append((s,np.arange(len(cols),len(cols)+d),U[:,:d]))
            cols.extend([k]*d)
    print(label,'rank',len(cols),'retained min and discarded max relative to peak',lo/peak,hi/peak)
    assert hi/peak < tol/5 and lo/peak > tol*5
    return assemble(row,(M.shape[0],len(cols))),np.array(cols)
def highest(ws):
    k=ws@np.array([17,6,3,1])
    i=np.argmax(k)
    assert np.sum(k==k[i])==1
    return i
def top(M,A,B):
    i,j=highest(A),highest(B)
    return M[j*len(A)+i,i*len(B)+j]
def fuse_left(upper,lower,J,other,test=False):
    # J embeds daughter into (-d,+d). Upper scatters the second through other.
    D=int(np.sqrt(J.shape[0]))
    v=kron(eye(D),upper)@kron(J,eye(other))
    v=kron(lower,eye(D))@v
    P=kron(eye(other),J.conj().T)
    M=P@v
    if test: check('left fusion closure',sp.linalg.norm(P.conj().T@M-v)/sp.linalg.norm(v),3e-7)
    return M
def fuse_right(upper,lower,J,other,test=False):
    D=int(np.sqrt(J.shape[0]))
    v=kron(upper,eye(D))@kron(eye(other),J)
    v=kron(eye(D),lower)@v
    P=kron(J.conj().T,eye(other))
    M=P@v
    if test: check('right fusion closure',sp.linalg.norm(P.conj().T@M-v)/sp.linalg.norm(v),3e-7)
    return M
def phase(t):return np.exp(2j*pi*t)
def v(p,t):return np.sin(pi*(p+t))/np.sin(pi*(p-t))
class Model:
    def __init__(self,w):
        self.obj=o=Intertwiner(w)
        o.interpolate()
        self.a,self.b,_,self.T=o.A
        self.c=w+.5
        self.J,self.U=image(self.R(self.b,True),W,'U')
        self.K,self.Y=image(self.R(self.a,True),W,'Y')
        assert len(self.U)==79 and len(self.Y)==378
    def R(self,t,atpole=False):
        o=self.obj
        x=phase(t)
        if atpole:
            p=o.poles[np.argmin(abs(o.poles-x))]
            assert abs(x-p)<1e-10
            den=2j*pi*p*prod(u for u in p-o.poles if u!=0)
            data=o.R(p,True)
        else:
            den=1
            data=o.R(x)
        return assemble(((s,s,data[k]/den) for k,s in spaces.items()),(729,729))
    def uv(self,t,res=False,test=False,rev=False):
        b=self.b
        g=v(self.a-b/2,t)*v(b/2,t)
        fn=fuse_right if rev else fuse_left
        M=fn(self.R(t+b/2,res),self.R(t-b/2),self.J,27,test)
        if not res:
            A,B=(W,self.U) if rev else (self.U,W)
            if test: check('UV multiplier',abs(top(M,A,B)/g-1))
        return M/g
    def uu(self,t,res=False,test=False):
        M=fuse_right(self.uv(t+self.b/2,res,test),self.uv(t-self.b/2,False,test),self.J,79,test)
        if test and not res:check('UU multiplier',abs(top(M,self.U,self.U)-1))
        return M
    def z(self):
        M=self.uu(self.c,True,True)
        print('UU residue nnz',M.nnz)
        self.L,self.Z=image(M,self.U,'Z')
        print('highest weights in doubled coordinates',[(len(w),w[highest(w)]) for w in [W,self.U,self.Y,self.Z]])
        return M
if __name__=='__main__':
    start=perf_counter()
    f=Model(np.sqrt(2))
    M=f.z()
    print('time',perf_counter()-start)
