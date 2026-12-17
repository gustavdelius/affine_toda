# Independent check of prp-sg-k-unique (ch. 33) from eq-sg-coideal-rep with general c_j.
import numpy as np
rng=np.random.default_rng(3); q=np.exp(1j*np.pi*np.sqrt(2)/3)*1.0
def reps(y,c0,c1,e0,e1):
    b1=np.array([[e1*q,y],[c1*q/y,e1/q]]); b0=np.array([[e0/q,c0*q/y],[y,e0*q]]); return b0,b1
def null(y,c0,c1,e0,e1):
    rows=[]
    for B,Bi in zip(reps(y,c0,c1,e0,e1),reps(1/y,c0,c1,e0,e1)):
        # K B - Bi K = 0, K vec row-major
        rows.append(np.kron(np.eye(2),B.T)-np.kron(Bi,np.eye(2)))
    M=np.vstack(rows); s=np.linalg.svd(M,compute_uv=False); 
    _,_,vh=np.linalg.svd(M); return int(np.sum(s<1e-10*s.max())), vh[-1].conj()
def rep(ok,m): print(("PASS" if ok else "FAIL"),m)
y=complex(*rng.normal(size=2)); c0,c1=rng.normal(size=2)+1j*rng.normal(size=2)
rep(null(y,c0,c1,0,0)[0]==0,"(i) generic c_j, eps=0: no solution")
c1b=q**-2/c0; rep(null(y,c0,c1b,0,0)[0]==1,"(i) c0c1=q^-2, eps=0: one-dim")
e0,e1=rng.normal(size=2)+1j*rng.normal(size=2)
d,v=null(y,1/q,1/q,e0,e1); K=v.reshape(2,2)
Kb=np.array([[(q-1/q)*(e1*y+e0/y),y**2-y**-2],[y**2-y**-2,(q-1/q)*(e0*y+e1/y)]])
rep(d==1 and abs(np.linalg.matrix_rank(np.vstack([K.ravel(),Kb.ravel()]),1e-9)-1)==0,"(ii) unique and equal to eq-sg-k-coideal")
for yy in [1,1j,-1,-1j]:
    print(" y=",yy," generic c_j nullity:",null(yy,c0,c1,0,0)[0],"; c=1/q, random eps nullity:",null(yy,1/q,1/q,e0,e1)[0])
