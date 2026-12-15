# Independent check of eq-serre-obstruction in faithful-enough reps of U_q(sl3) (nodes i=1,j=2).
import numpy as np, itertools
rng=np.random.default_rng(1)
q=np.exp(0.37+0.81j)  # generic
def E(n,a,b):
    m=np.zeros((n,n),complex); m[a,b]=1; return m
def vec():
    e=[E(3,0,1),E(3,1,2)]; f=[E(3,1,0),E(3,2,1)]
    k=[np.diag([q,1/q,1]),np.diag([1,q,1/q])]
    return e,f,k
def tens(A,B):
    eA,fA,kA=A; eB,fB,kB=B
    IA=np.eye(len(kA[0])); IB=np.eye(len(kB[0]))
    e=[np.kron(eA[i],kB[i])+np.kron(IA,eB[i]) for i in range(2)]
    f=[np.kron(fA[i],IB)+np.kron(np.linalg.inv(kA[i]),fB[i]) for i in range(2)]
    k=[np.kron(kA[i],kB[i]) for i in range(2)]
    return e,f,k
def dual():  # contragredient-ish: use vector of opposite via antipode would be fine; use second rep = vec with q->q also ok
    return vec()
def check_rels(R):
    e,f,k=R; a=[[2,-1],[-1,2]]; err=0
    for i in range(2):
        for j in range(2):
            err=max(err,np.abs(k[i]@e[j]@np.linalg.inv(k[i])-q**a[i][j]*e[j]).max())
            c=e[i]@f[j]-f[j]@e[i]
            t=(k[i]-np.linalg.inv(k[i]))/(q-1/q) if i==j else 0*c
            err=max(err,np.abs(c-t).max())
    return err
def F(x,y): return x@x@y-(q+1/q)*x@y@x+y@x@x
reps={'V':vec(),'V⊗V':tens(vec(),vec()),'V⊗V⊗V':tens(tens(vec(),vec()),vec())}
for name,R in reps.items():
    e,f,k=R
    print(f"rels {name}: {check_rels(R):.1e}")
    worst=0
    for _ in range(5):
        c=rng.normal(size=2)+1j*rng.normal(size=2); eps=rng.normal(size=2)+1j*rng.normal(size=2)
        b=[e[m]+c[m]*f[m]@k[m]+eps[m]*k[m] for m in range(2)]
        for (i,j) in [(0,1),(1,0)]:
            lhs=F(b[i],b[j])
            rhs=q*c[i]*b[j]+eps[j]*((1-q)*(1-1/q)*eps[i]**2-q*c[i])*k[i]@k[i]@k[j]
            worst=max(worst,np.abs(lhs-rhs).max()/max(1,np.abs(lhs).max()))
    print(("PASS" if worst<1e-10 else "FAIL"), f"Serre obstruction in {name}, rel. err {worst:.1e}")
