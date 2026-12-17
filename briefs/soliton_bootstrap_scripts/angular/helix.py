"""Two directions on the graded truncated path algebra. Python3 + sympy.
k is the power of [w], n of [2c]. All entries exact integers.
Compare via the tridiagonal inversions of note 17 (no book code).
"""
import sys
from collections import Counter
from itertools import product
from mixed import Test

def plus(X,Y,b=1):
    U=X.copy()
    for i,v in Y.items():
        U[i]+=b*v
        if not U[i]:del U[i]
    return U
def shift(X,j):
    return Counter({k+j:v for k,v in X.items()})
def nxt(K,d):
    # A P_i= A P_{i+1} + x^(1-d_i) (-P_i+C_i P_{i-1}).
    # First argument of the graded Hom is antilinear.
    n=len(K)
    V=[[Counter() for j in range(n)] for i in range(n)]
    for i in reversed(range(n)):
        for j in range(n):
            f=Counter()
            if i>0:
                for l in range(d[i]//d[i-1]):
                    f=plus(f,shift(K[i-1][j],-l))
            f=shift(plus(f,K[i][j],-1),d[i]-1)
            V[i][j]=plus(f,V[i+1][j]) if i+1<n else f
    return V
def example(name):
    W=Test(name,True)
    U=Test(name,False)
    nodes=list(W.I)[::1 if W.V==1 else -1]
    n=len(nodes)
    e=W.e
    d=[8*e//W.step[i][1] for i in nodes]
    h=[(-i,-sum(z-1 for z in d[:i]))for i in range(n)] # powers of a,c
    H,L=W.T[0]//4,W.T[1]//4
    E={}
    for P in W,U:
        for i,j in product(range(n),repeat=2):
            a,b=h[i];g,f=h[j]
            for M,N in P.E[nodes[i],nodes[j]]:
                assert not (M%4 or N%4)
                u,v=(M//4 if P.W else (M-N)//4),N//4
                for p,q,sgn in ((u-2,v,1),(-u,-v,-1)):
                    S,R=p-a+g,q-b+f
                    assert not (S%2 or R%2)
                    cycle,k=divmod(S//2,H)
                    l=R//2-L*cycle
                    E.setdefault((P.W,k,i,j),Counter())[l]+=sgn
    C=[[Counter(range(d[j])) if i<=j else Counter() for j in range(n)] for i in range(n)]
    B=C
    for k in range(H):
        for i,j in product(range(n),repeat=2):
            for w in True,False:
                F=E.get((w,k,i,j),Counter())
                assert not plus(B[i][j],F,-1),(name,k,i,j,w,B[i][j],F)
        B=nxt(B,d)
    assert all(B[i][j]==shift(C[i][j],L)for i,j in product(range(n),repeat=2))
    # U: direct angular one-sided series vs diagonal iteration. For the
    # same angular point (u*w+v), k=u-v, l=v in formal (w,2c).
    def uk(i,j,a,b):
        q,k=divmod(a-b,H)
        # (tau^k x^l P_i, P_j) with F^m=u^0 x_actual^m on second
        # corresponds to k+m, l-m. Reindex k+m over one full period.
        val=0
        for r in range(H):
            for l,v in E.get((True,r,i,j),{}).items():
                t,m=divmod(b-l+a-b-r,H+L)
                if not m and r+H*t>=a-b:val+=v
        return val
    def phase(i,j):
        return (4*(h[i][0]+h[i][1]-h[j][0]-h[j][1]),4*(h[i][1]-h[j][1]))
    total=0
    for i,j in product(range(n),repeat=2):
        p,q=phase(i,j)
        for a in range(H+L):
            cut=Counter()
            for u,v in U.E[nodes[i],nodes[j]]:
                for m,l,o in ((u-8,v,1),(-u,-v,-1)):
                    z,t=divmod(p+8*a-m,U.T[0]*2)
                    if t==0:cut[(l+2*z*U.T[1]-q)//8]+=o
            for b in set([-3,0,3]+[m+r for m in cut for r in (-1,0,1)]):
                val=sum(v for l,v in cut.items() if l<=b)
                assert uk(i,j,a,b)==val,(name,i,j,a,b,val,uk(i,j,a,b))
                total+=1
    print('PASS',name,'d',d,'period',H,L,'numerators',2*H*n*n,'U angled',total)
if __name__=='__main__':
    for name in ['G2','F4']+[g+str(n)for n in range(2,9)for g in 'BC']:
        example(name)
