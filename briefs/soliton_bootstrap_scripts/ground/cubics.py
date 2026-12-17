"""Fresh F test. Two YY cubics with different predicted modules and centres.
Use the 27-generator data and generic sparse utilities from the preceding stages.
No stored Laurent images or alignment matrices are read.
"""
from rule import Model
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'quintic'))
from pair import *

def kill(G,W,E,EW,gap,highest):
    # Compute the contragredient module Ann(E), then test generation.
    z=group(EW)
    r=[];c0=[];v0=[];labs=[]
    for a,idx in blocks(W).items():
        e=E[idx][:,z.get(a,[])].toarray()
        n=svd(e,full_matrices=True)[0][:,e.shape[1]:].conj()
        cnt=n.shape[1]
        r.extend(np.repeat(idx,cnt));c0.extend(np.tile(len(labs)+np.arange(cnt),len(idx)))
        v0.extend(n.ravel())
        labs.extend([a]*cnt)
    N=sp.csr_matrix((v0,(r,c0)),shape=(len(W)**2,len(labs)))
    ops=[];worst=0
    for op in joint(affine(G,-gap/2),affine(G,gap/2)):
        D=op.T@N
        M=N.conj().T@D
        worst=max(worst,relative(N@M,D))
        ops.append(M.tocsr())
    require('annihilator invariant',worst<1e-7,worst)
    orbit(ops,np.array(labs),tuple(2*np.array(highest)),'annihilator cyclic')
def test(omega):
    D=Data(omega)
    print('w',omega)
    rule=Model('F')
    vtop=(2,0,0,0);ytop=(3,1,1,1)
    J,W,*_=daughter(D,'U')
    F,Y,*_=daughter(D,'Y')
    G=induced_rep(rep(D),J,D.b)
    Z,WZ=build_z(D,J,W)
    for t,slot,l in [(d,8,4),(b,6,2)]:
        pred=rule.affine(1,1,slot,l)
        print('YY',t,'prediction',pred)
        rank=rule.rank(pred)
        # Local contact orders from VV poles and scalar only, before projecting YY.
        def local(v):return info(v)[0]+int(info(v)[1]!=None)
        o=[local(t+h) for h in (w,0,0,-w)]
        require('separate vector count',sum(o)==rule.order(1,1,slot,l)==3,o)
        def vec0(v):return vec(D,v)[0]*float(scal(D,v))
        H,A,K=[vec0(s) for s in [t+w,t,t-w]]
        L,Q,TW=rankmap(A,D.B.W)
        P=induced_rep(rep(D),L,val(D,t))
        if t==d:
            orig,B,top,E,weights,high,gap=rep(D),D.B.W,vtop,F,Y,ytop,D.w
            S=sp.eye(27,format='csr')
            shift=0
        else:
            orig,B,top,E,weights,high,gap=G,W,u,Z,WZ,z,D.c
            S=iso(G,W,G,W,-1)
            shift=-.25
        M=align(chevs(orig),B,chevs(P),TW,top)
        L=(L@M).tocsr()
        Q=sp.csr_matrix(np.linalg.inv(M.toarray()))@Q
        require('middle pair factors',relative(L@Q,A)<1e-7,relative(L@Q,A))
        # Apply sign on first intermediate U, shifting -w/2 to -w/2-1/2.
        L1=L@S;Q1=S@Q
        B1=joint(affine(orig,-D.w/2),affine(orig,D.w/2))
        C=induced_rep(orig,E,gap)
        actual=kron(S,sp.eye(len(B)))@E
        targets=chevs(affine(C,shift))
        err=max(relative(a@actual,actual@g) for a,g in zip(B1,targets))
        bad=max(relative(a@actual,actual@g) for a,g in zip(B1,chevs(affine(C,shift+.125))))
        a,p,l0=pred[0]
        phase=p*omega/2+l0/4-val(D,t)/2
        require('affine output and wrong shift control',
                err<1e-7 and bad>.1 and rank==len(weights) and
                abs(mp.sinpi((phase-shift)*rule.D[rule.names.index(a)]))<1e-30,
                err,'wrong',bad,'centred evaluation',mp.nstr(phase,6))
        orbit(targets,weights,high,'cyclic image')
        orbit([g.T.tocsr() for g in targets],weights,high,'cyclic dual')
        kill(orig,B,E,weights,gap,top)
        def dual(X):
            return F.T@cross23(Q1.T@X@Q,H.T,27)@F
        v=E[:,group(weights)[high][0]].reshape((len(B),len(B))).tocsr()
        row=dual(v.conj())
        j=group(B)[top][0]
        diff=snorm(dual(unit(len(B),j,j)))/snorm(row)
        left=cross23(L1@v@L.T,K,27)
        out=F.conj().T@left@F.conj()
        fit=relative(F@out@F.T,left)
        require('annihilator killed and left injection',max(diff,fit)<1e-7 and snorm(out)>0,diff,fit)
        i,j=np.unravel_index(abs(row).argmax(),row.shape)
        x=F[:,i]@F[:,j].T
        def four(H,A,K):return cross23(A@cross23(x,H,27)@A.T,K,27)
        X=four(H,A,K)
        require('leading rank '+str(rank),relative(X,left*row[i,j])<1e-7,
                'column error',relative(X,left*row[i,j]))
        def scaled(h):
            def elem(s):return D.R(val(D,s)+h)*complex(D.F(val(D,s)+h)*h**local(s))
            return four(*map(elem,[t+w,t,t-w]))
        a,b0=[scaled(mp.mpf(h)) for h in ['1e-4','1e-5']]
        c0=scaled(-mp.mpf('1e-5'))
        errs=[relative(a,X),relative(b0,X),relative((b0+c0)/2,X)]
        require('two-sided physical cubic',8<errs[0]/errs[1]<12 and errs[2]<1e-6,*errs)
if __name__=='__main__':
    for x0 in reversed(couplings()):test(x0)
