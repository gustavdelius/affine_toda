"""Out-of-sample matrix test. Use the old 8 generator solve and its scalar only.
Form all fused operators afresh. Integrate the full matrices on a small circle.
"""
import sys
from pathlib import Path
from functools import lru_cache
from rule import Model
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'triality'))
from generators import braid
from fusion import F
import numpy as np
from scipy.linalg import svdvals, norm

def build(w,graded=False):
    print('w',w,flush=True)
    raw,H,E,F0,logq=braid(w)
    R=raw(w,True)
    U,s,_=np.linalg.svd(R)
    m=int(np.sum(s>1e-8*s[0]))
    assert m==29
    J=U[:,:m]
    if graded:
        wh=100*H[1]+H[2]
        W=(wh[:,None]+wh).ravel()
        vals,T=np.linalg.eigh(J.conj().T@(W[:,None]*J))
        J=J@T
        assert norm(J*(W[:,None]-vals))<1e-7
    @lru_cache(maxsize=12)
    def vector(t):
        return -F(w,t)*raw(t)
    def left(t):
        # A,V -> V,A. The higher constituent of A meets V first.
        x=np.kron(J,np.eye(8)).reshape(8,64,-1)
        z=vector(t+w/2)@x
        z=(vector(t-w/2)@z.reshape(64,-1)).reshape(8,64,-1)
        return (J.conj().T@z).reshape(232,232)
    def matrix(t,high):
        if high=='V':return left(t)
        z=np.kron(np.eye(29),J).reshape(232,-1)
        z=(left(t+w/2)@z).reshape(8,232,-1)
        z=(left(t-w/2)@z).reshape(64,-1)
        return (J.conj().T@z).reshape(841,841)
    return (H,E,F0,logq),J,matrix

def experiment(w,inspect=False):
    rule=Model('G')
    (H,E,F0,logq),J,matrix=build(w)
    for low,high,d,ls in [('A','A',4,[-2,2,4,6,8]),('A','A',2,[0,2,4,6]),
                          ('V','A',3,[0,2,4,6])]:
        i,j=map(rule.names.index,(low,high))
        for l in ls:
            t=d*w/2+l/6
            p=rule.order(i,j,d,l)
            predicted=rule.rank(rule.affine(i,j,d,l))
            # Average h^p S(t+h). Its next negative moment should vanish.
            radius=.003
            coef=extra=0
            for h in radius*np.exp(2j*np.pi*(np.arange(10)+.193)/10):
                S=matrix(t+h,'V' if low=='V' else 'A')
                coef=coef+S*(h**p/10)
                extra=extra+S*(h**(p+1)/10)
            if inspect and l==2:
                from affine import identify
                identify(w,(H,E,F0,logq),J,coef,low,high,t,rule.affine(i,j,d,l))
            sigma=svdvals(coef)
            ratio=sigma/sigma[0]
            rank=np.sum(ratio>1e-7)
            discard=ratio[predicted] if predicted<len(ratio) else 0
            retain=ratio[predicted-1]
            leak=norm(extra)/(radius*norm(coef))
            a=matrix(t+1e-4,'V' if low=='V' else 'A')
            b=matrix(t+1e-5,'V' if low=='V' else 'A')
            power=np.log10(norm(b)/norm(a))
            ok=(rank==predicted and abs(power-p)<.01 and leak<1e-6 and
                discard<1e-7 and retain>1e-7 and norm(b*1e-5**p-coef)/norm(coef)<.003)
            print('PASS' if ok else 'FAIL',low+high,d,l,'p',p,'observed %.7f'%power,
                  'rank',rank,'want',predicted,'gap %.3g %.3g'%(retain,discard),
                  'higher %.3g'%leak,flush=True)
            assert ok
if __name__=='__main__':
    for w in [np.sqrt(17),np.sqrt(23)]:experiment(w)
