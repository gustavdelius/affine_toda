"""Second V singlet. Compute the checked residue and both spectator orientations."""
from common import *
from cds import entry

def physical_residue(D):
    b=D.B
    p=D.T-2
    # Denominator simple, F holomorphic and nonzero by the seed count in orders.py.
    f=D.F(p)
    change=abs(f/D.F(p,15,27)-1)
    require('V scalar finite at T-2, tail check',mp.isfinite(f) and abs(f)>0 and change<1e-16,
            mp.nstr(mp.re(f),15),mp.nstr(change,3))
    L=D.Vscaled(0)*complex(f)
    G=list(zip(b.E,b.F,b.K))
    cup=copair(G,b.W,float(p))
    cap=copair(G,b.W,float(p),True)
    # cap is a linear functional. Its action uses a transpose, not an adjoint.
    coefficient=np.vdot(cup,L@cap.conj())
    predicted=sp.csr_matrix(coefficient*np.outer(cup,cap))
    err=relative(L,predicted)
    s=np.sort(np.hstack([svd(L[g][:,g].toarray(),compute_uv=False) for g in b.idx.values()]))[::-1]
    require('V all 729 singular values, rank one',s[0]>0 and s[1]/s[0]<1e-9,
            's1',s[0],'s2/s1',s[1]/s[0],'sectors',len(b.idx))
    require('V residue = cup times cap on the entire tensor square',err<1e-9,err)
    # Use the residue itself for subsequent transport, without substituting the cup.
    ids=b.idx[(0,0,0,0)]
    U=svd(L[ids][:,ids].toarray())[0][:,0]
    J=np.zeros((729,1),complex)
    J[ids,0]=U
    print('V t residue trace, bilinear overlap magnitude',L.diagonal().sum(),abs(cap@cup))
    errors=[]
    for h in (mp.mpf('1e-5'),mp.mpf('1e-7'),mp.mpf('1e-9')):
        pair=[]
        for sgn in (-1,1):
            e=h*sgn
            # Direct unreflected Gamma product on both sides of the pole.
            ff=scalar(D.A,p+e,D.T)
            M=D.Vscaled(float(e))*complex(ff)
            pair.append(M)
            errors.append(relative(M,L))
        print('V h',mp.nstr(h,2),'relative errors -/+, even average',*errors[-2:],relative((pair[0]+pair[1])*.5,L))
    require('V two-sided first-order Laurent scaling',max(errors[-2:])<1e-6 and
            all(95<errors[k]/errors[k+2]<105 for k in range(4)))
    return sp.csr_matrix(J)

def maps(J,n,left,right,flipped=False):
    # left/right are bare D,V crossings at t-d, t+d. For a right-hand
    # bound state the first crossing again sees t+d.
    eye=sp.eye(n)
    src,dst=kron(J,I),kron(I,J)
    if flipped:
        return kron(eye,left)@(kron(right,eye)@dst),src
    return kron(left,eye)@(kron(eye,right)@src),dst

def target22(D,t):
    H=2*D.T/(D.w+mp.mpf('.5'))
    B=(H-12)/3
    def block(x):
        return mp.sinpi((t/D.T+x/H)/2)/mp.sinpi((t/D.T-x/H)/2)
    def curly(x):
        return block(x-1)*block(x+1)/(block(x-1+B)*block(x+1-B))
    return mp.fprod(curly(x)*curly(H-x) for k,l in entry(2,2) for x in [k*H/6+l])

def scatter(D,J):
    d=(D.T-2)/2
    @cache
    def actual(t,flip=False):
        A,B=maps(J,27,D.R(t-d),D.R(t+d),flip)
        val=(B.conj().T@A).diagonal().mean()
        leak=relative(A,B*val)
        factor=D.F(t-d)*D.F(t+d)
        expected=D.K(t-mp.mpf('.5'))*D.K(t+mp.mpf('.5'))
        err=relative(A*complex(factor),B*complex(expected))
        wrong=abs(val*complex(factor/D.K(t))-1)
        require(('V x V2' if flip else 'V2 x V')+' full map incl. phase',max(err,leak)<1e-8 and wrong>1e-5,
                't',mp.nstr(t,7),'relative error',err,'leakage',leak,'level-1 error',wrong)
        return val*complex(factor)
    for t in samples():
        a=actual(t);b=actual(t,True)
        require('independent spectator orientations',abs(a/b-1)<1e-8,abs(a/b-1))
    t=samples()[0]
    for level in [1,2]:
        delta=(D.T-level)/2
        found=actual(t-delta)*actual(t+delta)
        predicted=mp.fprod(target22(D,t+mp.mpf(i)/2+mp.mpf(j)/2)
                        for i in [-1,1] for j in range(1-level,level,2))
        err=abs(found/complex(predicted)-1)
        require('second vector singlet on neutral V'+str(level)+' vs shifted CDS S22',err<1e-8,err)
    # The first singlets also have a simple direct pole at t=1.
    # Structural order from orders.py, followed by scaling here.
    vals=[e*target22(D,1+e)*mp.pi/D.T for e in map(mp.mpf,['1e-12','-1e-12','1e-18','-1e-18'])]
    require('V1 V1 simple pole at 1, -i Res_theta',max(abs(v/vals[-1]-1) for v in vals)<1e-9,
            mp.nstr(vals[-1],13))

def test(w):
    print('omega',mp.nstr(w,16))
    D=Data(w)
    J=physical_residue(D)
    scatter(D,J)

if __name__=='__main__':
    for w in couplings():test(w)
