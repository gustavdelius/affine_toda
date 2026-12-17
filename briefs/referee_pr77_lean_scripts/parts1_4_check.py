# Independent checks for Complete-for rows in Parts I-IV (PR77 referee).
import numpy as np, mpmath as mp, sympy as sp, itertools
rng=np.random.default_rng(7)
def rep(ok,msg): print(("PASS" if ok else "FAIL"), msg)
# --- 07:172 six-vertex braid + unitarity (book eq-six-vertex) ---
q=np.exp(0.3+0.7j)
def Rc(z):
    M=np.eye(4,dtype=complex)
    M[1,1]=z*(q**2-1)/(q**2-z); M[1,2]=M[2,1]=q*(z-1)/(z-q**2); M[2,2]=(q**2-1)/(q**2-z)
    return M
I2=np.eye(2)
R12=lambda z: np.kron(Rc(z),I2); R23=lambda z: np.kron(I2,Rc(z))
x1,x2,x3=[complex(*rng.normal(size=2)) for _ in range(3)]
L=R12(x2/x3)@R23(x1/x3)@R12(x1/x2); R=R23(x1/x2)@R12(x1/x3)@R23(x2/x3)
rep(np.abs(L-R).max()<1e-12,"six-vertex braid relation eq-ybe-braid")
z=complex(*rng.normal(size=2)); rep(np.abs(Rc(1/z)@Rc(z)-np.eye(4)).max()<1e-12,"six-vertex unitarity")
# --- 02:187 Lee-Yang bulk ---
def blk(x,h,t): return mp.sinh(t/2+1j*mp.pi*x/(2*h))/mp.sinh(t/2-1j*mp.pi*x/(2*h))
S=lambda t: (mp.sinh(t)+1j*mp.sin(2*mp.pi/3))/(mp.sinh(t)-1j*mp.sin(2*mp.pi/3))  # f_{2/3}
worst=0
for _ in range(10):
    t=mp.mpc(*rng.normal(size=2))
    worst=max(worst,abs(S(t)*S(-t)-1),abs(S(1j*mp.pi-t)-S(t)),abs(S(t+1j*mp.pi/3)*S(t-1j*mp.pi/3)-S(t)))
rep(worst<1e-12,f"Lee-Yang bulk unitarity/crossing/bootstrap {float(worst):.1e}")
# --- 13:49 a_n S-matrix unitarity, crossing (b->h-b), duality B->2-B ---
def br(x,h,B,t): return blk(x-1,h,t)*blk(x+1,h,t)/(blk(x-1+B,h,t)*blk(x+1-B,h,t))
def San(a,b,h,B,t):
    p=1; r=mp.mpf(1)
    for p in range(abs(a-b)+1,a+b,2): r*=br(p,h,B,t)
    return r
worst=0
for n in [2,3,4,5]:
    h=n+1
    for a in range(1,h):
        for b in range(1,h):
            t=mp.mpc(*rng.normal(size=2)); B=mp.mpf(rng.uniform(0,2))
            worst=max(worst,abs(San(a,b,h,B,t)*San(a,b,h,B,-t)-1),
                      abs(San(a,b,h,B,1j*mp.pi-t)-San(a,h-b,h,B,t)),
                      abs(San(a,b,h,B,t)-San(a,b,h,2-B,t)))
rep(worst<1e-10,f"a_n S-matrix unitarity/crossing/duality n=2..5 {float(worst):.1e}")
# --- 09:124 a_n masses: m^2 sum_j n_j a_j a_j^T eigenvalues 4m^2 sin^2(pi a/h), trace sum rule ---
ok=True
for n in [2,3,5,7]:
    h=n+1; e=np.eye(h); al=[e[j]-e[(j+1)%h] for j in range(h)]
    M=sum(np.outer(a,a) for a in al)  # m=1, marks 1, alpha^2=2 ; on sum-zero plane
    P=np.eye(h)-np.ones((h,h))/h; ev=np.sort(np.linalg.eigvalsh(P@M@P))[1:]
    ex=np.sort([4*np.sin(np.pi*a/h)**2 for a in range(1,h)])
    ok&=np.allclose(ev,ex) and np.isclose(np.trace(M),sum(np.dot(a,a) for a in al))
rep(ok,"a_n mass eigenvalues 4m^2 sin^2(pi a/h) and trace rule")
# --- 10:61/10:124 a_n Hirota bilinear for 1,2,3 solitons ---
xs,ts=sp.symbols('x t',real=True)
def check_ns(n,specs):
    h=n+1; w=sp.exp(2*sp.pi*sp.I/h); m=1
    Es=[]; 
    for (a,th,xi) in specs:
        ma=2*m*sp.sin(sp.pi*a/h); Es.append(sp.exp(ma*(xs*sp.cosh(th)-ts*sp.sinh(th))+xi))
    def A(a,b,th): return (sp.cosh(th)-sp.cos(sp.pi*(a-b)/h))/(sp.cosh(th)-sp.cos(sp.pi*(a+b)/h))
    N=len(specs); taus=[]
    for j in range(h):
        tot=0
        for r in range(N+1):
            for S_ in itertools.combinations(range(N),r):
                term=1
                for k in S_: term*=w**(j*specs[k][0])*Es[k]
                for k,l in itertools.combinations(S_,2): term*=A(specs[k][0],specs[l][0],specs[k][1]-specs[l][1])
                tot+=term
        taus.append(tot)
    worst=0
    for j in range(h):
        tj=taus[j]
        lhs=sp.Rational(1,2)*(2*(tj*sp.diff(tj,xs,2)-sp.diff(tj,xs)**2)-2*(tj*sp.diff(tj,ts,2)-sp.diff(tj,ts)**2))
        rhs=m**2*(tj**2-taus[(j-1)%h]*taus[(j+1)%h])
        f=sp.lambdify((xs,ts),lhs-rhs,'mpmath')
        for _ in range(3):
            X,T=rng.normal(size=2)*0.5; worst=max(worst,abs(f(X,T)))
    return worst
w1=check_ns(3,[(1,sp.Float(0.4),sp.Float(0.2)+0.7*sp.I)])
w2=check_ns(3,[(1,sp.Float(0.4),sp.Float(0.2)+0.7*sp.I),(2,sp.Float(-0.3),sp.Float(-0.1))])
w3=check_ns(4,[(1,sp.Float(0.4),0.3*sp.I),(2,sp.Float(-0.3),sp.Float(-0.1)),(4,sp.Float(0.9),sp.Float(0.5))])
rep(max(w1,w2,w3)<1e-8,f"a_n Hirota bilinear, 1/2/3 solitons (a3,a3,a4): {float(w1):.1e},{float(w2):.1e},{float(w3):.1e}")
