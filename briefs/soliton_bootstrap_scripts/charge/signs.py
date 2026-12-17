"""G2. Structural order first, two-sided Laurent scaling second. Inputs CDS (3.9-10)."""
from itertools import product
from mpmath import mp
mp.dps=75
unit=mp.mpf(1)
def cds(ij,H):
    b=(H-6)/3
    factors={11:[(1,0),(H/2,unit/2),(H-1,0)],
             12:[(H/3,1),(2*H/3,1)],
             22:[(u+d,1) for u,d in product((H/3,2*H/3),(-1,1))]}
    return [y for c,n in factors[ij] for k in [-1,1]
            for y in (c+k*(1+n*b),-c-k*(1-(n+1)*b))]

def div(L,T):
    # Keys are rounded only for matching coincident arguments at 75 digits.
    D={};sig=1
    for y in L:
        u=y-2*T*mp.floor((y+T)/(2*T))
        if abs(abs(u)-T)<1e-60:sig*=-1
        elif abs(u)>1e-60:
            t=mp.nint(abs(u)*10**52)
            D[t]=D.get(t,0)+int(mp.sign(u))
    return sig,{t:n for t,n in D.items() if n}
def scalar(L,T,x):
    return mp.fprod(mp.sinpi((x+y)/(2*T))/mp.sinpi((x-y)/(2*T)) for y in L)
def residue(L,T,x,first=False):
    _,D=div(L,T)
    k=mp.nint(x*10**52)
    assert D[k]==1
    if first:
        assert min(D)==k and abs(scalar(L,T,0)-1)<1e-55
    vals=[h*scalar(L,T,x+h)*mp.pi/T for h in map(mp.mpf,['1e-20','-1e-20','1e-28','-1e-28'])]
    assert max(abs(v/vals[-1]-1) for v in vals)<1e-15
    return vals[-1]

def singlet(i,j,T):
    # W mesh inverse, the factor (1+[T])/det L equals [T/3]+[2T/3].
    w=(T-1)/3
    z=(w+1)/2
    shift=unit/2 if j==1 else unit/6
    offset={(1,1):[w/2+unit/3,-w/2-unit/3],(2,2):[w/2,-w/2],
            (1,2):[-unit/3,0,unit/3],(2,1):[0]}
    return [y for r,s in product([a+b for a,b in product((T/3,2*T/3),offset[i,j])],[-1,1])
            for y in (r+s*(z-shift),-r-s*(z+shift))]

def bootstrap(H):
    # At generic complex rapidities verify the self fusions and both
    # orientations of 11 -> 2 and its crossed 12 -> 1 channel.
    def S(i,j,t):
        return scalar(cds(10*min(i,j)+max(i,j),H),H,t)
    for t in [mp.mpc('.28','.34'),mp.mpc('-1.072','.235')]:
        for j,o in product((1,2),(-1,1)):
            for i in (1,2):
                assert abs(S(i,j,t+H/3)*S(i,j,t-H/3)/S(i,j,t)-1)<1e-60
            assert abs(S(1,j,t+1)*S(1,j,t-1)/S(2,j,t)-1)<1e-60
            assert abs(S(1,j,t+o*(H-2))*S(2,j,t-o)/S(1,j,t)-1)<1e-60
    print('PASS G2 bootstrap with both spectators at H',mp.nstr(H,9))

def run():
    for w in (mp.sqrt(17),mp.e):
        T=3*w+1;H=6*T/(T+1)
        for i,j in product((1,2),repeat=2):
            label=10*(3-max(i,j))+3-min(i,j)
            assert div(singlet(i,j,T),T)==div([t*T/H for t in cds(label,H)],T)
        print('PASS all G2 first products incl. signs at w',mp.nstr(w,10))
        bootstrap(H)
    T0=3*mp.sqrt(17)+1
    for H,sign in [(6*T0/(T0+1),-1),(6*mp.e/(mp.e+unit/3),-1),(6+mp.sqrt(2),1),(12-mp.sqrt(3),1)]:
        vals=[residue(cds(ij,H),H,x) for ij,x in [(11,2),(11,2*H/3),(12,H-1),(22,2*H/3)]]
        assert all(v*sign>0 for v in vals)
        print('PASS G2 112 111 121 222 H',mp.nstr(H,9),mp.nstr(vals,7))
    for p in (12,13):
        for T in [T0,p+1+mp.sqrt(2)/10,p+1-mp.sqrt(2)/10]:
            x=(p+2-T)/6
            for j in range(1,p//3+1):
                m=p+1-3*j
                # Cable the CDS mixed amplitude itself.
                H=6*T/(T+1)
                L=[y*T/H+(2*a-j+1)*unit/2+(2*b-m+1)*unit/6
                   for y,a,b in product(cds(12,H),range(j),range(m))]
                val=residue(L,T,x,T>p+1 or m==1)
                assert mp.sign(val)==(-1 if T>p+1 or m==1 else 1)
                if T<p+1 and m>1:assert div(L,T)[1][mp.nint((unit/3-x)*10**52)]==-1
                if T==T0:
                    def mass(i,k):
                        return (2 if i==1 else 4*mp.cospi((T-1)/(6*T)))*mp.sinpi(k/(2*T*(1 if i==1 else 3)))
                    spec=[mass(i,k) for i,s in [(1,1),(2,3)] for k in range(1,1+int(s*T))]
                    a,b=mass(1,j),mass(2,m)
                    dist=[min(abs(mp.sqrt(a*a+b*b+sg*2*a*b*mp.cospi(x/T))-v) for v in spec) for sg in (1,-1)]
                    assert min(dist)>mp.mpf('1e-10')
                    print('PASS p,j,m',p,j,m,'res',mp.nstr(val,7),'min mass gaps direct,crossed',mp.nstr(dist,6))
        print('PASS both sides of T =',p+1,'change only for m>=2 in tested rows')
if __name__=='__main__':run()
