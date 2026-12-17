"""Single active sheet of level-s 729. Check additional angular factors."""
from hex import strict,params,mp,sin,cos,exp,pi,cross,combinations
def run(w):
    p,Y=params('U',w);T=3*p;B=6*w+1
    h=mp.pi/T;t=p-1;b=p/2+1;beta=(p+1)/2
    co=[mp.cos(h*(y+mp.mpf('.5'))) for y in Y]
    def D(t):
        x=mp.cos(h*(t-mp.mpf('.5')))
        return mp.fprod((x+c)/(x-c) for c in co)
    def K(i,t):
        m=t+(T+1)/2
        return D(m+p-mp.mpf(i)/2)*D(m-p+mp.mpf(i)/2)
    z=lambda a:exp(1j*float(h*a))
    count=[0,0];maxerr=0;minabs=mp.inf
    for s in range(4,int(B)+1):
        A=B-s
        # Eq. 64 crossing stability of the external A_2^(s) itself
        if s<2*w+2:
            count[0]+=1
            assert A>p-2
            continue
        count[1]+=1
        assert 0<A<p-2
        ms=2*cos(float(h*A/2));m2=2*cos(float(h*t));m1=2*cos(float(h*(p-mp.mpf('.5'))));mb=2*sin(float(h/2))
        P=ms*m2;Q=P*z(t)
        E=mb*z(A/2-beta);H=mb*z(A/2+t+beta)
        W=E+H
        d=P-E;f=Q-H
        assert abs(d-m1*z(A/2+mp.mpf('.5'))-m2*z(-A/2))<1.e-12
        assert abs(f-m1*z(A/2+t-mp.mpf('.5'))-m2*z(t-A/2))<1.e-12
        assert abs(d-ms*m1*z(.5)-mb*z(-A/2-beta))<1.e-12
        assert abs(f-ms*m1*z(t-.5)-mb*z(-A/2+t+beta))<1.e-12
        assert all(cross(x,y)>0 for x,y in combinations([P,d,W,f,Q],2))
        strict(P,Q,d,W,f)
        for g in [A,-A]:
            # Unaffected sheet, independent construction of reduced mixed state,
            # outer vertex, spectator, and central zero slope multiplier.
            k0=K(1,b+g);a=K(2,beta-g);u=K(2,t+beta+g);v=K(2,t/2+g)
            for x in [k0,a,u,v]:
                minabs=min(minabs,abs(x),1/abs(x))
            # scalar spectator slide (crossed subtractions reverse offset)
            err=abs(v*a/u-1)
            maxerr=max(err,maxerr)
    assert minabs>1e-45 and maxerr<1e-44,(minabs,maxerr)
    print('PASS 729',float(w),'previous threshold',count[0],'single-sheet hexagons',count[1],
          'min abs unit or inverse',mp.nstr(minabs,4),'rel error',mp.nstr(maxerr,3))
for d in [2,5,11,17,53,223]:run(mp.sqrt(d))
