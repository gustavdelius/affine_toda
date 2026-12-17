"""Independent expansion of FKS (59)-(61),(107) vs two shifted singlet scatterings."""
from cartan import *

def FKS(q,fold):
    # Particle Cartan data. Compute all positive-half exponents by series in X.
    t={i:q.e//q.d[i] if fold else q.d[i] for i in q.I}
    h=q.T[0]
    H=q.e*h-q.T[1] if fold else h+q.T[1]
    hstep=(1,q.e) if fold else (0,-1)
    Hstep=(0,-1) if fold else (1,1)
    T=add(scale(h,hstep),scale(H,Hstep))
    assert T==(q.T if fold else (q.T[0]+q.T[1],q.T[1]))
    @cache
    def recur(x,i,j):
        if x<=0:return X()
        if x==1:return times(X((0,t[i])),num(t[i])) if i==j else X()
        return combine(neg(times(X((0,2*t[i])),recur(x-2,i,j))),
             *(times(X((0,t[i])),num(max(1,t[i]//t[k])),recur(x-1,k,j))
               for k in q.I if abs(k-i)==1))
    def row(i,j):
        out=Counter()
        for x in range(1,h+1):
            for (u,y),m in recur(x,i,j).items():
                assert u==0 and 0<y<H and x<h and m>0
                out[add(scale(x,hstep),scale(y,Hstep))]+=m
        return out
    return row,hstep,Hstep,T

def clean(B,T):
    # argument mod 2T and inversion. Retain signs from (T)=-1.
    sg=1; Y=Counter()
    for p,m in B.items():
        while p>T:p=sub(p,scale(2,T))
        while p<scale(-1,T):p=add(p,scale(2,T))
        if p==T or p==scale(-1,T):
            if m%2:sg*=-1
        elif p>O:Y[p]+=m
        elif p<O:Y[scale(-1,p)]-=m
    return sg,combine(Y)
def twice(q,fold,i,j,T):
    # K_ij(t+d_j)K_ij(t-d_j), K built directly from endpoint compression.
    s=lambda k:(0,2*q.e//q.d[k] if fold else 2)
    d_i=tuple(x//2 for x in sub(T,s(i)))
    d_j=tuple(x//2 for x in sub(T,s(j)))
    C=q.Wleg(i,j) if fold else Ured(q,i,j)
    r=Counter()
    for y in C.elements():
        beta=sub(y,d_i)
        r.update(times(D(d_j),X(beta,sub(T,beta))))
    return clean(r,T)
def check(q,fold):
    n=0; row,h,H,T=FKS(q,fold)
    for i,j in product(q.I,repeat=2):
        raw=row(i,j)
        target=(q.widths(i,j) if fold else Counter(un(x) for x in q.N(i,j).elements()))
        assert raw==target,(q.name,i,j,fold,raw-target,target-raw)
        n+=raw.total()
        B=clean(times(raw,combine(D(add(h,H)),neg(D(sub(h,H))))),T)
        got=twice(q,fold,i,j,T)
        assert B==got,(q.name,i,j,fold,B,got)
    return n
if __name__=='__main__':
    for name in names():
        q=Diagram(name)
        print('PASS',name,'FKS exponent occurrences U,W',check(q,False),check(q,True),
              'incl. signs after shifting both singlets,',2*q.n**2,'ordered cases')
