"""Ranks per elementary V orbit under shifts by w and 1/e, and full-lattice check.
The full test counts four parity components, one for each pair of parities."""
from integral import lifts, Diagram, names, Matrix, smith_normal_form, ZZ, O, cache, product, X, combine, neg

def test(q,stride):
    A=lifts(q)
    p,l=max(q.det)
    k=2*p//stride
    h=2*q.e//stride
    size=k*h
    @cache
    def red(u,v):
        if 0<=u<k:return X(u*h+(v%h))
        eps=1 if u<0 else -1
        rem=neg(red(u+eps*k,v+eps*2*l//stride))
        if q.g in 'FG':
            assert p%stride==l%stride==0
            rem=combine(rem,red(u+eps*p//stride,v+eps*l//stride))
        return rem
    rows=[]
    for i in q.I:
        if q.d[i]==1:continue
        r,s=max(A[i])
        for x,y in A[i]:assert (x-r)%stride==0 and (y-s)%stride==0
        for m,n in product(range(k),range(h)):
            vec=[]
            for x,y in A[i].elements():
                u=m+(x-r)//stride;v=n+(y-s)//stride
                vec.extend([red(u,v),neg(red(u,v+2//stride))])
            row=combine(*vec);rows.append([row[j] for j in range(size)])
    snf=smith_normal_form(Matrix(rows),domain=ZZ).diagonal()
    assert set(snf)<={0,1,-1}
    rank=size-sum(map(abs,snf))
    N=sum(q.e//d for d in q.d.values())
    assert rank==4*N//stride**2
    assert p+l==sum(q.d.values())
    return size,rank
if __name__=='__main__':
    for name in names():
        d=Diagram(name)
        small=test(d,2)
        full=test(d,1)
        assert full==(4*small[0],4*small[1])
        print('PASS',name,'W per V orbit',small[0],'->',small[1],', W full lattice',full[0],'->',full[1],', U per V orbit',sum(d.d.values()),'torsion-free')
