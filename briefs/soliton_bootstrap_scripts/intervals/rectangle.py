"""Order rectangles inside the strip from the old graded character and ground scalars."""
from diagrams import Fold,cache,Counter
from fast import Fast
def case(f,i,d,later,expected):
    M=Fold(f)
    W=M.window(i)
    q=Fast(M.name,later[-1][0])
    Y=tuple((i,k) for k,l in later)
    n=M.v[i][0]
    @cache
    def order(a,b):
        if a>b:return (0,0)
        K=tuple((i,p)for p in range(a,b+1,2))
        C=q.tensor(K,Y)
        top=max(max(g) for g in C.values())
        scalar=0
        for _,p in K:
            for j,l in later:
                assert 0<=(j-p)<=M.h and 0<l<M.K
                scalar+=M.order(n,n,j-p,l)-W.f((i,p),(i,j))
        return top,top+scalar
    terms=[order(0,d),order(2,d+2),order(0,d+2),order(2,d)]
    a,b,c,e=[t[1] for t in terms]
    value=a+b-c-e
    assert value==expected==W.intervals(Y)[i,0,d]
    print('PASS',f,i,d,later,'(normalized,physical)',terms,'interval multiplicity',value,flush=True)
if __name__=='__main__':
    case('G',2,2,[(4,2),(6,2)],2)
    case('G',2,2,[(4,4),(6,4)],2)
    case('F',6,2,[(6,2),(8,4)],1)
    case('F',1,2,[(4,4),(6,4)],0)
