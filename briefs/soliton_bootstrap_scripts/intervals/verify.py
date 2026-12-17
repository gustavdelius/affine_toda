"""Independent integer tests of the recurrence, two cancellation counts and inversion."""
from diagrams import Fold,label,Counter,cache
from wave import probe_order,probe_inverse,pos,neg
from random import Random
from sweep import Sweep
from itertools import combinations,product

def complement(M):
    n=0;stats=Counter()
    for x,b,c in M.triples():
        o,word=M.actual(x,(b,c))
        D=M.comp(b,c)
        predicted=M.F(x,b)+sum(M.F(x,z) for z in D)
        R=M.window(x[0]).solve([x],[b,c])
        assert R.order==predicted==o and R.output==Counter(word)
        stats[R.bare-o]+=1
        n+=1
    print('PASS complementary pair, tropical sweep and image',M.name,n,'loss',sorted(stats.items()),flush=True)

def test(M,seed):
    W=M.window(1)
    random=Random(seed)
    total=0;cnt=0;active=0
    for d in [M.h-1,M.h+2,2*M.h+1]:
        S=Sweep(M.name,1,0,d)
        for _ in range(32):
            Y=Counter(random.choices(S.seq,k=random.randrange(2,13)))
            boxes=[(i,p%2,p) for i,p in random.choices(S.seq,k=3)]
            X=Counter((i,s) for i,a,b in boxes for s in range(a,b+1,2))
            U=W.solve(X,Y)
            assert U.output==S.head(X,Y)
            I=W.intervals(Y)
            assert W.decode(I)==Y
            D=lambda i,p,t:probe_order(I,(i,p,t)) if t>=p else 0
            assert U.order==sum(D(*K) for K in boxes)
            assert W.product(boxes,Y)==(U.order,U.output)
            assert W.product(reversed(boxes),Y)==(U.order,U.output)
            u=W.forward(Y,d)
            for (i,p,k),v in u.items():
                t=p+2*k-2
                a=D(i,p,t)+D(i,p+2,t+2)
                assert pos(v)==a-D(i,p,t+2)-D(i,p+2,t)
                assert neg(v)==a+Y[i,p]-Y[i,t+2]-sum(D(j,p+1,t+1) for j in W.adj[i])
                cnt+=1
            # Compute the same lost order via the last-letter formula.
            loss=0
            for i,p,t in boxes:
                loss+=sum(W.f((i,r),y)*a for y,a in Y.items() for r in range(p,t,2))
                loss+=sum(v for (j,r,s),v in I.items() if i==j and r<p<=t<=s)
            assert loss==U.bare-U.order
            active+=int(loss>0)
            total+=1
    print('PASS',M.name,total,'prefix inputs, lost',active,'signed cells',cnt,flush=True)

def inverse(M):
    W=M.window(1);rand=Random(M.h)
    n=0
    # Unknown coherent site scalars, across the entire formal lattice.

    for _ in range(10):
        Y=Counter(rand.choices(W.slots(M.h-1),k=5))
        def weight(i,p):
            return ((31*i-13*p)**2%11)-5
        @cache
        def D(i,p,t):
            if t<p:return 0
            return W.probe((i,p,t),Y)[0]+sum(weight(i,r) for r in range(p,t+1,2))
        # Include all possible ends and one extra boundary on each side.
        I=Counter()
        for i in W.vertices:
            for p in range(-M.h-2, M.h+1):
                if p%2!=W.color[i]:continue
                for t in range(p,M.h+1,2):
                    # The signed data stand in for the divisor of an arbitrary
                    # additive product of scalar factors on the constituent legs.
                    v=probe_inverse(D,i,p,t)
                    if v:I[i,p,t]=v
                    n+=1
        assert W.decode(I)==Y and W.intervals(Y)==I
    print('PASS inverse from signed orders with unknown additive scalars',M.name,n,'rectangles')
if __name__=='__main__':
    for i,(f,n) in enumerate([('G',2),('F',4),('B',5),('C',5)]):
        M=Fold(f,n)
        complement(M)
        test(M,i+1)
        if f in 'GF':inverse(M)
