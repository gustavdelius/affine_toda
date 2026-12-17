"""Three sites per simple. One double and one simple internal link each.
Compare the sparse incidence formula, the binary recursion, and graded characters.
"""
from itertools import product
from incidence import (Mesh, exceptional, describe, Counter, word, s, a,b,
                       strata, evaluate, extreme, adjoint)
from boundary import Fast
from scan import checked

class Tree(Mesh):
    def arrows(self,X,t):
        D = {}
        for u,(i,p) in enumerate(X):
            for v,(j,q) in enumerate(X):
                L = self.basis(i,j,q-p-2)
                if L:
                    D[u,v] = dict(zip(L,(1,t)))
                    assert len(L)<=2
        assert len(X)==3 and sorted(map(len,D.values()))==[1,2]
        return D

    def equations(self,X,Y):
        Xs = tuple((self.star[i],p) for i,p in X)
        A,B = self.arrows(Y,a),self.arrows(Xs,b)
        cols,fields = [],[]
        for u,(j,q) in enumerate(Y):
            for v,(i,p) in enumerate(Xs):
                for w in self.basis(j,i,self.h+p-q):
                    c = Counter()
                    for (l,r),ar in A.items():
                        if r==u:
                            for t,k in ar.items():
                                for z,n in self.reduce(t+w[1:]).items():
                                    c[l,v,z]+=n*k
                    for (l,r),ar in B.items():
                        if v==l:
                            for t,k in ar.items():
                                for z,n in self.reduce(w+t[1:]).items():
                                    c[u,r,z]-=n*k
                    fields.append((u,v,w))
                    cols.append(c)
        rows = sorted(set().union(*cols))
        M = s.Matrix(len(rows),len(cols),lambda i,j:cols[j][rows[i]])
        return M,fields

def predict(E,X,Y):
    M,F = E.equations(X,Y)
    n,Z = evaluate(E,X,Y,M,F)
    r,fac = strata(M)
    assert len(F)-r==n
    S = Counter({Z:1})
    for g,e in fac:
        assert e==1 and s.degree(g,b)==1
        l,V = evaluate(E,X,Y,M.subs(b,-g.subs(b,0)/g.diff(b)),F)
        assert l==n+1
        S[V]+=1
    return (n,S),M,fac

def run():
    R = exceptional('F')
    E = Tree(R)
    q = Fast('E6',7)
    for p,r in product([1,3,5],[1,3,7]):
        X = word(((6,0),(3,7),(1,p)))
        Y = word(((3,3),(3,7),(5,r)))
        rows = checked(R,X,Y)
        C = {z:dict(g) for z,g,d in rows}
        for A,B,D in ((X,Y,C),(Y,X,{z:adjoint(g) for z,g in C.items()})):
            pred,M,fac = predict(E,A,B)
            h,S = extreme(D)
            print('TEST',describe(A),describe(B),'terms',len(D),'matrix',M,'factor',fac,
                  'order',h,'heads',[(describe(z),R.dimension(z),c) for z,c in S.items()],flush=True)
            assert pred==(h,S),(A,B,pred,h,S)
        assert C=={word(z):g for z,g in q.tensor(X,Y).items()}
        print('PASS',p,r,'both directions, dimensions and characters',flush=True)

if __name__=='__main__':
    run()
