"""A separate test using path multiplication in the mesh algebra, over QQ.
Two two-letter resonant inputs. Independent of binary.py's straightening.
"""
from functools import cache
from itertools import product, combinations
from collections import Counter
import sympy as s
from binary import word, describe, exceptional, adjoint
from scan import records, extreme

a,b,x,y = s.symbols('a b x y')

class Mesh:
    def __init__(self, R):
        self.G,self.h = R.adj,R.h
        self.star = {i:next(j for j in R.adj if R.c(i,j,R.h-1)) for i in R.adj}
        for i,j,d in product(self.G,self.G,range(self.h)):
            assert len(self.basis(i,j,d))==R.c(i,j,d+1)

    @cache
    def quotient(self,i,j,d):
        paths = tuple((i,)+p for k in self.G[i] for p in self.basis(k,j,d-1))
        rows = []
        for p in self.basis(i,j,d-2):
            rel = Counter()
            for k in self.G[i]:
                rel.update({(i,)+w:c for w,c in self.reduce((k,)+p).items()})
            rows.append([rel[v] for v in paths])
        M,piv = s.Matrix(len(rows),len(paths),sum(rows,[])).rref()
        free = [t for t in range(len(paths)) if t not in piv]
        D = {paths[t]:{paths[l]:-M[r,l] for l in free if M[r,l]} for r,t in enumerate(piv)}
        D.update({paths[l]:{paths[l]:1} for l in free})
        return tuple(paths[l] for l in free),D

    def basis(self,i,j,d):
        if d<=0 or d>=self.h-1:
            return ((i,),) if d==0 and i==j else ()
        return self.quotient(i,j,d)[0]

    @cache
    def reduce(self,p):
        if len(p)==1:
            return {p:1}
        if len(p)>=self.h:
            return {}
        D = self.quotient(p[0],p[-1],len(p)-1)[1]
        c = Counter()
        for w,t in self.reduce(p[1:]).items():
            c.update({u:t*v for u,v in D[(p[0],)+w].items()})
        return {u:t for u,t in c.items() if t}

    def internal(self,U):
        (i,p),(j,q) = U
        return self.basis(i,j,q-p-2)

    def equations(self,X,Y):
        Xs = tuple((self.star[i],p) for i,p in X)
        A,B = self.internal(Y),self.internal(Xs)
        assert 2<=len(A)<=3 and 2<=len(B)<=3
        cols = []
        fields = []
        for u,(j,q) in enumerate(Y):
            for v,(i,p) in enumerate(Xs):
                for w in self.basis(j,i,self.h+p-q):
                    c = Counter()
                    if u==1:
                        for t,g in zip(A,(1,a,x)):
                            for z,r in self.reduce(t+w[1:]).items():
                                c[0,v,z]+=r*g
                    if v==0:
                        for t,g in zip(B,(1,b,y)):
                            for z,r in self.reduce(w+t[1:]).items():
                                c[u,1,z]-=r*g
                    cols.append(c)
                    fields.append((u,v,w))
        rows = sorted(set().union(*cols))
        M = s.Matrix(len(rows),len(cols),lambda i,j:cols[j][rows[i]])
        return M,fields,(len(A),len(B))

    def probe(self,X,Y,fields,gamma):
        out = Counter(X+Y)
        for t in range(X[0][1]+2,Y[-1][1]+1):
            for k in self.G:
                columns = []
                for u,(j,q) in enumerate(Y):
                    for z in self.basis(k,j,q-t):
                        c = Counter()
                        for (l,v,w),g in zip(fields,gamma):
                            if l==u and g!=0:
                                for p,r in self.reduce(z+w[1:]).items():
                                    c[v,p]+=g*r
                        if c:
                            columns.append(c)
                if columns:
                    r = generic_rank(columns)
                    out[k,t]-=r
                    out[k,t-2]-=r
                    for i in self.G[k]:
                        out[i,t-1]+=r
        assert min(out.values(),default=0)>=0,(X,Y,out)
        return word(out.elements())

def generic_rank(columns):
    rows = sorted(set().union(*columns))
    M = s.Matrix(len(rows),len(columns),lambda i,j:columns[j][rows[i]])
    # Rank over the function field, including the coefficients of gamma.
    return M.to_DM().to_field().rank()

def strata(M):
    rank = M.to_DM().to_field().rank()
    if not rank:
        return 0,[]
    D = 0
    for rows in combinations(range(M.rows),rank):
        for cols in combinations(range(M.cols),rank):
            f = M.extract(rows,cols).det(method='domain-ge')
            if f:
                D = s.gcd(D,f)
                if not D.free_symbols:
                    return rank,[]
    factors = [(g,e) for g,e in s.factor_list(D)[1]
               if g.free_symbols & {a,x} and g.free_symbols & {b,y}]
    return rank,factors

def evaluate(mesh,X,Y,M,fields):
    # Independent variables for all kernel directions.
    K = M.to_DM().to_field().nullspace().to_Matrix()
    g = s.symbols('z:'+str(K.rows))
    vec = [
        s.cancel(sum(t*K[j,i] for j,t in enumerate(g))) for i in range(M.cols)]
    return K.rows,mesh.probe(X,Y,fields,vec)

def oriented(f,width):
    for X,Y,C in records(f+'.jsonl'):
        if max(p for i,p in X+Y)<=width:
            yield X,Y,C
            if X!=Y:
                yield Y,X,{w:adjoint(g) for w,g in C.items()}

def test(f,width,limit):
    mesh = Mesh(exceptional(f))
    totals,extras = Counter(),Counter()
    for X,Y,C in oriented(f,width):
        M,fields,internal = mesh.equations(X,Y)
        if max(internal)>limit:
            continue
        h,Z = extreme(C)
        rank,factors = strata(M)
        n,W = evaluate(mesh,X,Y,M,fields)
        assert h==n==M.cols-rank and W in Z,(X,Y,h,Z,n,W)
        S = Counter({W:1})
        for g,e in factors:
            t = next(t for t in (b,y) if s.degree(g,t)==1)
            value = s.cancel(-g.subs(t,0)/g.diff(t))
            Ms = M.subs(t,value).applyfunc(s.cancel)
            l,V = evaluate(mesh,X,Y,Ms,fields)
            S[V]+=1
            extras[internal,str(g),e,l-n]+=1
            if f=='G' or X==((6,0),(3,7)) and Y==((3,3),(3,7)):
                print('PENCIL',describe(X),describe(Y),fields,M,'factor',g,'orders',n,l,
                      'labels',describe(W),describe(V),flush=True)
        k = (max(internal),h,len(Z),len(factors),S==Z)
        totals[k]+=1
        if S!=Z and totals[k]<=3:
            print('DIFF',X,Y,h,Z,'model',S,'fields',fields,M,flush=True)
    print('CENSUS',f,width,sum(totals.values()),dict(sorted(totals.items())),flush=True)
    print('DIVISORS',dict(extras),flush=True)
    print('PASS' if all(k[-1] for k in totals) else 'FAIL','divisor model',f,flush=True)

if __name__=='__main__':
    import sys
    test(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
