"""Prune the ordered standard calculation by coordinatewise upper bounds on remaining terms."""
from qt import *
def order(X):return tuple(sorted(X,key=lambda ip:ip[::-1]))
class Fast(Qt):
 @lru_cache(None)
 def bounds(self,x):
    U=Counter()
    for v in self.fundamental(x):
        for k,b in self.mon((x,),v).items():
            if b>U[k]:U[k]=b
    return U
 @lru_cache(maxsize=3000)
 def word(self,Q):
    U=Counter()
    for x in Q:U.update(self.bounds(x))
    avail=[]
    for x in Q:
        V=self.bounds(x)
        G=[]
        for w,g in self.fundamental(x).items():
            m=self.mon((x,),w)
            if all(b>=V[k]-U[k] for k,b in m.items()):G.append((w,g,m))
        avail.append(G)
    # tightened upper bounds on the tails
    vs=[]
    U=Counter()
    for G in reversed(avail):
        V=Counter()
        for w,g,m in G:
            for k,b in m.items():
                if b>V[k]:V[k]=b
        vs.append(V)
        U.update(V)
    R=identity;X=()
    for x,G in zip(Q,avail):
        U.subtract(vs.pop())
        # find the admissible terms in G by bitsets
        bad=defaultdict(int);exc=defaultdict(int)
        for j,(w,g,m) in enumerate(G):
            for k,b in m.items():
                if b<0:bad[k,b]|=1<<j
                else:exc[k,b]|=1<<j
        neg=defaultdict(int)
        for (k,b),h in bad.items():
            if b+U[k]<0:neg[k]|=h
        test=defaultdict(list)
        for (k,b),h in [*bad.items(),*exc.items()]:test[k].append((b,h))
        allowed={}
        allmask=(1<<len(G))-1;S={}
        for v,f in R.items():
            a=self.mon(X,v)
            bits=allmask
            for k,h in neg.items():
                if k not in a:bits&=~h
            for k,b in a.items():
                if not bits:break
                u=-(b+U[k])
                if (k,u) not in allowed:
                    h=0 if u>0 else allmask
                    for r,j in test[k]:
                        if r>=u:h|=j
                        else:h&=~j
                    allowed[k,u]=h
                bits&=allowed[k,u]
            while bits:
                t=bits&-bits;bits-=t
                w,g,m=G[t.bit_length()-1]
                aug(S,union(v,w),mul(f,g,self.power(X,v,(x,),w)))
        X=union(X,(x,));R=S
        if not R:break
    self.traces['std']+=1
    self.traces['terms']+=len(R)
    return R
 def std(self,X,dom=True):
    return self.word(order(X)) if dom else super().std(X,dom)
 def tensor(self,X,Y):
    X=tuple(sorted(X));Y=tuple(sorted(Y));W=union(X,Y)
    R={}
    for v,f in self.canonical(X)[1].items():
        A=self.label(X,v)
        for w,g in self.canonical(Y)[1].items():
            B=self.label(Y,w)
            h=mul(f,g,self.power(X,v,Y,w))
            for u,p in self.word(order(A)+order(B)).items():
                aug(R,union(union(v,w),u),mul(h,p))
    return self.decompose(W,R)
if __name__=='__main__':
 from time import monotonic
 for typ,i,s in [('A1',1,2),('D4',2,4),('D5',3,6),('E6',3,4),('E6',3,6),('E6',3,8)]:
    t=monotonic()
    q=Fast(typ,s)
    X=((i,0),(i,s))
    C=q.tensor(X,X)
    assert C==Qt.tensor(q,X,X) if s<=4 else True
    print(typ,s,"square",len(C),q.traces,round(monotonic()-t,2),[(fmt(k),poly(f))for k,f in C.items()],flush=True)
