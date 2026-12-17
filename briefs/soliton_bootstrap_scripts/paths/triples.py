"""x against top factor of y+z, where y is hit and z precedes y.
Compare normalized affine orders via standard suffix sweeps to path compositions."""
from active import *
def order(m,x,Y):
 i,p=x
 l=min([p]+[s for j,s in Y]);r=max([p]+[s for j,s in Y])
 S=m.seed(i,p-l,r-l)
 g=S.g(Counter((j,s-l) for j,s in Y));total=0
 for a,b,sides,same in S.moves:
    v=g.pop(a,0)
    if v>0 and a[0]==i and b[1]==p-l:total+=v
    g[b]=-v
    for z in(sides if v>0 else same):g[z]+=v
 return total
def prod(m,a,b):
 v={}
 for w,t in a.items():v=axpy(v,t,m.comp(w,b))
 return v
def test(name):
 m=Order(name);D={k:v for k,v in m.K.items()if v}
 stats=Counter();fail=[]
 for (i,j,d),K in D.items():
    x=i,0;y=j,d
    assert order(m,x,[y])==len(K)
    for (k,l,e),G in D.items():
        if l!=j:continue
        z=k,d-e
        Y=[y,z];p=rawpole(m,[x],Y)
        o=order(m,x,Y);assert 0<=o<=p
        W=m.B.get((i,k,d-e),[])
        f=active(m,W,m.z)
        # test h_gamma = postcomposition on the full or the primitive path space
        allw=[prod(m,u,{v:1}) for u in K for v in W]
        prim=[prod(m,u,v) for u in K for v in f]
        A=any(allw);B=any(prim)
        T=m.solve([x],[y])[1][k,d-e+m.d[k]]>0
        U,_=m.solve([x],Y)
        stats['count']+=1
        stats['unsat']+=p>o
        stats['wrong_full']+=A!=(p>o)
        stats['wrong_prim']+=B!=(p>o)
        stats['wrong_v']+=T!=(p>o)
        stats['wrong_dim']+=rank(prim)!=p-o
        if o==p:stats['wrong_word']+=U!=m.sweep([x],Y)
        if B!=(p>o)or o==p and U!=m.sweep([x],Y):fail.append((x,y,z,p,o,(A,B,T),fmt(U),fmt(m.sweep([x],Y))))
 print('RESULT',name,stats,'counterexamples',fail[:3])
if __name__=='__main__':
 for name in ['G2','C4','F4','B3','B6','C7']:test(name)
