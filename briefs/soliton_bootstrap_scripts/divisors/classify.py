"""python3 classify.py [D] at w=sqrt(D). Writes crossing pairs and diagrams."""
from extended import *
from second import candidates
import argparse
import math

def decomp(z):
    i,j,p=z
    out=[]
    for y,n in S.roots[z]:
        x=mul(sub(y,(0,min(spacing(i),spacing(j))*n)),2)
        out.append(('+' if x==p else '-')+f(y)+'#'+str(n))
    if p==cross(p):out[1]='-'+out[1][1:]
    return ' '.join(out)
def tag(z):return str(z[0])+str(z[1])+f(half(z[2]))
def core(g):
    es,p,cs=g
    return [key(es[i].s,es[j].s,y) for i,j,y,m in cs if m>0 and not es[i].excited() and not es[j].excited() and not es[i].br() and not es[j].br()]
def record(g):
    es,p,cs=g
    return [''.join(str(e.a) for e in es)+str(es[-1].b),
            ' '.join(e.name() for e in es),f(half(p)),
            ' '.join('%d%d%s^%d'%(i+1,j+1,('ref' if es[i].excited() or es[j].excited() else '')+(f(y) if y is not None else '*'),m) for i,j,y,m in cs),
            ' '.join(tag(z) for z in core(g)),
            ' '.join(tag(e.source()) for e in es if e.excited())]
def quality(g):
    es,p,cs=g
    return (sum(e.excited() for e in es),sum(max(0,m) for i,j,v,m in cs),sum(e.br() for e in es),len(es),simple(g))
def inventory(D,write=True):
    assert D>1 and isqrt(D)**2!=D
    S.D=D
    start()
    roots=S.roots
    for z,v in roots.items():
        i,j,y=z
        assert raw(i,j,y)==len(v)==raw(i,j,cross(y))
        assert all(inside(mul(k,2)) or k==T for k in get(i,j))
    check('Gamma and periodic-matrix orders equal both ladder counts at w=sqrt(%d)'%D,True)
    for ar in network(2).values():
        for e in ar:
            if e.br():
                assert central(e.s,e.a,e.l0)==1
            if e.excited():
                assert rescat(e,Edge(-1,-1,e.b,None,0,0,zero,zero,zero),zero)[0]==1
    check('both ways round each emitted singlet and our putative excited corners have simple poles',True)
    cls={}
    best={}
    for z,v in S.trees.items():
        if len(roots[z])==1:
            cls[z]='singlet' if any(type(x)==tuple for x in v) else 'fusion'
    first=set(cls)
    # Retain every allowed path, but build a noncircular closure before
    # admitting any of the shifted multiplets.
    plain=defaultdict(list);extra=defaultdict(list)
    for z,g in graphs(2):
        assert len(roots.get(z,[]))==obs(g) and z in roots,(z,g,obs(g))
        if any(e.excited() for e in g[0]):extra[z].append(g)
        else:plain[z].append(g)
    independent=Counter((z,len(es),p,expected((ns,es,p,cs))) for z,(ns,es,p,cs) in paths() if good((ns,es,p,cs)))
    assert independent==Counter((z,len(g[0]),g[1],obs(g)) for z,ls in plain.items() for g in ls)
    check('two enumerations of the unshifted diagrams agree. All %d + %d paths match external orders'%(sum(map(len,plain.values())),sum(map(len,extra.values()))),True)
    def closure():
        while True:
            choices={}
            for z,ls in plain.items():
                if z in cls:continue
                ok=[g for g in ls if all(h in cls for h in core(g))]
                if ok:choices[z]=min(ok,key=quality)
            if not choices:break
            for z,g in choices.items():
                best[z]=g
                cls[z]='nested' if core(g) else 'CT'
    closure()
    closed=set(cls)
    routes=candidates()
    primary={z for z in routes if max(z[:2])<=2 and z not in closed}
    known=closed|primary
    while True:
        choices={}
        for z,ls in plain.items():
            if z in known:continue
            ok=[g for g in ls if all(h in known for h in core(g))]
            if ok:choices[z]=min(ok,key=quality)
        if not choices:break
        for z,g in choices.items():
            best[z]=g
            cls[z]='E core'
            known.add(z)
    for z,ls in plain.items():
        if z not in cls:
            cls[z]='open core'
            best[z]=min(ls,key=lambda g:(sum(h not in known for h in core(g)),quality(g)))
    # Keep the side hypotheses disjoint from the sites they aim to explain.
    available={z for z in routes if z not in cls and not any(all(e.source() not in closed for e in g[0] if e.excited()) for g in extra[z])}
    assert primary<=available
    known|=available
    # Iterate without admitting cycles. A positive centre involving an
    # excited participant needs more than its pole order to close.
    def admitted(g):
        return all(e.source() in available for e in g[0] if e.excited())
    def resolved(g):
        return all(h in known for h in core(g)) and not any(m>0 and
                (g[0][i].excited() or g[0][j].excited() or g[0][i].br() or g[0][j].br())
                for i,j,v,m in g[2])
    while True:
        choices={}
        for z in roots:
            if z in known:continue
            ok=[g for g in plain[z]+extra[z] if admitted(g) and resolved(g)]
            if ok:choices[z]=min(ok,key=quality)
        if not choices:break
        for z,g in choices.items():
            cls[z]='E side'
            best[z]=g
            known.add(z)
    for z,ls in extra.items():
        if z not in cls:
            ok=[g for g in ls if admitted(g)]
            if ok:
                cls[z]='open core'
                best[z]=min(ok,key=quality)
    for z in roots:
        if z not in cls:cls[z]='candidate' if z in available else 'unresolved'
    print('independent formation sites',len(routes),'overlap with closed CT',len(set(routes)&closed),'elementary inputs',len(primary))
    for v in ['CT','nested','E core','open core','E side','candidate','unresolved']:
        print(v,dict(sorted(Counter(len(roots[z]) for z in roots if cls[z]==v).items())))
    print('full',len(roots),sum(1+(z[2]!=cross(z[2])) for z in roots),dict(sorted(Counter(len(y) for y in roots.values()).items())))
    print('classes',Counter(cls.values()))
    print('closed by shape',Counter((len(g[0]),any(e.br() for e in g[0])) for z,g in best.items() if z in closed))
    for z in roots:
        if len(roots[z])>=4:print('high',tag(z),cls[z],simple(best[z]))
    if not write:return
    prefix='sqrt%d'%D
    with open(prefix+'-routes.csv','w') as fp:
        a=csv.writer(fp)
        a.writerow(['key','class','shifted_i','partner_j','ground_k','level','breather_n','pole_quarters','B_k_angle_eighths','tau_over_pi','sigma_over_pi','permitted_as_side'])
        for z in sorted(routes):
            for e,n,u,tau,sigma in routes[z]:
                a.writerow([tag(z),cls[z],e.a,e.b,e.s,e.step[1]//(2*min(spacing(e.a),spacing(e.b))),n,f(half(cross(e.delta))),f(u),tau/pi,sigma/pi,int(z in available)])
    h=['path' ,'sides','phi_quarters','central_pairs_eighths_signed_orders','positive_ground_core_keys','excitation_sources']
    with open(prefix+'-poles.csv','w') as fp,open(prefix+'-graphs.csv','w') as fg,open(prefix+'-totals.csv','w') as ft:
        a,c,s=csv.writer(fp),csv.writer(fg),csv.writer(ft)
        a.writerow(['key','ij','t_quarters','cross_quarters','angle_over_pi','cross_over_pi','points','order','ladders','class','tree_or_overlap']+h)
        c.writerow(['key','order','shifted','admissible_excitation_sources']+h)
        classes=['singlet','fusion','CT','nested','E core','open core','E side','candidate','unresolved']
        s.writerow(['ij','pairs','points','1','2','3','4','5']+classes)
        for ij in sorted(L)+[None]:
            zs=[z for z in roots if ij==None or z[:2]==ij]
            s.writerow(['total' if ij==None else '%d%d'%ij,len(zs),sum(1+(z[2]!=cross(z[2])) for z in zs)]+[sum(len(roots[z])==k for z in zs) for k in range(1,6)]+[sum(cls[z]==k for z in zs) for k in classes])
        for z in sorted(roots):
            i,j,p=z
            desc=' '.join(('B%d.%d'%v if type(v)==tuple else str(v)) for v in S.trees.get(z,[]))
            a.writerow([tag(z),'%d%d'%(i,j),f(half(p)),f(half(cross(p))),theta(p)/pi,theta(cross(p))/pi,1+(p!=cross(p)),len(roots[z]),decomp(z),cls[z],desc]+(record(best[z]) if z in best else ['']*len(h)))
            for k,src in enumerate([plain,extra]):
                for g in src[z]:
                    c.writerow([tag(z),obs(g),k,int(all(e.source() in available for e in g[0] if e.excited()))]+record(g))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('D',nargs='?',type=int,default=11)
    inventory(ap.parse_args().D)
