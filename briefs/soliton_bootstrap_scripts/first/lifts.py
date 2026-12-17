"""Independent shift, search and finite-obstruction checks at fixed T."""
from collections import Counter
from pathlib import Path
from itertools import product
import re
import sympy as s
from blocks import (T, w, half, seed, standard, pair, translate_pair, inverse,
                    normal, vector, cds, check)

def ratio(a,k):
    return [u for j in range(min(0,k)+1,max(0,k)+1) for u in
            (pair(a+j) if k>0 else inverse(pair(a+j)))]
def bb(raw):
    return raw*2+translate_pair(raw,T-1)
def moments(raw):
    # Exponents of individual sinh factors modulo 2T, then along unit lines.
    sums=Counter()
    first=Counter()
    for y in raw:
        for f in (-1,1):
            z=s.expand(f*y)
            m=z.coeff(w)
            b=z.subs(w,0)-3*(m//12)
            line=(m%12,b%1)
            sums[line]+=f
            first[line]+=f*b
    return {k:v for k,v in sums.items() if v},{k:v for k,v in first.items() if v}
def main():
    target=normal(cds(2,2))
    older=vector(standard)
    change=ratio(standard[0],-1)+ratio(standard[1],-1)
    check("Z lowers exactly the first two lifts",normal(older+bb(change))==target)
    check("Z self-fusion including constant",normal(translate_pair(change,T/3))==normal(change))
    check("one factor alone breaks self-fusion",normal(translate_pair(change[:2],T/3))!=normal(change[:2]))
    bad=inverse(pair(standard[0]+1)+pair(standard[1]+1))
    check("repeating the +1 factor backwards misses j=0",normal(older+bb(bad))!=target)
    matches=[]
    for ks in product(range(-2,3),repeat=3):
        raw= sum([ratio(a,k) for a,k in zip(standard,ks)],[])
        lifted=vector([standard[i]+k for i,k in enumerate(ks)]+[T])
        exact=normal(older+bb(raw))
        assert normal(lifted)==exact
        for cdd in (0,1,-1):
            if normal(older+bb(raw+([cdd*T/2] if cdd else [])))==target:
                matches.append((ks,cdd))
    print("matches to S22 at Hb (shifts, extra sign block)",matches)
    check("125 shift identities and j=0 recovered among 375 tests",((-1,-1,0),0) in matches)
    # The first search uses H in {cT/y : y a positive block, c=1..6}.
    poles=[y for y in target[1] if y.subs(w,3)>0]
    needed=[k*(w+half)/2 for k in range(1,7)]
    print("positive y",poles)
    check("best_match misses H_b on the unshifted j=0 input",set(poles).isdisjoint(needed))
    # The broader interpolation in f4search does include this H:
    # x=H/3-2 from [H/3-3], x T/H=T/3-2T/H=w.
    check("affine pole alignment recovers H_b",w in poles and s.simplify(2*T/(T/3-w)-2*T/(w+half))==0)
    found=[]
    for n in range(-32,33):
        shift=s.Rational(n,8)
        for i in range(1,5):
            if normal(cds(i,i,(w+shift)/2))==target:
                found.append((i,shift))
    print("diagonal target identities on 1/8 grid (particle,s)",found)
    check("unique on the indicated grid, symbolic w",found==[(2,half)])
    # Check printed decimal list at its own w only, never use this w for modules.
    path=Path(__file__).resolve().parents[3]/'code/rmatrix/smatrix/out/f4breather_0,0.5,1,1.5.txt'
    data=path.read_text()
    args,sg=re.search(r'ours: *\[([^\]]+)\] +(-?1)',data).groups()
    W=s.Rational(237,100)
    prints=[s.Rational(t) for t in args.split()]
    check("archived sign and all 14 printed arguments",int(sg)==target[0] and
          sorted(y.subs(w,W) for y in target[1])==prints and len(prints)==14)
    check("short candidate list misses H_b also at archived w",
          set(prints).isdisjoint(y.subs(w,W) for y in needed))
    check("printed list differs at both alternate H values",
          all(sorted(y.subs(w,W) for y in normal(cds(i,i,(w+k)/2))[1])!=prints
              for k in (0,1) for i in range(1,5)))
    # For any finite crossing-unitary CDD factor the breather difference is
    # a second difference in steps of 1. Its line sums and first moments vanish.
    m0,m1=moments(cds(1,1,(w+1)/2)+inverse(older))
    print("S11 obstruction: nonzero line counts",len(m0),len(m1),"example",next(iter(m0.items())))
    check("the original S11 target fails the necessary moment condition",bool(m0 or m1))
    check("S22 target passes both moment conditions",moments(cds(2,2)+inverse(older))==({},{}))

if __name__=='__main__':
    main()
