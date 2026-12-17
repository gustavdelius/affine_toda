"""Independent comparison against the older truncated character algorithm."""
import sys
from pathlib import Path
from scan import records, word, checked, exceptional, pairs
from time import monotonic
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'characters'))
from fast import Fast
from binary import Ring, describe
from random import Random
from collections import Counter

def compare(f,n,qs):
    start = monotonic()
    name = 'E6' if f=='F' else 'D4'
    q = Fast(name,n)
    count = Counter()
    for X,Y,C in qs:
        w = max(p for i,p in X+Y)
        if w > n:
            continue
        calculated = {word(z):g for z,g in q.tensor(X,Y).items()}
        assert C==calculated,(X,Y,C,calculated)
        count[w] += 1
    print('PASS q,t-character check',name,dict(sorted(count.items())),round(monotonic()-start,3),flush=True)

def other():
    rng = Random(96002)
    for typ,n in [('A1',6),('A4',7),('D5',6),('E6',6)]:
        q = Fast(typ,n)
        h = {'A1':2,'A4':5,'D5':8,'E6':12}[typ]
        R = Ring(q.ar,h)
        colour = {1:0}
        for i in q.I:
            for j in q.ar[i]:
                colour[j]=1-colour[i]
        slots = [(i,p) for i in q.I for p in range(n+1) if colour[i]==p%2]
        for k in range(40):
            X,Y = [word(rng.choices(slots,k=r)) for r in (2+k%2,2+(k//2)%2)]
            assert R.tensor(X,Y)=={word(z):f for z,f in q.tensor(X,Y).items()},(typ,X,Y)
            if R.straight.cache_info().currsize>45000:
                R.straight.cache_clear()
        print('PASS arbitrary labels',typ,40,flush=True)

if __name__=='__main__':
    compare('G',12,records('G.jsonl'))
    compare('F',int(sys.argv[1]),records('F.jsonl'))
    other()
