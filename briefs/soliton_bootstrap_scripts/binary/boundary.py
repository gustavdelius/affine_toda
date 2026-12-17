"""Check each predicted split at span 10 using the older character computation."""
import csv, re, sys, time
from pathlib import Path
from binary import word, Counter, describe
from scan import extreme
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'characters'))
from fast import Fast
def read(z):
    return tuple((int(i),int(p)) for i,p in re.findall(r'(\d+)\[(\d+)\]',z))
if __name__=='__main__':
    q = Fast('E6',10)
    start = time.monotonic()
    count = Counter()
    with open('F-predictions.csv') as file:
        for row in csv.DictReader(file):
            if row['span']!='10' or not row['extra']:
                continue
            X,Y = read(row['X']),read(row['Y'])
            n = int(row['order'])
            S = Counter([read(row['generic']),read(row['extra'])])
            C = {word(z):f for z,f in q.tensor(X,Y).items()}
            assert extreme(C)==(n,S)
            print('PASS',describe(X),describe(Y),n,len(C),'labels',round(time.monotonic()-start,1),flush=True)
            count[n]+=1
    print('PASS span 10 predicted splits',dict(count))
