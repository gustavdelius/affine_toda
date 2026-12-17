"""Build a per-position evidence index, and audit the counts in the report."""
import csv
from pathlib import Path
from collections import Counter
from itertools import product
from incidence import Mesh, exceptional, oriented, extreme, describe
from boundary import read
from rotate import bare,rotate

def result_rows(f):
    with open(f+'-predictions.csv') as file:
        return {(read(row['X']),read(row['Y'])):row for row in csv.DictReader(file)}

def verify(f):
    R = exceptional(f)
    E = Mesh(R)
    for i,j in product(R.adj,repeat=2):
        assert not E.quotient(i,j,R.h-1)[0]
    print('PASS',f,'mesh vanishes by relations in degree',R.h-1)
    cases = result_rows(f)
    direct = {}
    stats = Counter()
    for X,Y,C in oriented(f,9 if f=='F' else 12):
        d,S = extreme(C)
        assert max(S.values())==1
        stats[d,len(S)]+=1
        direct[X,Y] = 'scan'
        if (X,Y) in cases:
            row = cases[X,Y]
            assert int(row['order'])==d
            assert {describe(z) for z in S}=={w for w in (row['generic'],row['extra']) if w}
    if f=='F':
        assert stats==Counter({(0,1):78,(0,2):99,(1,1):601,(1,2):30,(2,1):307,(3,1):50})
        with open('boundary.log') as file:
            for line in file:
                t=line.split()
                if t[:2]==['PASS','span']:
                    continue
                assert t[0]=='PASS'
                key = read(t[1]),read(t[2])
                assert cases[key]['order']==t[3] and cases[key]['extra']
                direct[key]='boundary'
    print('PASS',f,'ordered scan',sum(stats.values()),dict(sorted(stats.items())))
    for filename in ['stress','partner']:
        with open(filename+'.log') as file:
            for line in file:
                t=line.split()
                if t[0]=='CASE':
                    key=read(t[1]),read(t[2])
                if t[0]=='PASS' and 'leading' in t and key in cases:
                    assert cases[key]['order']==t[t.index('leading')+1]
                    assert all(z in line for z in [cases[key]['generic'],cases[key]['extra']])
                    direct.setdefault(key,filename)
    report = Counter()
    with open(f+'-evidence.csv','w') as file:
        fields=['X','Y','span','order','generic','extra','order_check','image_check','mixed_factor']
        wr=csv.DictWriter(file,fieldnames=fields,lineterminator='\n',extrasaction='ignore')
        wr.writeheader()
        for (X,Y),row in cases.items():
            A,B=rotate(X,Y,R.h,E.star)
            m,n=bare(R,X,Y),bare(R,A,B)
            assert m-int(row['order'])==n-int(cases.get((A,B),{}).get('order',0))
            image=direct.get((X,Y),'prediction')
            source=image
            if image=='prediction':
                if (A,B) in direct:
                    source='crossing'
                elif not n:
                    source='empty rotated source'
            report[source,image,bool(row['extra'])]+=1
            wr.writerow(dict(row,order_check=source,image_check=image))
    print('PASS',f,'evidence',dict(report))
    if f=='F':
        assert sum(n for (src,img,extra),n in report.items() if extra and img!='prediction')==149
        assert sum(n for (src,img,extra),n in report.items() if src=='prediction')==3114
        assert all(src!='prediction' for src,img,extra in report if extra)
    else:
        assert len(cases)==7 and all(img!='prediction' for src,img,extra in report)
if __name__=='__main__':
    verify('G')
    verify('F')
