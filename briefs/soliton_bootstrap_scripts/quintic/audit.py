"""Cross-check saved runs and verify the order table and the angular budget."""
from pathlib import Path
import re
from local_maps import *
import geometry as geo
def check_counts():
    for t,x in [(c,(0,1,0)),(w,(-1,2,0)),(T-w,(1,0,0)),(d,(0,2,1)),(T-d,(2,0,1)),
                (b,(0,2,0)),(T-b,(1,1,0)),(2*w,(0,0,0)),(d+half,(-1,1,0))]:
        require('structural UU count '+str(t),shape(t)==x,x)
    for t in points:
        require('order five '+str(t),sum(angular(t+a) for a in [c,0,0,-c])==5)
    # beta and gamma of the YV presentation
    beta=5*w/2+sy.Rational(1,4)
    gamma=w+sy.Rational(1,4)
    assert 2*gamma==T-d and 2*gamma+w==b and 2*gamma-w==c
    require('ordered YY arguments and VV regular',info(2*beta)==(0,None))
def check_corners():
    # Each base angle pair sums to u_{daughters}^{external}.
    charge=lambda i:[x for (j,k,s),x in geo.angles.items() if s==i]
    def positive(v):return v[0]>=0 and 2*v[0]+v[1]>0
    u,v=geo.add(geo.b,(0,4)),geo.add(geo.b,(0,6))
    require('U charged opening gap',geo.b in charge('U') and all(
            x==geo.b or positive(geo.sub(x,u)) for x in charge('U')),charge('U'))
    require('V charged opening gap',all(positive(geo.sub(x,v)) for x in charge('V')),charge('V'))
    require('singlet minima',geo.half(geo.add(geo.T,(0,4)))==u and geo.half(geo.add(geo.T,(0,8)))==v)
    require('acute UU corners',positive(geo.sub(geo.half(geo.b),geo.w)))
    require('UV sum exceeds full angle',positive(geo.sub(geo.add(geo.b,v),geo.T)))
def saved():
    for name,marker,num in [
            ('normalization','F lead vs direct',20),('image','cyclic annihilator 2509',2),
            ('scaling','two-sided h^5 limit',8),('fan','outgoing recoupling',4),
            ('links','signed crossing',8),('other','direct UV shifted',4),
            ('geometry','strict lift',20),('pair','affine alignment 3732',4),
            ('route','all six-vector outputs',2),('explore','test near',9),
            ('generic','UU leak',8)]:
        s=Path(name+'.log').read_text()
        require('current log '+name,'FAIL' not in s and 'Traceback' not in s and s.count(marker)==num,s.count(marker))
    rows=re.findall(r'UU leak (\S+) ratio .*? plus (\S+) minus (\S+)',Path('generic.log').read_text())
    for j,(l,a,bad) in enumerate(rows):
        require('direct route comparison '+str(j),float(l)<1e-7 and float(a)<1e-6 and float(bad)>1.9,a)
if __name__=='__main__':
    check_counts()
    check_corners()
    saved()
