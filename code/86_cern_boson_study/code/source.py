"""Binary retained signal, hypothetical coupling and observationally matched control."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import csv
D=Path(__file__).resolve().parents[1]/'results'
D.mkdir(exist_ok=True)

def run():
    rows=[]
    for t in [F(0),F(1,2),F(4,5),F(1)]:
        for b in [F(0),F(1,2),F(1)]:
            joint={}
            for mode,do in product(('uses','bypass'),(None,-1,1)):
                obs={};total=F(0)
                for s,n,v in product((-1,1),repeat=3):
                    p=(1+t*n)*(1+b*v)/8
                    m=s*n if do is None else do
                    y=(m if mode=='uses' else s*n)*v
                    obs[s,m,y]=obs.get((s,m,y),F(0))+p
                    total+=p
                assert total==1
                joint[mode,do]={k:p for k,p in obs.items() if p}
            assert joint['uses',None]==joint['bypass',None]
            mean=lambda d:sum(y*p for (s,m,y),p in d.items())
            effect=lambda mode:mean(joint[mode,1])-mean(joint[mode,-1])
            corr=sum(s*y*p for (s,m,y),p in joint['uses',None].items())
            assert corr==b*t and effect('uses')==2*b and effect('bypass')==0
            rows.append([t,b,corr,effect('uses'),effect('bypass')])
    with (D/'source.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['t','b','correlation','effect_uses','effect_bypass']);w.writerows(rows)
    print('12 causal comparisons verified.')
if __name__=='__main__':run()
