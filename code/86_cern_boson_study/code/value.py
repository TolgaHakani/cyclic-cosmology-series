"""Exact finite-output checks of the accuracy and payoff envelopes."""
import csv
from fractions import Fraction as F
from pathlib import Path
from itertools import product
OUT=Path(__file__).resolve().parents[1]/'results'
OUT.mkdir(exist_ok=True)
fees=(6,7,9,10)
def h(t):return (max(F(1),3*t)+max(F(2),3*t))/4
def upper(t):return 3*(1+t)/4

def channel(p,q):
    assert sum(p)==sum(q)==1
    t=sum(abs(a-b) for a,b in zip(p,q))/F(2)
    # Sum over the two signs (prior 1/2) and the four equally weighted fees.
    value=F(0); accuracy=F(0); via_posterior=F(0)
    for a,b in zip(p,q):
        if a+b==0:continue
        via_posterior+=(a+b)*h(abs(a-b)/(a+b))/2
        for f in fees:
            v=a*(11-f)+b*(5-f)
            value+=max(F(0),v)/8
            accuracy+=max(a,b)/8
    assert accuracy==(1+t)/2 and h(t)<=value<=upper(t) and value==via_posterior
    return t,accuracy,(accuracy+1)/2,value

def run():
    curves=[]
    for j in range(121):
        t=F(j,120)
        c=(1+t)/2
        b=channel((c,1-c),(1-c,c))
        e=channel((t,0,1-t),(0,t,1-t))
        assert b[:3]==e[:3] and b[-1]==h(t) and e[-1]==upper(t)
        curves.append([*b,e[-1]])
    with (OUT/'value.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['tv','A_max','W_max','V_min','V_max']);w.writerows(curves)
    # 91 probability vectors on the 1/12 mesh, all 91^2 ordered pairs.
    vectors=[(F(i,12),F(j,12),F(12-i-j,12)) for i in range(13) for j in range(13-i)]
    tallies={}
    for p,q in product(vectors,repeat=2):
        t,a,w,v=channel(p,q);tallies.setdefault(t,[]).append(v)
    assert sum(map(len,tallies.values()))==8281
    with (OUT/'ternary.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['tv','ordered_pairs','min_observed','max_observed','min_proved','max_proved'])
        for t,vs in sorted(tallies.items()):w.writerow([t,len(vs),min(vs),max(vs),h(t),upper(t)])
    print('8,281 ternary channels and 121 points on both sharp envelopes verified.')
if __name__=='__main__':run()
