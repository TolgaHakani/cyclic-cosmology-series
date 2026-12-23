"""Recompute all order reversals at fixed horizons and thresholds. Run with path to extracted IX as argv[1]."""
from pathlib import Path
import csv,sys
import numpy as np
data=Path(sys.argv[1])/"h96f_32"
out=Path(__file__).resolve().parent
with (data/"test32.csv").open() as f:six=list(csv.DictReader(f))
assert len(six)==6
runs={}
for r in six:
    with np.load(data/'audit'/(r['name']+'.npz')) as z:
        x=r['name']
        np.testing.assert_allclose(z['t'],np.arange(16897)/16,rtol=0,atol=1e-9)
        assert abs(float(z['N0'])-float(r['N0']))<1e-13
        runs[x]=np.maximum.accumulate(z['S'])
def write(name,rows):
    with (out/name).open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
a,b=six[2:4]
assert float(a['xi'])<float(b['xi']) and float(a['N0'])<float(b['N0'])
assert a['sl']=='0' and b['sl']=='1'
p,r=runs[a['name']],runs[b['name']]
print(a['name'],b['name'],p[-1],r[-1])
print('margins',2-r[-1],p[-1]-6,float(b['N0'])-float(a['N0']))
report=[]
for L in (528,672,744,840,852,960,1056):
 for q in (2,4,6):
    vals=np.array([runs[r['name']][16*L] for r in six])
    passed=vals>q
    if L==1056: assert list(passed)==[False,False,True,False,True,True]
    for x in ('xi','N0'):
        xs=np.array([float(a[x]) for a in six])
        pairs=[(i,j) for i in range(6) for j in range(6) if xs[i]<xs[j] and passed[i] and not passed[j]]
        order=np.argsort(xs)
        losses=[sum(passed[order[:k]])+sum(~passed[order[k:]]) for k in range(7)]
        report.append(dict(L=L,q=q,measure=x,passed=''.join('1' if p else '0' for p in passed),inversions=len(pairs),min_misclassified=int(min(losses)),pair_inversion=int((2,3) in pairs),min_required_peak_change=min(p[16*L]-q,q-r[16*L]) if (2,3) in pairs else ''))
write('ordering.csv',report)
for m in [2,4,6]:
    print(m,'first adjacent inversion',np.flatnonzero((p>m)&(r<=m))[0]/16)
