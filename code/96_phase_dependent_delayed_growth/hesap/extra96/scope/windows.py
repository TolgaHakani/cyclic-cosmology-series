"""Run after scope.py, with the same argument."""
from pathlib import Path
import numpy as np
import csv,sys
d=Path(__file__).resolve().parent
a=np.load(d/'residual_series.npz')
z=np.load(Path(sys.argv[1])/'h96f_32/audit/k32.npz')
s=z['S'];t=a['t']
assert np.max(abs(z['t']-t))<1e-9
peak=t[s.argmax()];cross=t[np.flatnonzero(s>2)[0]]
assert peak==1173.8125 and cross==522.1875
low=a['low']**2;high=a['high']**2
rows=[]
for name,sel in [('all',t>=0),('before',t<cross),('from',t>=cross),('S_le_2',s<=2),('S_gt_2',s>2),('S_gt_6',s>6),('peak_pm12',abs(t-peak)<=12),('first_24',t<=24),('first_passage',(t>=504)&(t<=528)),('peak_block',(t>=1152)&(t<=1176))]:
    n=int(sum(sel))
    rows.append(dict(region=name,n=n,rms_high=np.sqrt(high[sel].mean()),rms_low=np.sqrt(low[sel].mean()),relative=np.sqrt(high[sel].sum()/low[sel].sum()),share_high=high[sel].sum()/high.sum(),share_low=low[sel].sum()/low.sum()))
    print(name,n,*[round(i,7) for i in list(rows[-1].values())[2:]])
assert np.isclose(rows[1]['share_high']+rows[2]['share_high'],1)
with (d/'windows.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
