"""TH-000, 5→6. Deterministic model comparison, not a physical experiment.
Run: python3 gecis.py .  Standard library only (Python 3.10+).
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from collections import Counter
import csv, json
out=Path(__file__).resolve().parent
G=(4,8,12,16); C=tuple(range(1,16,2)); Z=(0,1)
W=(F(1,2),F(2)); Q=(F(1,4),F(1))
def choice(g,c,w): return int(w*g>c)   # ties conserve energy
def score(rows,field): return sum(t[field]==t['deger'] for t in rows)
def save(file,items):
    with (out/file).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(items[0]));w.writeheader();w.writerows(items)
def run(g,c,z,lamp,q=None):
    return dict(g=g,c=c,z=z,lamba=lamp,
        deger=choice(g,c,W[z]),isaret=choice(g,c,W[lamp]),
        tek_esik=choice(g,c,1),
        sabit_kural=int((g>2*c) if z==0 else (2*g>c)),
        sabit_deger_risk=choice(g,c,2*(Q[z] if q is None else q)))
def block(mode):
    return [run(g,c,z,z if mode=='uyum' else 1-z, F(1,2) if mode=='ara' else None)
        for g,c,z in product(G,C,Z)]
u,b,m=[block(k) for k in ('uyum','ters','ara')]
save('kartlar.csv',[dict(kosul=n,**r) for n,rr in [('uyum',u),('ters',b),('ara',m)] for r in rr])
summary={mode:{k:score(rows,k) for k in ('isaret','tek_esik','sabit_kural','sabit_deger_risk')}
    for mode,rows in [('uyum',u),('ters',b),('ara',m)]}
# Each interval's lower endpoint is open (strict choice) and upper closed.
intervals=[]
for z in Z:
    a=max(F(r['c'],r['g']) for r in b if r['z']==z and r['deger'])
    h=min(F(r['c'],r['g']) for r in b if r['z']==z and not r['deger'])
    assert a<W[z]<=h
    intervals.append([str(a),str(h)])
# Sweep all distinct threshold behaviours, allowing even constants.
limits=sorted({F(c,g) for g,c in product(G,C)})
opts=[F(0)]+[(x+y)/2 for x,y in zip(limits,limits[1:])]+[limits[-1]+1]+limits
best=max(sum(choice(r['g'],r['c'],w)==r['deger'] for r in b) for w in opts)
diff=sum(choice(g,c,W[0])!=choice(g,c,W[1]) for g,c in product(G,C))
assert diff==18 and best==64-diff==46 and score(b,'isaret')==64-2*diff==28
assert score(b,'sabit_deger_risk')==64 and score(m,'sabit_deger_risk')==46
assert score(m,'sabit_kural')==64
# Probe grid distinct from the design. Projection assumes identical original thresholds.
new=[run(g,c,z,h) for g,c,z,h in product(range(1,33),range(1,65),Z,Z)
    if g not in G or c not in C]
assert all(r['deger']==r['sabit_kural']==r['sabit_deger_risk'] for r in new)
# Rational family of observationally equivalent constant-value / variable-risk models
scales=[F(a,2) for a in range(4,25)]
for w in scales:
    for z in Z:
        p=W[z]/w
        assert 0<=p<=1 and w*p==W[z]
# Distinct thresholds compatible with the original cards, opposed on a new test
assert all(choice(r['g'],r['c'],F(11,20) if r['z']==0 else 2)==r['deger'] for r in b)
assert choice(40,21,F(1,2))==0 and choice(40,21,F(11,20))==1
extra=dict(her_koldaki_kart=64,degisen_cift=diff,cift_sayisi=32,
    tek_sabit_agirlik_en_iyi=best,agirlik_araliklari=intervals,ek_girdi=len(new),
    ek_girdide_uyusmazlik=0,sabit_deger_ornek_sayisi=len(scales),ornek_ayirici_kart=[40,21,0])
s=json.dumps(dict(uyum_sayilari=summary,denetimler=extra),ensure_ascii=False,indent=2)
(out/'sonuc.json').write_text(s+'\n',encoding='utf8')
print(s)
