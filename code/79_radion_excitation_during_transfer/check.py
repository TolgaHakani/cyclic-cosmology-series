from response import *
from scipy.optimize import brentq
ref=list(csv.DictReader((OUT/'response.csv').open()))
rows=[]
for d in csv.DictReader((OUT/'geometry.csv').open()):
    h=.01/sqrt(float(d['lambda0']))
    lim=float(d['threshold'])
    root=brentq(lambda g:run(h,g)[1]['green']-lim,.95/lim,1.05/lim)
    for a in ref:
        if a['r']!=d['r'] or a['prep']!='dust':continue
        g=float(a['gamma'])
        b=run(h,g,20,5e-12)[0]
        err=abs(b['green']/float(a['green'])-1)
        assert err<1e-6
        rows.append(dict(r=d['r'],gamma=g,zero_fast_root=root,change=err,x20=b['xend'],x_cross=a['x_cross'],window20=b['xend']<float(a['x_cross'])))
write('check.csv',rows)
print(max(a['change'] for a in rows))
