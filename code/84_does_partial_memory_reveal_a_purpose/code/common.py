"""TH-000 / H84. Synthetic phase histories, except for published baryon inputs."""
from pathlib import Path
import csv, math
import numpy as np
from scipy.stats import binom
from scipy.integrate import quad
root=Path(__file__).resolve().parents[1]
out=root/'results'
out.mkdir(exist_ok=True)
def save(name,names,rows):
    with (out/(name+'.csv')).open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(names.split())
        for row in rows:w.writerow([format(x,'.11g' if name=='direct16' else '.13g') if isinstance(x,(float,np.floating)) else x for x in row])
def read(name,folder=out):
    with (folder/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def weights(n):
    d=next(z for z in read('input64',root/'data') if int(z['n'])==n)
    c,t,b,p=(float(d[i]) for i in ['c','b_over_1mc','d','p'])
    return b+p*(t+(1-t)*c**np.arange(n-1,-1,-1))
def coefficients(n):
    w=weights(n)
    c=[1-1/(2*n)]
    for j in range(1,n):
        a,b=w[:-j],w[j:]
        c.append(sum(4*a*b-a*a-b*b)/(2*n*sum(w*w)))
    return np.array(c)/(2*n)
n=4
w=weights(n)
poly=coefficients(n)
def prob(r):return np.polynomial.polynomial.polyval(r,poly)
p0=1/(2*n)
r0=0.80
N=5000
def integ(f,a,b):
    if b<=a:return 0.
    x,e=quad(f,a,b,epsabs=1e-15,epsrel=1.e-11,limit=300)
    return x
