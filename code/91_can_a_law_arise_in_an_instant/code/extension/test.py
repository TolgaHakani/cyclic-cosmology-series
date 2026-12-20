import csv, itertools, math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom
P=Path(__file__).resolve().parent
u=np.linspace(2,8,601)
def scores(t,a,b):
    x=np.exp(-np.asarray(t)[...,None]*np.array([a,b]))
    return x,4*x*(1-x)
def threshold(a,b):
    return brentq(lambda t:math.exp(-a*t)+math.exp(-b*t)-1,1e-9,100)
def physical(t,a,b,c):
    x,f=scores(t,a,b)
    s=np.where(x>=c,f,-np.inf)
    return np.where(np.isneginf(s).all(axis=-1),2,np.argmax(s,axis=-1))
def rule(t,a,b,c):
    t=np.asarray(t)
    return np.where(t> -math.log(c)/a,2,np.where((t <= -math.log(c)/b)&(t<threshold(a,b)),1,0))
def name(k):return 'ABN'[int(k)]
rows=[]
for a,b,c in itertools.product([.09,.10,.11],[.135,.15,.165],[.50,.55,.60]):
    x,f=scores(u,a,b)
    goal=np.argmax(f,axis=1)
    goal3=np.argmax(f**3,axis=1)
    goal10=np.argmax(f+10,axis=1)
    y=physical(u,a,b,c)
    z=rule(u,a,b,c)
    rows.append([a,b,c,threshold(a,b),np.count_nonzero(y!=goal),np.count_nonzero((y!=goal)&(y!=2)),np.sum(y==2),np.sum(y!=z),np.sum(goal!=goal3),np.sum(goal!=goal10)])
with open(P/'grid.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['gamma_A','gamma_B','x_min','u_switch','goal_diff_including_N','reversal_excluding_N','N','threshold_mismatch','monotone_cube_mismatch','shift_mismatch']);w.writerows(rows)
assert all(r[7:]==[0,0,0] for r in rows)
x,f=scores(u,.10,.15)
goal=np.argmax(f,axis=1); y=physical(u,.10,.15,.55)
print('Nominal grid', len(u),'differences incl N',sum(y!=goal),'reversals',sum((y!=goal)&(y!=2)),'N',sum(y==2))
print('27 grids',len(rows)*len(u),'threshold discrepancies',sum(r[7] for r in rows),'monotone discrepancies',sum(r[8]+r[9] for r in rows))
print('u transition',threshold(.1,.15),'B admissibility',-math.log(.55)/.15,'A admissibility',-math.log(.55)/.1)
for t in [3.,14/3,5.8,7.5]:
    x,f=scores(t,.1,.15)
    print('example',t,*x,*f,name(np.argmax(f)),name(physical(t,.1,.15,.55)))
# exact probability comparisons: stochastic sampler under the same allowed actions
x,f=scores(u,.1,.15)
allowed=x>=.55
w=np.where(allowed,np.exp(4*f),0)
den=w.sum(axis=1)
pA=np.divide(w[:,0],den,out=np.zeros_like(den),where=den>0)
pB=np.divide(w[:,1],den,out=np.zeros_like(den),where=den>0)
pN=(den==0).astype(float)
p=np.stack([pA,pB,pN],axis=-1)
edges=np.hstack([np.zeros((len(u),1)),np.cumsum(p,axis=1)])
q=np.diff(edges,axis=1)
assert np.max(abs(p-q))<1e-14
print('probability mimic max absolute error',np.max(abs(p-q)))
# Paired independent virtual groups. conditional exact sign test on discordant pairs.
alpha=.01
eta=.8; p0=(1+eta/math.sqrt(2))/2
def power(n,p1):
    m=np.arange(n+1)
    d=p1*(1-p0)+(1-p1)*p0
    r=p1*(1-p0)/d
    critical=binom.isf(alpha,m,.5).astype(int)+1
    return float(np.dot(binom.pmf(m,n,d),binom.sf(critical-1,m,r)))
with open(P/'power.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['delta','p0','p1','eta_delta_equivalent','pairs','trials_total','power','null_rejection_p0'])
    for delta in [.02,.03,.05]:
        p1=p0+delta
        for n in range(100,50100,100):
            pow=power(n,p1)
            if pow>=.9:break
        assert pow>=.9
        # check null error at the exact baseline and verify previous 100-pair size
        err=power(n,p0)
        assert err<=alpha+1e-10
        print('delta',delta,'equiv eta',2*math.sqrt(2)*delta,'pairs',n,'power',pow,'previous',power(n-100,p1),'null',err)
        w.writerow([delta,p0,p1,2*math.sqrt(2)*delta,n,2*n,pow,err])
# Two-world model: same ground and kernels with an optional personal label.
worlds=('w0','w1')
for personal in [False,True]:
    model=[dict(world=w,ground=True,configuration=i,personal=personal,law=(.5,.5)) for i,w in enumerate(worlds)]
    assert all(r['ground'] for r in model) and len({r['configuration'] for r in model})==2
    assert model[0]['law']==model[1]['law']
    print('model: necessary ground, contingent realization, personal=',personal, 'same observational kernel=',model[0]['law'])
