"""Cross-check direct trials, threshold design, arc identities, and old results."""
from single import *
from scipy.stats import beta
from scipy.special import bdtrc
from itertools import product
from zipfile import ZipFile
from hashlib import sha256
from io import StringIO
import math
def read(name):
    with (out/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def first_size(p0,p1,N,k):
    n=np.arange(1,N+1)
    cut=binom.isf(.05,n,p0).astype(int)+1
    power=binom.sf(cut-1,n,p1)
    assert cut[-1]==k and max(power[:-1])<.8<=power[-1]
    assert bdtrc(k-1,N,p0)<=.05<bdtrc(k-2,N,p0)
    return [p0,p1,N,k,bdtrc(k-1,N,p0),power[-1],max(power[:-1])]
save('design','p0 p1 N cutoff size power best_smaller',[
    first_size(1/3,.36,1968,691),first_size(1/3,1.204/3,311,118),
    first_size(1/3,1.41/3,82,35)])
# Invert binomial tails numerically and verify the first count under both limits.
n=1968;h=689
lo=beta.ppf(.025,h,n-h+1);hi=beta.ppf(.975,h+1,n-h)
assert abs(binom.sf(h-1,n,lo)-.025)<1e-10 and abs(binom.cdf(h,n,hi)-.025)<1e-10
save('interval','n hits Ghat G_low G_high',[[n,h,3*h/n-1,3*lo-1,3*hi-1]])
# Direct conditional sampling replay with scalar trigonometry, not a complex phasor.
g=rng(85201);initial=g.uniform(0,2*math.pi,(n,4))
keep=g.random((n,3))<.8;switch=g.integers(0,2,(n,3));labels=g.integers(0,3,n)
w=[3.369+8.735*(.989+.011*.0098**i) for i in (3,2,1,0)]
count=0
for i,row in enumerate(read('single_observed')):
    ang=initial[i].copy()
    for j in range(3):
        if keep[i,j]:ang[j+1]=ang[j]+math.pi*switch[i,j]
    xx,zz=[sum(m*trig(x) for m,x in zip(w,ang)) for trig in (math.cos,math.sin)]
    phi=math.atan2(zz,xx)/math.pi
    u,v=(abs(1-2*((phi-off)%1)) for off in (0,.08))
    j=int(labels[i]);threshold=(a,b,1.)[j]
    z=max((u,v),key=lambda r:max(r-threshold,0.))
    hit=(z>b,z<=a,a<z<=b)[j]
    assert (int(row['id']),int(row['arm']),int(row['hit']))==(i+1,j,int(hit))
    assert abs(z-float(row['rank']))<1e-9
    count+=hit
assert count==h
allruns=read('single_trials')
assert len(allruns)==8000
for s in read('single_repeats'):
    assert sum(int(t[s['model']])>=691 for t in allruns)==int(s['rejects_of_8000'])
# Exact integer verification on 200 equi-spaced open arc cells, no trig or quadrature.
# For d = j / 200 and t=m/100 the endpoints all lie on this grid.
rows=[]
for j in range(101):
    i=np.arange(200)
    x=abs(200-(2*i+1))
    y=abs(200-(2*((i-j)%200)+1))
    z=np.maximum(x,y)
    for t in range(101):
        assert (z<=2*t).sum()==max(0,2*t-j)+max(0,2*t+j-200)
    gap=((x>18)&(x<=100)&(y>100)).sum()
    assert gap==min(j,41)+max(0,j-59)
    ok1=(z>100);ok2=(x<=18)&(y<=100);ok3=(18<x)&(x<=100)
    assert sum(t.sum() for t in (ok1,ok2,ok3))-200==gap
    low=np.where(y>np.maximum(x,18),y,x)
    # On the upper part, any positive control excess is supported on (a,d).
    pos=np.maximum(0,np.histogram(x,bins=np.arange(18,201,2))[0]-
                   np.histogram(low,bins=np.arange(18,201,2))[0]).sum()
    assert pos==max(0,j-18)
    rows.append([j/200,180*j/200,pos/200,gap/200,(1+gap/200)/3])
save('angles','d alpha_deg epsilon G pJ',rows)
# Enumerate all three ordered rank categories. Include threshold equality in
# the lower of each pair of adjoining classes.
lists=0
for length in range(1,11):
    for v in product([0,1,2],repeat=length):
        pick=lambda t:next((x for x in v if x>t),v[0])
        assert sum((pick(0)>1,pick(1)<=0,pick(2)==1))<=1
        lists+=1
assert lists==88572
# Compare old inputs, verification label, first test, and reflection contribution.
old=root/'old'/'H85_Sinamalar_R1.zip'
assert sha256(old.read_bytes()).hexdigest()=='47fd45a8de7bb2f7a00f5fb05b22f5bb381ba5937ae96a21707570ea00e35c07'
with ZipFile(old) as f:
    def get(s):return f.read('H85_Sinamalar_R1/'+s)
    def oldrows(s):return list(csv.DictReader(StringIO(get('results/'+s+'.csv').decode())))
    for line in get('SHA256SUMS.txt').decode().splitlines():
        wanted,name=line.split('  ./')
        assert sha256(get(name)).hexdigest()==wanted
    assert (root/'data/input64.csv').read_bytes()==get('data/input64.csv')
    row=next(t for t in oldrows('first') if t['model']=='J' and t['test']=='excess')
    assert row['k']=='19' and row['cutoff']=='20'
    row=next(t for t in oldrows('repeats') if t['model']=='J' and t['test']=='excess')
    assert row['rejects']=='6519'
    for u,v in zip(oldrows('phase'),read('phase_check'),strict=True):
        assert u['n']==v['n'] and u['r']==v['r']
        assert abs(float(u['reflection_lower'])-float(v['L_reflection']))<1e-14
print('Design, coverage endpoints, primary replay, repetitions, 101 angles, 88572 lists, earlier package verified.')

# If the fallback is sampled at random even in the control, the sum can exceed 1.
trial=(.8,.2)
totals=[]
for fallback in trial:
    choice=lambda h: next((x for x in trial if x>h),fallback)
    totals.append(sum((choice(.09)>.50, choice(.50)<=.09, .09<choice(1.)<=.50)))
assert totals==[1,2]
