from geometry import *
from statistics import NormalDist
import csv, math
x=144.43*67.36/(299792.458*.0104110)
D=1.97
scale=3*D**3/(4*pi)
def ball(k):return 3*pi/(2*x**3*k**1.5)
with open('curvature.csv','w') as fp:
 w=csv.writer(fp)
 w.writerow(['source','x','k','Vref_units','relative_to_E1','negative_mass'])
 for name,k in [('model',math.exp(-5.3)),('closed',.0012)]:
    w.writerow([name,x,k,ball(k),ball(k)*sqrt(2)/scale,''])
 N=NormalDist()
 for name,m,s in [('CMB_sym',-.0107,.00585),('II',.0023,.0011),('IV',.0021,.0011)]:
    p=N.cdf(-m/s)
    k=-m-s*N.inv_cdf(.05*p)
    w.writerow([name,x,k,ball(k),ball(k)*sqrt(2)/scale,p])
with open('points.csv','w') as fp,open('sublevels.txt','w') as tests:
 w=csv.writer(fp)
 w.writerow(['type','f','a','b','c','F','V_D3','V_ref_units','lower_D3'])
 for i in range(1,7):
  for f in (.05,.5,.95):
    a=b=1.
    if i==1:
        c=1/sqrt(2);P=1.;V=c
    elif i<=5:
        c=brentq(lambda t:disk(1,t,i==3)-f,.7,1,xtol=1e-14)+1e-10
        a=1. if i==3 else 1.+1e-10
        b=a if i==3 else H*a
        V=a*b*c;P=disk(a,c,i==3)
    else:
        if f==.05:
            a=.5;c=1.;b=brentq(lambda t:hw(a,t,c)-f,.8,.9)+1e-9
        elif f==.5:a=.5;c=3*pi/8+1e-10
        else:a=sqrt(1-.2/pi)+1e-10;c=1.
        V=2*a*b*c;P=hw(a,b,c)
    assert P>=f
    low=V-1e-5 if i>1 else V
    if i>1:print(i,f,'%.14f'%low,file=tests)
    w.writerow(['E'+str(i),f,a,b,c,P,V,scale*V,low])

# Equivalent after a permutation to a=c=1/2.
other=brentq(lambda c:hw(.5,.5,c)-.05,1.6,1.8,xtol=1e-13)
with open('family.csv','w') as fp:
    w=csv.writer(fp)
    w.writerow(['type','f','a','b','c','F','V_D3','relative_excess_percent'])
    base=next(float(r['V_D3']) for r in csv.DictReader(open('points.csv')) if r['type']=='E6' and float(r['f'])==.05)
    w.writerow(['E6',.05,.5,.5,other,hw(.5,.5,other),other/2,100*(other/(2*base)-1)])
