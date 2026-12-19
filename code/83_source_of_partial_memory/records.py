"""Conditional sensitivity surfaces. No measured amplitudes or survey data."""
from tools83 import *
def floor(N,ell,g,delta=.05):
    e=math.sqrt(2*math.log(2/delta)/N)
    return (4*e/g)**(1/ell)
rows=[]
for N in (1000,10000,1000000):
    for m in (1,4,10,25,49):
        for g in (1.,.8,.4,.1):
            r=floor(N,m,g)
            rows.append([N,m,g,r,int(r<1)])
save('readable','N ell gain threshold possible',rows)
def ratios(r,s,ell):
    q=lambda j: (r**(2*ell)*math.exp(-ell*j*j*s*s)) if j%2==0 else 0
    x,y,z=map(q,(2,4,6))
    assert abs(z**3*x**5-y**8)<1e-11
    a=(x**4/y)**(1/6) if y>0 else 0
    t=math.log(x/y)/12 if y>0 else ''
    assert abs(a-r**ell)<1e-11 and (not y or abs(t-ell*s*s)<1e-11)
    return [r,s,ell,x,y,z,a,t]
save('harmonics','r sigma ell Q2 Q4 Q6 r_power integrated_variance',[ratios(r,s,m) for m in [1,4,10] for r in (0.,.5,.8,1.) for s in (0.,.1,.25)])
rows=[]
for n,w in groups():
    if n>1:
        for e in (.005,.02,.1):
            k0=moments(w,0)[1]
            if moments(w,1)[1]-k0<=2*e:rows.append([n,e,'']);continue
            l,u=0,1
            for _ in range(60):
                mid=(l+u)/2
                if moments(w,mid)[1]-k0<=2*e:l=mid
                else:u=mid
            rows.append([n,e,(l+u)/2])
save('separation','n max_abs_error threshold',rows)
