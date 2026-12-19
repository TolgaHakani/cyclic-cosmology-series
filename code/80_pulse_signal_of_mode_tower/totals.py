from spectrum import *
from expansion import F,terms,data
from math import exp,hypot
def rows(file,r):
    return [{k:float(v) if v else 0 for k,v in a.items()} for a in csv.DictReader(open(OUT/(file+'.csv'))) if float(a['r'])==r]
def bounds(h,g):
    a,b=data(h)
    q,v=F(h,g)
    E=sum(float(abs(c))*h**i*g**j*min(1/g,1/((i-1)*1.5*h) if i>1 else 1/g) for (i,j,k),c in terms)
    # Alternative particular P/(1+g^2)
    def pair(q,v,E):
        norm=hypot(a-q,b-v)
        return exp(-h/4)*norm-exp(h/4)*E,exp(h/4)*(norm+E)
    l,u=pair(q,v,E)
    scale=1/(1+g*g)
    m,t=pair(scale,-(g+1.5*h)*scale,(3*h+6*h*h/g)*scale)
    return max(0,l,m),min(u,t)
summary=[];modes=[]
for r in [1,2,5,10]:
    z=rows('geo',r)[0];spec=rows('spectrum',r);ds=rows('direct',r)
    mu0=spec[0]['mu']
    for rate,width in [(.01,0),(.1,0),(1,0),(.1,1),(.1,3),(.1,9)]:
        band=[]
        for a,x in zip(spec,[i for i in ds if i['rate']==rate and i['width']==width],strict=True):
            mu=a['mu'];h=.01/mu;g=rate*mu0/mu;s=width*mu/mu0
            U=1e-4*abs(a['q']);W=U*a['T']
            lo,hi=bounds(h,g) if not width else (0,exp(h/4)*(3*g+8*h))
            assert lo-2e-10<=x['amp']<=hi+2e-10,(a,x,lo,hi)
            band.append(dict(r=r,n=a['n'],rate=rate,width=width,gn=g,sn=s,U=U,A=U*x['amp'],pulse=W*x['amp'],low=W*lo,high=W*hi,flat=W*g/sqrt((1+g*g)*(1+s*s)),linear=W*g))
        modes+=band
        def tot(key,i=0):return sum(t[key] for t in band[i:])
        if not width and rate==.1:base=tot('pulse');baseflat=tot('flat');bh=tot('pulse',1)
        j=N-1
        T=1e-4*exp(.01/(4*mu0))*(3*rate*mu0+.08)*z['BT']*z['GT']*sqrt(j**-6+j**-5/5)/z['alpha']**3
        a=band[0]
        summary.append(dict(r=r,rate=rate,width=width,light=a['pulse'],heavy=tot('pulse',1),ratio=tot('pulse',1)/a['pulse'],total=tot('pulse'),flat=tot('flat'),linear=tot('linear') if not width else '',linear_ratio=tot('linear',1)/a['linear'] if not width else '',tail=T,ratio_bound=(tot('high',1)+T)/a['low'] if not width else '',supp=tot('pulse')/base if width else 1,heavy_supp=tot('pulse',1)/bh if width else 1,flat_supp=tot('flat')/baseflat if width else 1))
write('bands',modes);write('totals',summary)
