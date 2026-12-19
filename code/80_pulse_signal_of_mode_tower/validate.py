import spectrum as sp
from spectrum import *
from start import data,project
def read(name):
    return [{k:float(v or 0) for k,v in a.items()} for a in csv.DictReader(open(OUT/(name+'.csv')))]
rows=[];high=[]
spec=read('spectrum')
for a in read('direct'):
    if a['rate']!=1 or a['n']>=3:continue
    group=[v for v in spec if v['r']==a['r']]
    h=.01/group[int(a['n'])]['mu'];g=h*group[0]['mu']/.01
    # independent displacement in rescaled field with pressure from comoving radiation
    def rhs(t,z):
        x,j,y,v=z
        d=x*np.exp(-g*t)
        return h*sqrt(d+j)/x,g*d,v,np.exp(-g*t)/x**1.5-(1+.75*h*h*j/x**4)*y
    sol=solve_ivp(rhs,(0,32/g),[1,0,*data(h)],method='DOP853',rtol=2e-12,atol=1e-15)
    assert sol.success
    x,j,y,v=sol.y[:,-1]
    amp=np.linalg.norm(project(h*sqrt(j)/x**2)@[y,v])
    err=abs(amp/a['amp']-1)
    assert err<1e-7
    rows.append(dict(r=a['r'],n=a['n'],dop853=amp,relative_error=err))
write('validate',rows)
for r in [1,2,5,10]:
    for count in [32,128,256]:
        sp.N=count
        x,_,z=compute(r,2*count+48)
        a=x[-1];mu=a['mu']
        high.append(dict(r=r,n=count-1,endpoint=abs(a['fD'])/sqrt(w),norm=a['J']/(z['D']*mu**4/(4*sp.g**2)),flight=a['T']/(z['Tas']*mu**2)))
write('asymptotic',high)
