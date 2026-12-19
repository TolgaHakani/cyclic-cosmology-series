from common import *
d=read('baryon',root/'data')
rows=[]
for a in d[:2]:
    for b in d[2:]:
        x,y=float(a['omega']),float(b['omega'])
        sx,sy=float(a['sigma']),float(b['sigma'])
        for rho in [0.,-.25,.25]:
            sd=math.sqrt(sx*sx+sy*sy-2*rho*sx*sy)
            z=abs(x-y)/sd
            for tau in [0.,.0001,.0005,.001,.002]:
                v=1+(tau/sd)**2
                LR=math.sqrt(v)*math.exp(-.5*z*z*(1-1/v))
                rows.append([a['key'],b['key'],x-y,rho,sd,z,tau,LR])
save('baryon_check','CMB BBN delta rho sigma_delta abs_z tau LR_zero_vs_scatter',rows)
