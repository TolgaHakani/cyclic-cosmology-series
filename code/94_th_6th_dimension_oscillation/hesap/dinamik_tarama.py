"""Çift yönlü denetim, eşikler ve duyarlılık. Tablo girdileri."""
import csv
from birlesik import *
def write(name,header,data):
    with open(name+".csv","w",newline="") as f:
        w=csv.writer(f);w.writerow(header.split());w.writerows(data)
def row(R=0.,kr=10,a=1.,be=1/32,ell=2,kind=1,full=False):
    T,fun,K=P=shoot(bb*kind,cc*kind+lam*R/Amp**2,kr=kr,amp=Amp*a,detail=False)
    G,VV=fl(P,ell,be,tol=1e-12)
    m=fl(P,ell,be,tol=1e-12,indep=True)[0] if full else G
    rad=fl(P,ell,be,tol=4e-11,method='Radau')[0] if full else G
    aa,H,q,v,V,r,D,Dp,j=fun(np.linspace(0,T,401))
    diff=max(abs(3*H**2+3*K/aa**2-v*v/2-V-r))/K
    ret=max(abs((np.array([aa[-1]-1,H[-1],q[-1]-Amp*a,v[-1]]))/[1,K,Amp*a,ma*Amp*a]))
    print(kr,R,a,be,ell,G,'ret',ret,'F',diff,'alg',abs(m-G),abs(rad-G),flush=True)
    assert ret<1e-7 and diff<1e-7 and abs(np.linalg.det(VV)-1)<1.e-7
    return [kind,kr,R,a,be,ell,T,G,np.linalg.det(VV),diff,ret,m if full else '',rad if full else '',r[0]/(m0*a*a),V[0]/(m0*a*a)]
def detroot(ell,kr,R):
    Z=fl(shoot(bb,cc+lam*R/Amp**2,kr=kr,detail=False),ell,tol=1e-12)[1]
    return np.linalg.det(Z-np.eye(4))*1e8
if __name__=='__main__':
    head='native kappa3 Radd amplitude_ratio beta ell period gain det residual_max_over_K return_scaled gain_0i gain_Radau rho_ini_over_mu V_ini_over_mu'
    data=[row(kind=0,full=True)]
    for k in [2.1,3.,4.,5.,10.,15.,30.,50.,100.,200.,300.,400.,500.,600.,700.,725.,730.,735.,740.,750.,800.,900.,1000.]:
        data.append(row(kr=k,full=k in (10,700,750,800)))
    for ell in [3,10,19,20,21,22,530,531,532]:data.append(row(ell=ell,full=True))
    for a in [.25,.5,2,5]:data.append(row(a=a))
    for be in [1/28,1/24]:data.append(row(be=be))
    for ra in [.05,.08,.09,.095,.0958,.0961,.1,.105,.106]:
        data.append(row(R=ra))
    for ra in [.105,.106]:
        for i in [1090,1091,1092]: data.append(row(R=ra,ell=i,full=True))
    for i in [3,4,5,58,59,60,800]:
        data.append(row(kr=800,ell=i,full=i in [3,58,59]))
    write('birlesik_noktalar',head,data)
    boundaries=[]
    for ell,lo,hi in [(2,.09,.1),(3,.02,.05),(1091,.105,.106),(1091,.106,.107)]:
        v=so.brentq(lambda r:detroot(ell,10,r),lo,hi,xtol=3e-10)
        boundaries.append([ell,'Radd',lo,hi,v])
    v=so.brentq(lambda k:detroot(2,k,0),700.,750.,xtol=2.e-6)
    boundaries.append([2,'K3_over_mu',700,750,v])
    print(boundaries)
    write('esik','ell variable lo hi crossing',boundaries)
    low=[]
    for be in [1/32,1/28,1/24]:
        P=shootN()
        for l in range(2,81):low.append([be,l,fl(P,l,be,tol=8e-12)[0]])
    write('elastik','beta ell gain',low)

