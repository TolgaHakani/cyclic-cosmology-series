import numpy as np
from dinamik import bg,mode,solve,test
from profil import tune,table,integral,Model
from scipy.special import roots_legendre
from numpy import pi,sqrt
def checkmatter(N,d,ep,x,l):
    # Differentiate xi' spectrally on a denser independent grid in chi.
    m=384
    q=(np.arange(m)+.5)*2*pi/m
    z=np.cos(q)[:,None]
    p,p1,p2,u,u1,v,v1,v2,xi,xp=mode(z,N,d,ep,x)
    # xi' is even across the poles. d/dchi on (0,pi).
    xpp=np.fft.ifft(1j*np.fft.fftfreq(m,1/m)*np.fft.fft(xp)).real
    h,R,W,A,D,F,V,Fp,K=[k.ravel() for k in bg(z,d,ep)]
    g=Fp/(2*F)
    lhs=xpp+(4*A+D+2*g)*xp+4*p1+v1-u1-2*u*(4*A+D+g)+2*v*(D+g)+(l/W**2+K-D*D-2*D*g-4*A*(D-A))*xi
    return max(abs(lhs[2:m//2-2]))
def derived(N,d,ep,jmax=6):
    L,U=solve(N,d,ep)
    z,w=roots_legendre(144);z=z[:,None]
    h,R,W,A,D,F,V,Fp,K=[k.ravel() for k in bg(z,d,ep)]
    B=R/h
    out=[];cols=[]
    for i in range(jmax):
        x=U[:,i].real
        p,p1,p2,u,u1,v,v1,v2,xi,xp=mode(z,N,d,ep,x)
        s=(u-v)/2
        columns=np.concatenate([np.sqrt(w*B)*W*i for i in (2*p,sqrt(2)*s,np.sqrt(F)*xi)])
        cols.append(columns/np.linalg.norm(columns))
        length=np.mean(mode(np.cos((np.arange(241)+.5)*pi/241)[:,None],N,d,ep,x)[3])
        equator=mode(np.array([[0.]]),N,d,ep,x)[5][0]
        area=w@(B*(u+v))/(w@B)
        norm=max(max(abs(p)),max(abs(u)),max(abs(v)))
        sign=1 if length>=0 else -1
        raw=sign/norm
        out.append([i,L[i].real,2*pi/sqrt(L[i].real),raw*area,raw*length,raw*equator,raw*(equator-length),max(abs(xi))*abs(raw)])
    return np.array(out),np.max(abs(np.array(cols)@np.array(cols).T-np.eye(jmax)))
if __name__=='__main__':
    rows=[]
    for n in [10,16,24,32,40]:
        d=.025;ep=.2
        L,U=solve(n,d,ep);l2,_=solve(n,d,ep,True)
        z=np.linspace(-.9999,.9999,331)[:,None]
        deriveds,orth=derived(n,d,ep)
        for i in range(6):
            x=U[:,i].real
            errors=test(z,n,d,ep,x,L[i].real)
            er=checkmatter(n,d,ep,x,L[i].real)
            rows.append([n,i,L[i].real,l2[i].real,abs(L[i]-l2[i]),*errors,er,orth])
    table('spektrum_hata','N mode lambda_G lambda_C diff ext az chi sigma orth6',rows)
    print('convergence',[(n,np.max(np.array(rows)[np.array(rows)[:,0]==n,4:],axis=0)) for n in [10,16,24,32,40]])
    print(deriveds)
    table('kipler','mode lambda Tt area length circumference shape max_Xi',deriveds)
    sweep=[]
    for ep in [0,.02,.05,.1,.15,.2,.225]:
        for d in [-.01,0.,.01,.025,.05,.08]:
            z=np.linspace(-.9999999,.9999999,2011)[:,None]
            fmin=min(bg(z,d,ep)[5].ravel())
            if fmin<.01:continue
            l,_=solve(32,d,ep);l2,_=solve(40,d,ep,True)
            sweep.append([d,ep,fmin,*l[:6].real,max(abs(l[:6]-l2[:6]))])
    table('tarama_ic','delta eps Fmin_grid l0 l1 l2 l3 l4 l5 discrepancy',sweep)
    print('models',len(sweep),'max discrepancy',max(y[-1] for y in sweep))
    print('sweep',np.array([y for y in sweep if y[0]==.025]))
    freq=[]
    for d in [-.01,0.,.01,.025,.05]:
        m=tune(d)
        Tt=integral(lambda t:m.pro(t)[0]*m.e/(m.pro(t)[1]**4+m.r))
        l,_=solve(36,d,.2)
        for i in range(6):
            period=2*pi/np.sqrt(l[i].real)
            freq.append([d,i,Tt,period,Tt/period,3*Tt/period])
    table('saat','delta mode Tt period ratio three_ratio',freq)
    print('clocks',np.array(freq)[::6])
