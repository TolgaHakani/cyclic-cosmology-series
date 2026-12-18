"""Paper 76 / first calculations. Dimensionless coordinate t=kz. Python 3, NumPy, SciPy, Matplotlib.
All checks are deterministic. Run without -O in a working copy.
"""
from math import sqrt,log,exp,pi,cosh,sinh,asinh,tanh,inf
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def end(w,r):
    return log((1/w+sqrt(1/w**2+r*r-1))/(1+r))
def B(t,r):
    return np.cosh(t)+r*np.sinh(t)
def dB(t,r):
    return np.sinh(t)+r*np.cosh(t)
def I(j,w,r):
    return quad(lambda t:B(t,r)**(-j),0,end(w,r),epsabs=2e-14,epsrel=3e-14)[0]
def C(w,r):
    return I(3,w,r)/I(-1,w,r)/w**2
def strength(w,r):
    return C(w,r)/(3*w*w)
def beta(h):return 2*(1-h*h)

def shoot(w,h,g,r=1.,details=False,gm=None):
    if gm is None: gm=g
    # first root lies below beta. Use the Riccati-free (F,F') system.
    d=end(w,r)
    def sol(L):
        def ode(t,y):
            f,p=y
            return [p,(beta(h)-L)*f-dB(t,r)/B(t,r)*p]
        return solve_ivp(ode,[0,d],[1.,-L/g],rtol=3e-12,atol=3e-14,method='DOP853',dense_output=True)
    def fun(L):
        f,p=sol(L).y[:,-1]
        return p-L/gm*f
    # Bracket verified for the examples by checking the node count.
    if g==gm==inf: L=beta(h)
    else: L=brentq(fun,0.,beta(h),xtol=1e-13)
    y=sol(L)
    assert y.success and min(y.sol(np.linspace(0,d,401))[0])>0 and abs(fun(L))<1e-10
    if not details:return L-4*h*h
    def integrand(t):
        f,p=y.sol(t)
        return B(t,r)*(f*f+p*p/beta(h))
    J=quad(integrand,0,d,epsabs=1e-12,epsrel=1e-12)[0]
    fl=y.y[0,-1]
    den=quad(lambda t:B(t,r)*y.sol(t)[0]**2,0,d)[0]+1/g+fl**2/(w*gm)
    assert abs(L*den-beta(h)*J)<1e-9
    ap=I(3,w,r)/(3*J)
    am=ap*fl**2/w**4
    return L-4*h*h,fl,ap,am

def grid(w,h,g,r,n):
    # Mass lumping and midpoint stiffness for -(B F')' + beta B F = L B F.
    t=np.linspace(0,end(w,r),n+1)
    dx=t[1]
    p=B(t,r)
    vol=p*dx
    vol[[0,-1]]*=.5
    weight=vol.copy()
    weight[[0,-1]]+=p[[0,-1]]/g
    stiff=B(t[:-1]+dx/2,r)/dx
    diag=(np.r_[0,stiff]+np.r_[stiff,0]+beta(h)*vol)/weight
    lower=-stiff/np.sqrt(weight[:-1]*weight[1:])
    vals=eigh_tridiagonal(diag,lower,eigvals_only=True,select='i',select_range=(0,1))
    return vals-4*h*h

def critical(w,h):
    d=end(w,1)
    nu=sqrt(2.25-6*h*h)
    a=nu/tanh(nu*d)
    u=(nu**2-.25)/(a+sqrt(a*a-(nu**2-.25)))
    return 4*h*h/u

def check():
    for r in [1.,2.,10.,100.]:
        for w in [.212,.347,.445,.7]:
            assert abs(B(end(w,r),r)*w-1)<1e-12
            c=C(w,r)
            assert 1<c<=(1+w+w*w)/(3*w)+1e-12
            # bulk field equations and both endpoint signs, k=1
            for h in [.1,.5,.7]:
                v=sqrt(3*(1-h*h))
                t=np.linspace(0,end(w,r),401)
                b,bp=B(t,r),dB(t,r)
                V=6*(1-r*r)-1.5*v*v*b*b
                Vphi=-3*v*b*bp
                assert np.allclose(6*((bp/b)**2-h*h),.5*v*v-V/b**2,rtol=1e-12)
                assert np.max(abs(-3*bp/b*v-Vphi/b**2))<1e-11
                for j,e in [(0,1),(-1,-1)]:
                    U,Up=6*e*bp[j],2*e*b[j]*v
                    assert abs(-bp[j]+e*U/6)<1e-12 and abs(v*b[j]-e*Up/2)<1e-12
    print('C and negative-brane alpha, rigid limit')
    for w in [.212,.347,.445]:
        print('w',w,'H74',1/(3*w*w))
        for r in [1.,2.,10.,100.]:
            print(' r, kL, kd, C, alpha-',r,end(w,r),I(1,w,r),C(w,r),strength(w,r))
            assert abs(shoot(w,.2,inf,r,True)[3]-strength(w,r))<1e-9
    w=.347;h=.5
    gc=critical(w,h)
    print('critical g',gc,'shooting',shoot(w,h,gc))
    assert abs(shoot(w,h,gc))<1e-10
    print('g, m0^2/k^2, FL, alpha+, alpha-, grid errors at N=100,200,400,800')
    for g in [2.,3.,4.,10.,100.,inf]:
        v=shoot(w,h,g,details=True)
        errors=[abs(grid(w,h,g,1,n)[0]-v[0]) for n in [100,200,400,800]]
        assert errors[-1]<1e-6 and ((v[0]>0)==(g>gc))
        print(g,*v,*errors)
    with open('scan76.csv','w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow(['w','r','h','g','kL','kd','m0_squared_over_k_squared','F_end','alpha_plus','alpha_minus','C_rigid','tensor1_lower_squared_over_k_squared','grid400_minus_shoot'])
        for w in [.212,.347,.445]:
            for r in [1.,2.,10.]:
                for h in [0.,.2,.5,.6]:
                    for g in [2.,4.,10.,100.,inf]:
                        v=shoot(w,h,g,r,True)
                        err=grid(w,h,g,r,400)[0]-v[0]
                        assert abs(err)<1e-5
                        writer.writerow([w,r,h,g,end(w,r),I(1,w,r),*v,C(w,r),2.25+(pi/end(w,r))**2,err])
    mp=2.435e27
    def Hrad(T):return sqrt(pi*pi*106.75/90)*(T*1e9)**2/mp
    w=brentq(lambda w:strength(w,1.)-1,.4,.85)
    print('unit strength w',w,'alpha',strength(w,1.))
    assert abs(strength(w,1.)-1)<1e-10
    print('Lee scale in meV',197.3269804/38.6)
    print('H(1 TeV) meV',Hrad(1000)*1e3)
    for m in [.005,.020]:
        Hminus=1.44e-33
        k=w*sqrt((m*m+6*Hminus**2)/2)
        h=Hminus*w/k
        M5=((w*mp)**2*k/(2*I(3,w,1.)))**(1/3)
        print('m- eV, k eV, h, M5 GeV, range um, first KK meV, m/H(1 TeV), Tcross GeV xi=10',m,k,h,M5/1e9,.1973269804/m,1e3*k/w*sqrt(2.25+(pi/end(w,1))**2),m/Hrad(1000),sqrt(m/(10*Hrad(1))))
    print('finite g=100 r=10 w=.347 flat limit',shoot(.347,0.,100.,10.,True),grid(.347,0.,100.,10.,800))
    w=brentq(lambda z:shoot(z,0.,100.,10.,True)[3]-1,.5,.7)
    print('finite unit-strength (w, kL, kd, I3)',w,end(w,10),I(1,w,10),I(3,w,10))
    vals=shoot(w,0.,100.,10.,True)
    print('finite benchmark m2/k2, F(D), alpha+, alpha-',*vals)
    modes=grid(w,0.,100.,10.,800)
    assert abs(vals[3]-1)<1e-9 and abs(modes[0]-vals[0])<1e-7
    for m in [.005,.020]:
        k=m*w/sqrt(vals[0])
        Hminus=1.44e-33
        h=w*Hminus/k
        M5=((w*mp)**2*k/(2*I(3,w,10.)))**(1/3)
        mu0=2*(100+10)*k
        muL=2*(100-w*dB(end(w,10.),10.))*k/w
        assert abs(shoot(w,h,100.,10.)-vals[0])<1e-12
        print('finite k [meV], h, M5 [GeV], scalar1 [meV], tensor1 lower [meV], mu+,mu- [eV], d [um]',1e3*k,h,M5/1e9,1e3*k/w*sqrt(modes[1]),1e3*k/w*sqrt(2.25+(pi/end(w,10.))**2),mu0,muL,I(1,w,10.)*.1973269804/k)
    # Characteristic equation on the r=1 branch independently of the integrator.
    for g in [2.,3.,4.,10.,100.]:
        mu=shoot(.347,.5,g)
        u=(mu+1)/g
        nu=sqrt(.75-mu)
        assert abs((nu*nu-.25+u*u)*tanh(nu*end(.347,1))/nu-2*u)<1e-10
    print('all checks passed')

def plot():
    teal,red,blue='#00716D','#B24214','#172E49'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#94a8b5','pdf.fonttype':42})
    w=.347
    gs=np.geomspace(1.08,110,100)
    def characteristic(L,g):
        nu=sqrt(1.75-L)
        u=L/g
        return (nu**2-.25+u*u)*tanh(nu*end(w,1))/nu-2*u
    ms=[brentq(characteristic,0,1.5,args=(g,))-1 for g in gs]
    gc=critical(w,.5)
    for lang in ['TR','EN']:
        tr=lang=='TR'
        fig,axs=plt.subplots(1,2,figsize=(8,3.4),layout='constrained')
        a=axs[0]
        a.set_xscale('log')
        a.axvspan(gs[0],gc,color='#ffebdf')
        a.axvspan(gc,gs[-1],color='#e2f4f0')
        a.plot(gs,ms,color=blue,lw=2)
        a.axhline(0,color='#536879',lw=.8)
        a.axhline(.5,color=teal,ls='--',lw=1)
        a.axvline(gc,color=red,ls=':',lw=1.3)
        a.plot(gc,0,'o',color=red,ms=5)
        a.text(5,-.15,'4,3197' if tr else '4.3197',color=red)
        a.text(1.3,-.65,'Kararsız' if tr else 'Unstable',color=red)
        a.text(24,-.45,'Kararlı' if tr else 'Stable',color=teal)
        a.set_xlim(gs[0],gs[-1]);a.set_ylim(-.72,.58)
        a.set_xlabel('Sınır sertliği  g' if tr else 'Boundary stiffness  g')
        a.set_ylabel(r'$m_0^2/k^2$')
        a.set_title('A    Sabit saat oranı' if tr else 'A    Fixed clock ratio',loc='left',color=blue,weight='bold')
        a=axs[1]
        rs=np.geomspace(1,100,100)
        for w,col in zip([.212,.347,.445],[red,blue,teal]):
            label=f'w = {w:.3f}'
            a.plot(rs,[C(w,r) for r in rs],color=col,lw=2,label=label.replace('.',',') if tr else label)
        a.set_xscale('log');a.set_xlim(1,100);a.set_ylim(.94,2.04)
        a.axhline(1,ls='--',color='#536879',lw=.9)
        a.set_title('B    H74 ile karşılaştırma' if tr else 'B    Comparison with Paper 74',loc='left',color=blue,weight='bold')
        a.set_ylabel(r'$C=3w^2\alpha_-$')
        a.set_xlabel('Başlangıç eğimi  r' if tr else 'Initial slope  r')
        a.legend(frameon=False)
        if tr:
            from matplotlib.ticker import FuncFormatter
            for axis in axs:axis.yaxis.set_major_formatter(FuncFormatter(lambda y,pos:f'{y:.1f}'.replace('.',',').replace('-','\u2212')))
        fig.savefig('branches_'+lang+'.pdf')
        plt.close(fig)
if __name__=='__main__':
    check()
    plot()

def revised_checks():
    w=.347
    p0=4/critical(w,1.e-8)*1.e-16
    print('p0, gc/h^2 as h -> 0',p0,4/p0)
    assert abs(critical(w,1.e-31)*1.e62-4/p0)<1e-12
    gc=critical(w,.5)
    second=1/(gc*(2-6*.25))
    print('g crossings at h=1/2',gc,second)
    for i,g in enumerate((gc,second)):
        assert abs(grid(w,.5,g,1.,1400)[i])<1.e-6
    w=brentq(lambda w:shoot(w,0,100.,10.,True)[3]-1,.50,.65)
    print('w, g+, g-, alpha-, m0^2/k^2, k(meV) for 20 meV')
    with open('sensitivity76.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['w','g_plus','g_minus','alpha_minus','m0_squared_over_k_squared','k_meV_at_20meV'])
        for gp,gm in [(100,100),(100,inf),(inf,100),(10,100),(100,10),(1000,1000),(inf,inf)]:
            mass,F,ap,am=shoot(w,0,gp,10.,True,gm)
            vals=[w,gp,gm,am,mass,20*w/sqrt(mass)]
            out.writerow(vals)
            print(*vals)
            assert .9975 < am < 1.0019 and .7022 < mass <= 2.
    for D in [1,5,25]:
        k=M=A0=1.
        C=sqrt(k*A0/(3*M**3*(exp(D)-1)))
        amp=C/(2*A0**2)*exp(2*D)
        rhs=sqrt(3)**.5*exp(1.5*D)/(sqrt(2)*3**.75)
        assert abs(rhs/amp-sqrt(2*(1-exp(-D))))<1.e-13
    print('KMP (41) / normalized asymptotic amplitude',sqrt(2))
    print('all checks passed')
if __name__=='__main__':
    revised_checks()

