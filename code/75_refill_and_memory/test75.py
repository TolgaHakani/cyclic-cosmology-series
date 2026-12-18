"""Paper 75. Natural units M=V0=R0=1. Run without -O. Requires numpy, scipy, matplotlib."""
import csv
from math import floor
import numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def R(x,w):
    return np.exp(-x)*(1+.5*np.sin(w*x))
def q(x,w):
    return np.exp(-x)*(3+1.5*np.sin(w*x)+.5*w*np.cos(w*x))
def X(x,w):
    return np.exp(-x)*(3+((1.5-.5*w*w)*np.sin(w*x)+2*w*np.cos(w*x))/(1+w*w))
def H(x,w):
    return np.sqrt((1+R(x,w)+X(x,w))/3)
def rprime(x,w):return q(x,w)-4*R(x,w)
def Kdot(x,w):return max(0.,q(x,w))/R(x,w)
def z(x,w):
    return np.exp(-x) if w==4 else 0.
def split(w):
    P=2*np.pi/w
    g=lambda x:q(x,w)-z(x,w)
    m=(np.pi+np.arctan(3/w))/w
    u=brentq(g,0,m)
    v=brentq(g,m,P)
    assert v>u+1e-4 and g((u+v)/2)<0
    return u,v
def integ(fun,w,end):
    u,v=split(w); P=2*np.pi/w
    pts=[j*P+s for j in range(int(end/P)+1) for s in (u,v) if 0<j*P+s<end]
    return quad(lambda x:fun(x,w),0,end,points=pts,epsabs=1e-12,epsrel=1e-12,limit=500)[0]
def solve(w,step):
    theta=.35
    f=.5+.25*np.sin(theta)
    def rhs(x,y):
        rad,stock,h,k,old,live,t,eta=y
        flow=q(x,w)
        kx=max(0.,flow)/rad
        return [flow-4*rad,z(x,w)-flow,-2*rad/(3*h),kx,kx*(.5-old),kx*(f-live),1/h,np.exp(-x)/h]
    xx=np.linspace(0,10,2001)
    sol=solve_ivp(rhs,(0,10),[1,X(0,w)-z(0,w),H(0,w),0,f,.5,0,0],method="DOP853",t_eval=xx,rtol=3e-12,atol=2e-14,max_step=step)
    assert sol.success
    r,b,h,k,old,live,t,eta=sol.y
    d=lambda p:np.max(np.abs(p))
    errs=[d(r-R(xx,w)),d(b-X(xx,w)+z(xx,w)),d(h-H(xx,w)),d(3*h*h-r-b-z(xx,w)-1),d(old-.5-(f-.5)*np.exp(-k)),d(live-f+ (f-.5)*np.exp(-k)),abs(k[-1]-integ(Kdot,w,10))]
    print('step',step,'errors R,B,H,constraint,old,live,K',*[f'{v:.3g}' for v in errs])
    assert min(r)>0 and min(b)>0 and min(h)>0 and max(errs)<1e-7
    assert np.all(np.diff(t)>0) and np.all(np.diff(eta)>0)

def run(w,writer):
    P=2*np.pi/w
    print('omega',w)
    u,v=split(w)
    refill=X(v,w)-z(v,w)-X(u,w)+z(u,w)
    assert refill>1e-5 and abs(refill-quad(lambda x:z(x,w)-q(x,w),u,v)[0])<1e-12
    a=brentq(lambda x:rprime(x,w),0,P/2)
    b=brentq(lambda x:rprime(x,w),P/2,P)
    jump=R(a+P,w)-R(b,w)
    k=integ(Kdot,w,P)
    neg=integ(lambda x,w:max(0.,-q(x,w)),w,P)/(1-np.exp(-P))
    pos=integ(lambda x,w:max(0.,q(x,w)),w,P)/(1-np.exp(-P))
    assert abs(pos-neg-X(0,w))<1e-11
    assert abs(4*integ(R,w,P)/(1-np.exp(-P))-1-X(0,w))<1e-11
    assert k>=3*P-1e-12
    back=integ(lambda x,w:max(-q(x,w),0.)/R(x,w),w,P)
    assert abs(k - 3*P - back)<1e-10
    L=np.hypot(.5,.5*w)-1
    assert jump**2/(1-np.exp(-2*P)) <= L*(1+X(0,w))/2
    duration=a+P-b
    assert np.exp(-k) <= np.exp(-4*duration)*R(b,w)/R(a+P,w)+1e-12
    assert np.isclose(np.exp(-k), np.exp(-back)*np.exp(-3*P))
    assert 1+floor(np.log(jump/.01)/P) == (2 if w==4 else 5)
    assert (3-np.hypot(1.5,.5*w)<0)==(w==8)
    assert (w*w+9)/(4*(w*w+1))<4
    # Once the source compositions coincide, a full period contracts any contrast
    # by the same factor regardless of the phase at the switch.
    for xc in (0.11*P, 0.5*P, 0.91*P):
        increment=integ(Kdot,w,xc+P)-integ(Kdot,w,xc)
        assert abs(increment-k)<1e-10
        assert abs(np.exp(-increment-P)-np.exp(-k)*np.exp(-P))<1e-12
    print('P, peak ratio, peak phase, trough phase',P,np.exp(-P),a,b)
    print('first full rise, peak/trough, count >=0.01',jump,R(a+P,w)/R(b,w),sum(jump*np.exp(-n*P)>=.01 for n in range(50)))
    print('refill start,end,gain',u,v,refill)
    print('gross outflow to R, backflow, net',pos,neg,X(0,w))
    print('K(P), e^-K, e^-3P',k,np.exp(-k),np.exp(-3*P))
    S=lambda t:np.exp(3*t)*R(t,w)**.75
    assert abs(np.log(S(v)/S(u))-.75*quad(lambda x:q(x,w)/R(x,w),u,v)[0])<1e-10
    assert (S(v)>S(u)) == (w==4)
    print('radiation entropy ratio across refill',S(v)/S(u))
    print('R derivative bound, count bound',np.hypot(.5,.5*w)-1,floor((1+X(0,w))*(np.hypot(.5,.5*w)-1)/(.0002)))
    for n in range(1,21):
        x=n*P
        r=np.exp(-x)
        J=np.exp(-n*k)
        writer.writerow([w,n,x,jump*np.exp(-(n-1)*P),refill*np.exp(-(n-1)*P),r,J,1-J,r*.25*J,r*.25*(1-J)])
    for h in (.04,.02):solve(w,h)
    return k
with open("cycles75.csv","w",newline="") as out:
    writer=csv.writer(out)
    writer.writerow(['omega','n','sample_x_nP','full_rise_n','refill_n','R_at_nP','initial_only_normalized_response','repeated_source_normalized_response','dR1_dtheta_initial_at_zero','dR1_dtheta_repeated_at_zero'])
    ks=[run(w,writer) for w in (4,8)]
# Independent control: infinite shrinking-width pulses. Positive rises, finite area.
assert abs(sum(2.**(-n-4)/2 for n in range(1,100)) - 1/32)<1e-15
# The bulk null condition saturates for warp A=ln(sinh y), H=1.
for y in [0.3,1.,2.]:
    assert abs(-1/np.sinh(y)**2+np.exp(-2*np.log(np.sinh(y))))<1e-11
print('all checks passed')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#94a8b5','pdf.fonttype':42})
teal,red,blue='#00716D','#B24214','#172E49'
for lang in ['TR','EN']:
    tr=lang=='TR'
    fig,axs=plt.subplots(1,2,figsize=(8,3.35),layout='constrained')
    for ax,w in zip(axs,[4,8]):
        P=2*np.pi/w
        x=np.linspace(0,2*P,1801)
        u,v=split(w)
        for j in [0,1]:ax.axvspan(j*P+u,j*P+v,color='#f5d5ae',alpha=.52)
        ax.plot(x,R(x,w),label='Işınım R' if tr else 'Radiation R',color=teal,lw=2)
        ax.plot(x,X(x,w)-z(x,w),label='Ara depo B' if w==4 and tr else ('Buffer B' if w==4 else ('Depo X' if tr else 'Reservoir X')),color=red,lw=2)
        ax.set_yscale('log');ax.set_xlim(0,2*P);ax.set_xlabel('x = ln(a / a₀)')
        ax.set_title(('A   Üst kaynaktan dolum' if tr else 'A   Upstream refill') if w==4 else ('B   Işınımdan geri akış' if tr else 'B   Radiation backflow'),loc='left',fontsize=11,color=blue)
        ax.legend(frameon=False,fontsize=8);ax.grid(axis='y',alpha=.19)
    axs[0].set_ylabel('Yoğunluk / R₀' if tr else 'Density / R₀')
    fig.savefig('refill_'+lang+'.pdf')
    plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(8,3.05),layout='constrained')
    x=np.linspace(0,5,2201)
    from scipy.integrate import cumulative_trapezoid
    k=cumulative_trapezoid(np.maximum(q(x,8),0)/R(x,8),x,initial=0)
    for j,ax in enumerate(axs):
        y=R(x,8) if j else 1.
        ax.plot(x,np.exp(-k)*y,color=teal,label='Yalnız ilk iz' if tr else 'Initial only',lw=2)
        ax.plot(x,(1-np.exp(-k))*y,color=red,label='Sürekli yazım' if tr else 'Repeated input',lw=2)
        ax.set_xlabel('x = ln(a / a₀)');ax.set_xlim(0,5);ax.grid(axis='y',alpha=.2)
        ax.set_title((['Orandaki duyarlılık','Yoğunluktaki duyarlılık'] if tr else ['Fraction response','Density response'])[j],loc='left',fontsize=11,color=blue)
        ax.legend(frameon=False,fontsize=8,loc='center right' if not j else 'upper right')
    fig.savefig('memory_'+lang+'.pdf')
    plt.close(fig)
