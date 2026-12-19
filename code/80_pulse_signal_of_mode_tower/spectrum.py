import numpy as np,csv
from pathlib import Path
from scipy.linalg import eigh
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import legvander
from math import pi,sqrt
OUT=Path(__file__).resolve().parent/'out';OUT.mkdir(exist_ok=True)
w=.5779741114;g=100.;N=32
def write(name,rows):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        a=csv.DictWriter(f,fieldnames=rows[0]);a.writeheader();a.writerows(rows)
def compute(r,M):
    D=np.log((1/w+sqrt(w**-2+r*r-1))/(1+r))
    b=lambda u:np.cosh(u)+r*np.sinh(u)
    p=lambda u:(np.sinh(u)+r*np.cosh(u))/b(u)
    t,wt=roots_legendre(2*M+1);wt*=D/2
    u=(t+1)*D/2;B=b(u);I=wt@B**-3
    # Integrated Legendre basis, constant and antiderivatives normalized in derivative norm
    P=legvander(t,M)
    k=np.arange(1,M+1)
    L=np.column_stack([np.ones(len(u)),u,(P[:,2:]-P[:,:-2])*D/(2*(2*k[1:]-1))])
    grad=np.column_stack([np.zeros(len(u)),P[:,:-1]])
    scale=np.r_[1,np.sqrt((2*k-1)/D)]
    L*=scale;grad*=scale
    left=np.eye(M+1)[0];right=left.copy();right[1]=sqrt(D)
    mass=L.T@((wt*B)[:,None]*L)
    A=2*mass+grad.T@((wt*B)[:,None]*grad)
    W=mass+(np.outer(left,left)+np.outer(right,right)/w)/g
    e,V=eigh(W,A)
    lam=1/e[::-1][:N];V=V[:,::-1][:,:N];V=V/V[0]
    mu=np.sqrt(lam);f=L@V;df=grad@V
    fd=right@V;phi=fd/w**2
    J=(wt*B)@(f**2+df**2/2)
    K=I*phi/J
    T=.5*(1-phi*np.exp(1j*mu*D))+1.5j*mu*((wt*B**2)@(f*np.exp(1j*np.outer(u,mu))))
    q=K/lam
    # G from quadrature, reduction of order for L v=G
    def rhs(z,y):
        i,F,H,R=y
        G=b(z)**-2+2*p(z)*b(z)*i
        return b(z)**-3,b(z)**3*i,b(z)*G**2,(-1/g-H)/(b(z)*G**2)
    grid=np.linspace(0,D,max(201,4*N+1))
    sol=solve_ivp(rhs,[0,D],np.zeros(4),method='DOP853',rtol=2e-13,atol=2e-15,t_eval=grid)
    assert sol.success
    i,F,H,R=sol.y;G=b(grid)**-2+2*p(grid)*b(grid)*i
    c=(G[-1]/g+(1/g+H[-1])/(b(D)*G[-1]))/(2*b(D)*I)-R[-1]
    slow=b(grid)**2*G*(c+R)
    # basis on grid
    P=legvander(2*grid/D-1,M)
    X=np.column_stack([np.ones(len(grid)),grid,(P[:,2:]-P[:,:-2])*D/(2*(2*k[1:]-1))])*scale
    vals=X@V
    assert np.all((np.diff(np.sign(vals),axis=0)!=0).sum(axis=0)==np.arange(N))
    modes=[];conv=[]
    for n in range(N):
        modes.append(dict(r=r,n=n,mu=mu[n],lam=lam[n],J=J[n],K=K[n],fD=fd[n],Tre=T[n].real,Tim=T[n].imag,T=abs(T[n]),q=q[n],pulse=q[n]*(phi[n]-1)/2))
    for j in [1,2,4,8,16,24,N]:
        v=b(grid)**2*(vals[:,:j]@q[:j])
        conv.append(dict(r=r,count=j,max_grid=max(abs(v-slow)),endpoint=(v[-1]-v[0])/2,projection_gap=I*G[-1]/w**2-J[:j]@K[:j]**2))
    C=3*F[-1];delta=(slow[-1]-slow[0])/2
    alpha=np.sqrt(w)*pi/D
    # trace inequality and integrated flight bound
    trace=D**-.5+sqrt(2*D)
    BT=trace*(1+w**-2)+1.5*(2*r+sqrt(2))*sqrt(wt@B**3)
    geo=dict(r=r,D=D,I=I,C=C,S0=slow[0],SD=slow[-1],delta=delta,light=modes[0]['pulse'],Cm1=2*C/3+delta,light_share=modes[0]['pulse']/delta,alpha=alpha,BT=BT,GT=sqrt(I*G[-1]/w**2),Tas=3*(wt@B**1.5)/(4*g))
    return modes,conv,geo
if __name__=='__main__':
    a=[];b=[];c=[]
    for r in [1,2,5,10]:
        x,y,z=compute(r,128);x2,_,_=compute(r,100)
        diff=max(abs(u[k]-v[k])/max(1e-16,abs(u[k])) for u,v in zip(x,x2) for k in ['mu','K','J','T','fD'])
        print(r,diff,y[-1]);assert diff<1e-7
        a+=x;b+=y;c.append(dict(**z,grid_change=diff))
    write('spectrum',a);write('static',b);write('geo',c)
