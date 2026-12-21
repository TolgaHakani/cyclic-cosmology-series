"""Classical one-k truncation with reciprocal brane-field coupling, fixed bulk."""
import numpy as np
from math import sin,cos,sqrt,acos,pi
from scipy.integrate import solve_ivp
from kararlilik import closure,table
o,_=closure()
j=o.j;r=o.r;ep=o.ep
def energy(X,k):
    q,p,y,w=X[:4]
    a=1-ep*np.cos(q)
    E=.5*((w/a)**2+(k*a*y)**2)
    return a,E,np.sqrt((a**4+r+E)**2+a*a*(p*p+(j/np.sin(q))**2))
def simulate(seed,alpha=1.,angle=0.,N=35,rtol=2.e-13,outer=False):
    k=o.k0*alpha
    a0=1-ep*o.u
    ini=[acos(o.u),0.,sqrt(2*seed)*cos(angle)/(a0*k),a0*sqrt(2*seed)*sin(angle),0.,0.]
    def fun(t,X):
        q,p,y,w=X[:4]; b=sin(q);z=cos(q);a=1-ep*z;d=ep*b
        kin=(w/a)**2;pot=(k*a*y)**2;B=a**4+r+.5*(kin+pot)
        P=p*p+(j/b)**2
        # Use either conformal time or the autonomous outer Hamiltonian.
        h=sqrt(B*B+a*a*P) if outer else B
        return (a*a*p/h,(-B*d*(4*a**3+(pot-kin)/a)-a*d*P+a*a*j*j*z/b**3)/h,
                B/h*w/(a*a),-B/h*(k*a)**2*y,(a/b)**2*j/h,B/h)
    def turn(t,X):return X[1]
    # Stop at 2*N+1 turning points (includes the initial minimum).
    turn.terminal=2*N+1
    sol=solve_ivp(fun,[0,14*(N+1)],ini,events=turn,method='DOP853',rtol=rtol,atol=rtol*.01,max_step=.15)
    assert sol.success and len(sol.t_events[0])==2*N+1
    a,E,H=energy(sol.y,k);drift=max(abs(H-H[0]))
    Z=sol.y_events[0].T
    a,E,HH=energy(Z,k)
    assert np.all(a[1::2]>a[::2][:-1]) and np.all(a[1::2]>a[2::2])
    return np.array([np.arange(N+1),Z[5,::2],a[::2],np.r_[a[1::2],np.nan],E[::2],Z[4,::2]/(2*pi),HH[::2]]).T,drift
if __name__=='__main__':
    head='cycle eta a_min a_next_max E_section phi_over_2pi H'
    main,d=simulate(1.e-8)
    print('cycle eta a_min a_max E phi H')
    print(main[::3])
    print('eta energy drift',d)
    table('geri',head,main)
    check=[]
    for alt,rtol in [(False,3e-12),(True,2e-13)]:
        B,db=simulate(1.e-8,outer=alt,rtol=rtol)
        print('outer,tol,energy drift,differences',alt,rtol,db,np.nanmax(abs(B-main),axis=0))
        check.append([int(alt),rtol,db,*np.nanmax(abs(B-main),axis=0)[1:]])
    table('geri_hata','outer rtol max_H_drift delta_eta delta_min delta_max delta_E delta_phi_turn delta_H',check)
    probes=[]
    for seed,alpha,angle in [(0.,1.,0.),(1.e-8,.7,0.),(1.e-8,1.,0.),(1.e-8,1.,pi/2),(1.e-6,1.,0.),(1.e-10,1.,0.)]:
        data,err=simulate(seed,alpha,angle)
        i=np.argmax(data[:,4])
        probes.append([seed,alpha,angle,i,data[i,4],data[-1,4],max(data[:,2]),min(data[:-1,3]),err])
    print('seed alpha angle cycle_at_max E_peak E_end max_min min_max drift',*probes,sep='\n')
    table('tohum','E0 alpha phase cycle_peak Epeak E35 highest_min lowest_max H_drift',probes)
    assert d<1e-9 and max(v[6] for v in check)<1e-5
    assert main[-1,4]<main[:,4].max()/10
