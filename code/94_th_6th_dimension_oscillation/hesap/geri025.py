"""Classical one-k truncation with reciprocal brane-field coupling, fixed bulk."""
import numpy as np
from math import sin,cos,sqrt,acos,pi
from scipy.integrate import solve_ivp
from kararlilik import closure,table
from profil import tune
o=tune(.025);delta=o.d
j=o.j;r=o.r;ep=o.kap
def energy(X,k):
    q,p,y,w=X[:4]
    z=np.cos(q);a=1-ep*z*(1+delta-delta*z*z/3)
    E=.5*((w/a)**2+(k*a*y)**2)
    return a,E,np.sqrt((a**4+r+E)**2+a*a*(p*p+(j/(np.sin(q)*(1+delta*np.sin(q)**2)))**2))
def simulate(seed,alpha=1.,angle=0.,N=35,rtol=2.e-13,outer=False):
    k=o.k0*alpha
    a0=1-ep*o.u*(1+delta-delta*o.u**2/3)
    ini=[acos(o.u),0.,sqrt(2*seed)*cos(angle)/(a0*k),a0*sqrt(2*seed)*sin(angle),0.,0.]
    def fun(t,X):
        q,p,y,w=X[:4]; s=sin(q);b=s*(1+delta*s*s);z=cos(q);a=1-ep*z*(1+delta-delta*z*z/3);d=ep*b;bp=z*(1+3*delta*s*s)
        kin=(w/a)**2;pot=(k*a*y)**2;B=a**4+r+.5*(kin+pot)
        P=p*p+(j/b)**2
        # Use either conformal time or the autonomous outer Hamiltonian.
        h=sqrt(B*B+a*a*P) if outer else B
        return (a*a*p/h,(-B*d*(4*a**3+(pot-kin)/a)-a*d*P+a*a*j*j*bp/b**3)/h,
                B/h*w/(a*a),-B/h*(k*a)**2*y,(a/b)**2*j/h,B/h)
    def turn(t,X):return X[1]
    # Stop at 2*N+1 turning points (includes the initial minimum).
    turn.terminal=2*N+1
    sol=solve_ivp(fun,[0,26*(N+1)],ini,events=turn,method='DOP853',rtol=rtol,atol=rtol*.01,max_step=.15)
    assert sol.success and len(sol.t_events[0])==2*N+1
    a,E,H=energy(sol.y,k);drift=max(abs(H-H[0]))
    Z=sol.y_events[0].T
    a,E,HH=energy(Z,k)
    assert np.all(a[1::2]>a[::2][:-1]) and np.all(a[1::2]>a[2::2])
    return np.array([np.arange(N+1),Z[5,::2],a[::2],np.r_[a[1::2],np.nan],E[::2],Z[4,::2]/(2*pi),HH[::2]]).T,drift

if __name__=='__main__':
    main,d=simulate(1e-8)
    B,db=simulate(1e-8,outer=True)
    table('geri025','cycle eta a_min a_next_max E_section phi_over_2pi H',main)
    print('drift, outer drift, abs difference',d,db,np.nanmax(abs(B-main),axis=0))
    assert max(d,db)<1.e-9 and max(abs(main[:,4]-B[:,4]))<1e-7
    i=np.argmax(main[:,4]);print('max and final',main[i],main[-1])
    print('minimum of following max',np.nanmin(main[:,3]))
