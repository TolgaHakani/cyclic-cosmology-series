"""Time-reversal shooting in a prescribed background, plus the distinct
constant-curvature Hamiltonian constraint at the wave's zero crossing."""
import numpy as np
from scipy.optimize import root
from sonda import calc
from hiz import calc as slice_data
from kararlilik import table
def tracking(nu):
    # Same initial inputs for all direct tests at both resolutions.
    ev,x,j,q,T,d=calc(nu,32,True)
    ref,*_=calc(nu,40,True,4001)
    b=1.e-3
    a=ev(b,x,j)
    c=ref(b,x,j,rtol=1.e-13)
    flat=ref(0.,x,j,rtol=1.e-13)
    def shoot(y):
        return ev(b,*y,periods=.5,rtol=3.e-13)[1:]
    sol=root(shoot,[x,j],tol=1.e-11)
    assert max(abs(sol.fun))<1.e-9,sol
    z=ref(b,*sol.x,rtol=1.e-13)
    w=ref(b,*sol.x,rtol=2.e-11,method="Radau")
    assert max(abs(z))<1.e-8 and max(abs(w))<1.e-8
    return [nu,b,x,j,max(abs(flat)),*a,max(abs(a-c)),*sol.x,max(abs(sol.fun)),*z,max(abs(w))]
if __name__=='__main__':
    rows=[tracking(n) for n in [1,4]]
    for t in rows:print(t,flush=True)
    table("atis","nu alpha x0 j0 no_wave_max old_chi old_P old_phi resolution_diff x0_new j_new half_error new_chi new_P new_phi radau_max",rows)
    rows=[]
    for d in [.025,-.010773513306,.025129463019]:
        for alpha in [.001,.005,.01]:
            data=slice_data(36,d,alpha)
            crit=data[5]**2
            for ratio in [-1,0,.5,.99,1,1.01]:
                # Fixed spatial metric of scalar curvature 6*k3 before multiplying by A^2.
                k3=ratio*crit
                H2=crit-k3
                rows.append([d,alpha,crit,ratio,k3,H2,int(H2>=0),np.sqrt(H2) if H2>=0 else '',data[8]])
    table("egrilik","delta alpha Kcrit ratio K3 H2 real absH_if_real original_residual",rows)
