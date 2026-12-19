"""Independent check for r=1, beta=0.1 and width=9, using one time per mode."""
from math import exp,sqrt,pi
import csv,numpy as np
from scipy.integrate import solve_ivp
from scipy.special import jv,yv,jvp,yvp
from modes import save,recover
def calc(u,cut,tol):
    h=.01/(1.3884479618314165*u)
    g=.1/u
    s=9*u
    # Gauss-Laguerre solution for the prepared dust branch
    v,w=np.polynomial.laguerre.laggauss(48)
    k=1.5*h*v
    a=w@(1/(1+k*k))
    b=-w@(k/(1+k*k))
    def deriv(t,S):
        x,j,y,q=S
        E=exp(-g*t)
        L=exp(-t/s)
        W=(E-g*s*L)/(1-g*s)
        return (h*sqrt(x*W+j)/x, x*g*(E-L)/(1-g*s),q,W*x**(-1.5)-(1+.75*h*h*j/x**4)*y)
    sol=solve_ivp(deriv,[0,cut/g],[1.,0.,a,b],method='DOP853',rtol=tol,atol=tol*1e-4)
    assert sol.success
    x,j,y,q=sol.y[:,-1]
    z=x*x/(2*h*sqrt(j))
    M=sqrt(pi*z/2)*np.array([[jv(.25,z),yv(.25,z)],[jvp(.25,z)+jv(.25,z)/(2*z),yvp(.25,z)+yv(.25,z)/(2*z)]])
    assert abs(np.linalg.det(M)-1)<1e-10
    return np.linalg.norm(np.linalg.solve(M,[y,q]))
if __name__=='__main__':
    data=[d for d in csv.DictReader(open('input80.csv')) if d['r']=='1' and float(d["width"])==9 and int(d["mode"])<3]
    x=np.array([float(d['freq'])**2 for d in data])
    rows=[]
    for cut,tol in [(32,2e-11),(36,1e-12)]:
        R=np.array([calc(sqrt(z),cut,tol) for z in x])
        diff=max(abs(R/[float(d['amp']) for d in data]-1))
        A,B,D,e,b,s=recover(x,R**(-2))
        rows.append(dict(cut=cut,rtol=tol,R0=R[0],R1=R[1],R2=R[2],max_relative=diff,holdout=e,beta_fit=b,s_fit=s))
        assert diff<1e-6 and abs(b-.0729118)<1e-6
    save('expansion',rows)
