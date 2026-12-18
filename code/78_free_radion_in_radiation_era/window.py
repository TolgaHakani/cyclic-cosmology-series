"""Envelope equality in the projected equation. k=1. No WKB time stepping."""
import csv
from pathlib import Path
from math import sin,cos,sqrt
from scipy.integrate import solve_ivp

out=Path(__file__).resolve().parent/'out'
e=.01
def integrate(l,z,ratio,tol,step):
    m=sqrt(l)
    # q=Q/Qeq_i; y=a^(3/2) sqrt(Z) q. Rotate (y,y'/m) by +mt.
    def rhs(t,u):
        a2=1+2*e*t
        H=e/a2
        b=z*H*H
        Z=1+b
        G=H*(3-4*b/Z)
        Gp=H**2*(-6+24*b/Z-16*(b/Z)**2)
        c,s=cos(m*t),sin(m*t)
        y=c*u[0]+s*u[1]
        # y''+m^2 y = (m^2-Omega^2)y + a^(3/2) m^2 a^-8/sqrt(Z)
        accel=(l*b/Z+Gp/2+G*G/4)*y+l*a2**(-3.25)/sqrt(Z)
        return -s*accel/m,c*accel/m
    def envelope(t,u):
        a2=1+2*e*t
        return ratio*a2**1.25*sqrt((u[0]**2+u[1]**2)/(1+z*(e/a2)**2))-1
    envelope.terminal=True
    envelope.direction=1
    sol=solve_ivp(rhs,(0,(36**2-1)/(2*e)),[0,0],events=envelope,rtol=tol,
                  atol=tol*.01,method='DOP853',max_step=step)
    assert sol.success and sol.status==1
    return sqrt(1+2*e*sol.t_events[0][0])
def main():
    rows=[]
    for d in csv.DictReader((out/'geometry.csv').open()):
        if float(d['gplus'])!=100:continue
        l,z,S,C,T=map(float,(d[k] for k in ('lambda0','zeta','S','C','Tabs')))
        ratio=S*e**2*T/(l*C)
        assert abs(ratio-float(d['Qeq01'])/float(d['Amax01']))<1e-15
        approx=ratio**(-.4)
        a=integrate(l,z,ratio,1e-9,4.)
        b=integrate(l,z,ratio,2e-11,2.)
        print(d['r'],ratio,approx,b,abs(a-b),flush=True)
        assert abs(a-b)<1e-5 and abs(approx/b-1)<.005
        rows.append(dict(r=d['r'],ratio=ratio,leading=approx,projected=b,
            convergence=abs(a-b),H_over_m=e/(sqrt(l)*b**2),eq_fraction=b**-6.5))
    with (out/'window.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
