"""H77 first calculation. Python 3, numpy, scipy, sympy. k=1.
Local symbolic Ricci check, profile quadrature vs ODE, and null pulse timing.
No nonlinear field evolution or stability test is implied.
"""
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp

def ricci_check():
    # At t=0, H=e, R(t)=sqrt(1+2et). The t jets are those of
    # s(t,z)=e^2 f(z)/(1+2et)^2. Expand the Ricci tensor directly.
    t,z,e=sp.symbols('t z e')
    a=sp.Function('a')(z)
    f=sp.Function('f')(z)
    coords=(t,*sp.symbols('x1:4'),z)
    def calc(pert):
        s=pert*e**2*f/(1+2*e*t)**2
        g=[-a**2*sp.exp(-6*s)]+[a**2*(1+2*pert*e*t)*sp.exp(2*s)]*3+[a**2]
        def d(x,i): return sp.diff(x,coords[i])
        I=range(5)
        G={(i,j,k):((i==k and d(g[i],j) or 0)+(i==j and d(g[i],k) or 0)
                    -(j==k and d(g[j],i) or 0))/(2*g[i]) for i in I for j in I for k in I}
        out=[]
        for j,k in ((0,0),(1,1),(4,4),(0,4)):
            R=sum(d(G[i,j,k],i)-d(G[i,j,i],k)+sum(G[i,i,l]*G[l,j,k]-G[i,k,l]*G[l,j,i] for l in I) for i in I)
            out.append(sp.simplify((R/g[j] if j==k else R).subs(t,0)))
        return out
    vac=calc(0)
    for i,(X,Y) in enumerate(zip(calc(1),vac)):
        res=sp.series(X-Y,e,0,4).removeO().expand().subs(sp.diff(f,z,2),1-3*sp.diff(a,z)/a*sp.diff(f,z))
        assert sp.simplify(res)==0,(i,res)
    print("Ricci tt, ii, zz, tz through order 3 passed")

def run(r,w):
    D=np.log((1/w+np.sqrt(w**(-2)+r*r-1))/(1+r))
    def b(u):return np.cosh(u)+r*np.sinh(u)
    def integ(fn,x):return quad(fn,0,x,epsabs=1e-14,epsrel=1e-13)[0]
    def J(u):return integ(lambda v:b(v)**-3,u)
    C=3*integ(lambda u:b(u)**3*J(u),D)
    def ode(u,y):
        return [y[1],1+3*(np.sinh(u)+r*np.cosh(u))/b(u)*y[1]]
    p=solve_ivp(ode,[0,D],[0.,0.],method='DOP853',atol=1e-15,rtol=2e-13,dense_output=True)
    assert p.success and abs(3*p.y[0,-1]-C)<1e-11
    # For k=M5=1, rho/e^2 = 6 J(D)/w^4. Negative brane Israel condition.
    assert abs(p.y[1,-1]-J(D)/w**3)<1e-11
    if r==1: assert abs(C-((w**-3-1)/3-D))<1e-12
    print(f"r={r:g}, w={w:.10f}, D={D:.11f}, I3={J(D):.11f}, C={C:.12f}")
    errors=[]
    for e in (.01,.005,.0025,.00125):
        # t(0)=0, Y=dt(z)/dt_em. Integrate null transport in truncated metric.
        def ray(u,y):
            t,Y=y
            s=e**2*p.sol(u)[0]/(1+2*e*t)**2
            rate=np.exp(3*s)
            return rate,-12*e*s*rate*Y/(1+2*e*t)
        sol=solve_ivp(ray,[0,D],[0.,1.],method='DOP853',atol=2e-15,rtol=1e-13)
        assert sol.success
        t,Y=sol.y[:,-1]
        s=e**2*p.y[0,-1]/(1+2*e*t)**2
        coeff=-np.expm1(np.log(Y)-3*s)/e**2
        errors.append(abs(coeff-C))
        print(f"  H/k={e:.5f} pulse coefficient={coeff:.11f} abs diff={errors[-1]:.3e}")
    assert all(.45<x<.55 for x in np.array(errors[1:])/errors[:-1])
if __name__=='__main__':
    ricci_check()
    for r in (1,2,5,10):run(r,.5779741114)
    print("All checks passed")
