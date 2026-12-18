"""Paper 76 / independent audit by Claude (Hype). Run after h76.py in the same folder:
python3 -I audit76.py      Needs NumPy, SciPy, SymPy. Deterministic. Nothing is written.
"""
import csv, random
from math import sqrt, log, pi, exp, inf
import numpy as np, scipy.linalg as sl, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def cheb(N):
    x=np.cos(pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; D=np.outer(c,1/c)/(X-X.T+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
def ccw(N):
    th=pi*np.arange(N+1)/N; w=np.zeros(N+1); v=np.ones(N-1)
    for k in range(1,N//2): v-=2*np.cos(2*k*th[1:-1])/(4*k*k-1)
    v-=np.cos(N*th[1:-1])/(N*N-1); w[1:-1]=2*v/N; w[0]=w[-1]=1/(N*N-1); return w
def Dend(w,r): return log((1/w+sqrt(1/w**2+r*r-1))/(1+r))
def modes(w,r,h,gp,gm,N=64,nm=2):
    """Chebyshev collocation for (12) with the eigenvalue-dependent conditions (13)."""
    D=Dend(w,r); Dx,x=cheb(N); u=D*(1-x)/2; Du=-(2/D)*Dx; q=ccw(N)*D/2
    b=np.cosh(u)+r*np.sinh(u); P=(np.sinh(u)+r*np.cosh(u))/b; beta=2*(1-h*h)
    A=-Du@Du-np.diag(P)@Du+beta*np.eye(N+1); B=np.eye(N+1)
    A[0]=Du[0]; B[0]=0; B[0,0]=-1/gp
    A[N]=Du[N]; B[N]=0; B[N,N]=1/gm
    ev,V=sl.eig(A,B); ok=np.isfinite(ev)&(abs(ev.imag)<1e-8)&(ev.real>-1e-9)&(ev.real<1e6)
    ev=ev[ok].real; V=V[:,ok].real; out=[]; I3=(q*b**-3).sum()
    for i in np.argsort(ev)[:nm]:
        F=V[:,i]/V[0,i]; Fp=Du@F; J=(q*b*(F*F+Fp*Fp/beta)).sum(); ap=I3/(3*J)
        out.append((ev[i]-4*h*h,F[-1],ap,ap*F[-1]**2/w**4,int(((F[:-1]*F[1:])<0).sum())))
    return out
def riccati(w,r,gp,gm,lo,hi):
    """h=0. Shooting on R=F'/F with an implicit integrator."""
    D=Dend(w,r)
    def res(L):
        s=solve_ivp(lambda t,y:[(2-L)-y[0]**2-(np.sinh(t)+r*np.cosh(t))/(np.cosh(t)+r*np.sinh(t))*y[0]],[0,D],[-L/gp],method='Radau',rtol=1e-13,atol=1e-15)
        return s.y[0,-1]-L/gm
    return brentq(res,lo,hi,xtol=1e-14,rtol=1e-14)

def numeric():
    rows=list(csv.DictReader(open('scan76.csv'))); mx=np.zeros(3)
    for q in rows:
        w,r,h,g=(float(q[c]) for c in 'wrhg'); m=modes(w,r,h,g,g)[0]; assert m[4]==0
        am=float(q['alpha_minus'])
        mx=np.maximum(mx,[abs(m[0]-float(q['m0_squared_over_k_squared'])),abs(m[1]-float(q['F_end'])),abs(m[3]-am)/am])
    print('scan76.csv rows',len(rows),'max |d m0^2/k^2|, |d F_end|, rel d alpha-:',*mx)
    assert len(rows)==180 and mx[0]<5e-7 and mx[1]<1e-7 and mx[2]<1e-7
    print('sensitivity76.csv: g+, g-, d alpha- (spectral), d m0^2/k^2 (Riccati)')
    for q in csv.DictReader(open('sensitivity76.csv')):
        w,gp,gm,am,m2=(float(q[c]) for c in ['w','g_plus','g_minus','alpha_minus','m0_squared_over_k_squared'])
        s=modes(w,10.,0.,gp,gm)[0]; m=2. if gp==gm==inf else riccati(w,10.,gp,gm,s[0]-1e-3,min(s[0]+1e-3,2.))
        print(gp,gm,s[3]-am,m-m2); assert abs(s[3]-am)<1e-7 and abs(m-m2)<1e-8
    w=.347; D=Dend(w,1.); nu=1.5**.5*0+sqrt(2.25-6*.25); A=nu/np.tanh(nu*D); s=sqrt(A*A-nu*nu+.25)
    g1,g2=(A+s)/(nu*nu-.25),1/(A+s)
    a,b=modes(w,1.,.5,g1,g1,nm=2),modes(w,1.,.5,g2,g2,nm=2)
    print('h=1/2 crossings',g1,g2,'lowest mode at g1',a[0][0],'modes at g2',b[0][0],b[1][0],'nodes',b[1][4])
    assert abs(a[0][0])<1e-8 and abs(b[1][0])<1e-8 and b[1][4]==1 and b[0][0]<0
    # Kofman, Martin, Peloso toy model: r=1, h=0, rigid. alpha_KMP=1, M=A0=1.
    for D in [8.,20.]:
        N=160; Dx,x=cheb(N); u=D*(1-x)/2; Du=-(2/D)*Dx; q=ccw(N)*D/2; b=np.exp(u)
        Aop=-Du@Du-Du+2*np.eye(N+1); Bop=np.eye(N+1); Aop[0]=Du[0]; Bop[0]=0; Aop[N]=Du[N]; Bop[N]=0
        ev,V=sl.eig(Aop,Bop); ok=np.isfinite(ev); ev=ev[ok].real; V=V[:,ok].real; o=np.argsort(ev); rat=[]
        for n in range(2):
            F=V[:,o[n]]; Fp=Du@F; J=(q*b*(F*F+Fp*Fp/2)).sum(); k=1/sqrt(3)
            ours=abs(b[-1]**2*F[-1])/(2*sqrt(3*J/k))
            kmp=exp(1.5*D)/(sqrt(2)*3**.75) if n==0 else 4*n*pi/(3*(sqrt(3)*D)**1.5)*exp(1.5*D)
            rat.append(kmp/ours)
        kap=pi/D; exact=4/3*sqrt((kap**2+2.25)*(kap**2+.25))
        print('KMP (41)/[(27),(30)] at D =',D,'radion',rat[0],'KK n=1',rat[1],'analytic KK ratio',exact)
        assert abs(rat[0]-sqrt(2*(1-exp(-D))))<1e-6 and abs(rat[1]-exact)<1e-6
    assert abs(4/3*sqrt(2.25*.25)-1)<1e-15

def symbolic():
    z,t,x,y,s,eps=sp.symbols('z t x y s epsilon'); k,H,r,m2,mu,e,xi,zi=sp.symbols('k H r m2 mu e xi z_i',real=True)
    v=sp.sqrt(3*(k**2-H**2)); Bf=sp.cosh(k*z)+r*sp.sinh(k*z); a=1/Bf; X=[z,t,x,y,s]
    Q=sp.Function('Q')(t,x); F=sp.Function('F')(z)
    Phi=Bf**2*F; Psi=-Phi/2; dphi=sp.Rational(3,2)/v*Bf**2*sp.diff(F,z)
    def geom(gd):
        n=len(gd); G=[[[0]*n for _ in range(n)] for _ in range(n)]
        for A in range(n):
            for B in range(n):
                for C in range(n):
                    tt=0
                    if A==C: tt+=sp.diff(gd[A],X[B])
                    if A==B: tt+=sp.diff(gd[A],X[C])
                    if B==C: tt-=sp.diff(gd[B],X[A])
                    G[A][B][C]=tt/(2*gd[A])
        def ric(B,D): return sum(sp.diff(G[A][B][D],X[A])-sp.diff(G[A][B][A],X[D])+sum(G[A][A][E]*G[E][B][D]-G[A][D][E]*G[E][B][A] for E in range(n)) for A in range(n))
        return G,ric
    gd=[a**2*(1+2*eps*Phi*Q),-a**2*(1+2*eps*Psi*Q)]+[a**2*sp.exp(2*H*t)*(1+2*eps*Psi*Q)]*3
    G,ric=geom(gd); R={(i,j):ric(i,j) for i in range(5) for j in range(i,5)}
    Rs=sum(R[(i,i)]/gd[i] for i in range(5))
    phi=v*z+eps*dphi*Q; dph=[sp.diff(phi,c) for c in X]; kin=sum(dph[i]**2/gd[i] for i in range(5))/2
    V=6*k**2*(1-r**2)-sp.Rational(3,2)*v**2*Bf**2+eps*(-3*v*Bf*sp.diff(Bf,z))*dphi*Q
    q0,qt,qx,qtt,qtx,qxx,f0,f1,f2=sp.symbols('q0 qt qx qtt qtx qxx f0 f1 f2')
    Qxx=sp.exp(2*H*t)*(m2*Q+sp.diff(Q,t,2)+3*H*sp.diff(Q,t))
    Fzz=-sp.diff(Bf,z)/Bf*sp.diff(F,z)+(sp.Rational(2,3)*v**2-m2-4*H**2)*F
    def jets(E):
        for o,n in [(sp.Derivative(Q,t,x),qtx),(sp.Derivative(Q,x,t),qtx),(sp.Derivative(Q,(t,2)),qtt),(sp.Derivative(Q,(x,2)),qxx),(sp.Derivative(Q,t),qt),(sp.Derivative(Q,x),qx),(sp.Derivative(F,(z,2)),f2),(sp.Derivative(F,z),f1)]: E=E.subs(o,n)
        return E.subs({Q:q0,F:f0})
    base={k:1.0,H:0.37,r:2.3,m2:0.61,z:0.41,t:0.23,x:0.7,mu:5.3}; random.seed(5)
    rnd=lambda:{c:random.uniform(.3,1.7) for c in (q0,qt,qx,qtt,qtx,qxx,f0,f1,f2)}
    N=lambda E,d:abs(complex(sp.N(E.subs(d),25)))
    worst=0
    for (i,j) in [(0,0),(1,1),(2,2),(3,3),(0,1),(0,2),(1,2)]:
        E=R[(i,j)]/gd[i]-(Rs/2 if i==j else 0)-(dph[i]*dph[j]/gd[i]-((kin+V) if i==j else 0))
        E1=sp.diff(E,eps).subs(eps,0).subs(sp.Derivative(F,(z,3)),sp.diff(Fzz,z)).subs(sp.Derivative(F,(z,2)),Fzz).subs(sp.Derivative(Q,(x,2)),Qxx)
        worst=max(worst,N(E.subs(eps,0),base),N(jets(E1),{**base,**rnd()}))
    print('linearised Einstein equations for (4),(6),(11),(12): largest residual',worst); assert worst<1e-9
    sqrtG=a**5*sp.exp(3*H*t)*sp.sqrt(1+2*eps*Phi*Q)*(1+2*eps*Psi*Q)**2
    L2=jets((sp.diff(sqrtG*(Rs/2-kin),eps,2)/2).subs(eps,0))
    c=sp.diff(L2,qx,2)/2-sp.diff(sp.diff(L2,qxx),q0)
    want=-sp.Rational(1,2)*sp.exp(H*t)*a**3*(6*(Bf**2*f0/2)**2+(sp.Rational(3,2)/v*Bf**2*f1)**2)
    d={**base,**rnd()}; print('(19): gradient coefficient of the second-order action minus expected',N(c-want,d)); assert N(c-want,d)<1e-9
    nphi=sp.diff(phi,z)/sp.sqrt(gd[0]); Uphi=2*e*v*Bf+mu*eps*dphi*Q; U=6*e*sp.diff(Bf,z)+2*e*v*Bf*eps*dphi*Q
    R1=sp.diff(nphi-e*Uphi/2,eps).subs(eps,0).subs(sp.Derivative(F,(z,2)),Fzz)
    claim=sp.Rational(3,2)/v*Bf**3*Q*((sp.diff(Bf,z)/Bf-e*a*mu/2)*sp.diff(F,z)-(m2+4*H**2)*F)
    for ee in (1,-1):
        d={**base,e:ee,**rnd()}
        w1=N(jets(R1-claim),d); w2=max(N(jets(sp.diff(sp.diff(gd[i],z)/(2*gd[i]*sp.sqrt(gd[0]))+e*U/6,eps).subs(eps,0)),d) for i in (1,2))
        print('(13), e =',ee,': scalar junction minus claimed form',w1,' metric junction at first order',w2); assert w1<1e-9 and w2<1e-9
    # special harmonics: grad grad omega = -H^2 gamma omega
    om=sp.exp(H*t); g4=[-1]+[sp.exp(2*H*t)]*3; X4=[t,x,y,s]
    def hess(i):
        val=sp.diff(om,X4[i],2)
        for c_ in range(4):
            gam=2*sp.diff(g4[c_],X4[i]) if c_==i else 0
            gam-=sp.diff(g4[i],X4[c_])
            val-=gam/(2*g4[c_])*sp.diff(om,X4[c_])
        return sp.simplify(val+H**2*g4[i]*om)
    assert all(hess(i)==0 for i in range(4))
    eta=sp.Function('eta')(z); g0=[a**2,-a**2]+[a**2*sp.exp(2*H*t)]*3
    vec=[-sp.diff(eta,z)*om,-eta*sp.diff(om,t),0,0,0]
    lie=lambda A,B:(sum(vec[C]*sp.diff(g0[A],X[C]) for C in range(5)) if A==B else 0)+g0[B]*sp.diff(vec[B],X[A])+g0[A]*sp.diff(vec[A],X[B])
    assert sp.simplify(lie(0,1))==0
    Phig=sp.simplify(lie(0,0)/(2*a**2*om)); Psig=sp.simplify(lie(1,1)/(2*g0[1]*om)); assert sp.simplify(Psig-lie(2,2)/(2*g0[2]*om))==0
    eta2=sp.solve((Phig+2*Psig).doit(),sp.Derivative(eta,(z,2)))[0]
    red=lambda E:sp.simplify(E.doit().subs(sp.Derivative(eta,(z,4)),sp.diff(eta2,z,2)).doit().subs(sp.Derivative(eta,(z,3)),sp.diff(eta2,z)).doit().subs(sp.Derivative(eta,(z,2)),eta2))
    Fg=a**2*Phig; e0,e1=sp.symbols('e0 e1'); ev=lambda E:N(E.subs(sp.Derivative(eta,z),e1).subs(eta,e0),{**base,e0:.83,e1:-1.2})
    w1=ev(red(-v*sp.diff(eta,z)-sp.Rational(3,2)/v*Bf**2*sp.diff(Fg,z))); w2=ev(red(-sp.diff(Bf*sp.diff(Fg,z),z)+sp.Rational(2,3)*v**2*Bf*Fg))
    print('special sector: gauge modes in (11), (12) at lambda=0, residuals',w1,w2,' sample |F_gauge|',ev(red(Fg))); assert w1<1e-9 and w2<1e-9 and ev(red(Fg))>1e-3
    G0,_=geom(g0); Z=zi+eps*xi*om
    emb=[[sp.diff(Z,c_) if A==0 else (1 if X[A]==c_ else 0) for A in range(5)] for c_ in X4]
    nl=[1,-eps*xi*sp.diff(om,t),0,0,0]; nrm=sp.sqrt(sum(nl[A]**2/g0[A] for A in range(5))); nl=[c_/nrm for c_ in nl]
    Kab=lambda i:-(sp.diff(Z,X4[i],2)*nl[0]+sum(nl[A]*G0[A][B][C]*emb[i][B]*emb[i][C] for A in range(5) for B in range(5) for C in range(5)))
    qab=lambda i:sum(g0[A]*emb[i][A]**2 for A in range(5))
    Ub=6*e*sp.diff(Bf,z).subs(z,zi)+2*e*v*Bf.subs(z,zi)*v*(z-zi)+mu*(v*(z-zi))**2/2
    for ee in (1,-1):
        d={**base,e:ee,zi:0.41,xi:0.9}
        w1=max(N(sp.diff((Kab(i)/qab(i)+e*Ub/6).subs(z,Z),eps).subs(eps,0),d) for i in (0,1))
        sc=sp.diff((v/a-e*(2*e*v*Bf.subs(z,zi)+mu*v*(z-zi))/2).subs(z,Z),eps).subs(eps,0)
        gi=(mu/(2*k)-e*sp.diff(Bf,z)/k).subs(z,zi)
        w2=N(sc+e*v*k*xi*om*gi,d)
        print('displaced brane, e =',ee,': metric junction',w1,' scalar junction + e v k xi omega g',w2); assert w1<1e-9 and w2<1e-9

if __name__=='__main__':
    numeric(); symbolic(); print('all audit checks passed')
