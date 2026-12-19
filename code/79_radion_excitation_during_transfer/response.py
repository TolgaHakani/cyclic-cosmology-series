"""Direct IVP and homogeneous Green quadrature, tau=m0(t-ti)."""
from geometry import OUT,write
from scipy.integrate import solve_ivp,quad
from scipy.special import jv,yv,jvp,yvp
import numpy as np, csv
from math import sqrt,exp,pi,hypot
def data(h):
    c=1.5*h
    return [quad(lambda u:exp(-u)*(-c*u)**j/(1+(c*u)**2),0,80,epsabs=2e-15,epsrel=1e-13)[0] for j in [0,1]]
def project(H):
    z=.5/H
    M=sqrt(pi*z/2)*np.array([[jv(.25,z),yv(.25,z)],[jvp(.25,z)+jv(.25,z)/(2*z),yvp(.25,z)+yv(.25,z)/(2*z)]])
    assert abs(np.linalg.det(M)-1)<1e-9
    return np.linalg.inv(M)
def run(h,g,L=30,tol=2e-11):
    T=L/g
    def direct(t,a):
        x,H,q,v,b,u=a
        d=exp(-g*t)*x**-3
        return x*H,-2*H*H+.5*h*h*d,v,d-q-3*H*v,u,d-b-3*H*u
    q,v=data(h)
    a=solve_ivp(direct,(0,T),[1,h,q,v-1.5*h*q,0,0],method='DOP853',rtol=tol,atol=tol*1e-4)
    assert a.success
    x,H,Q,V,B,U=a.y[:,-1]
    def basis(t,a):
        X,j,c,p,s,l=a
        D=X*exp(-g*t)
        H=h*sqrt(D+j)/X**2
        W=1+.75*h*h*j/X**4
        return X*H,g*D,p,-W*c,l,-W*s
    b=solve_ivp(basis,(0,T),[1,0,1,0,0,1],method='DOP853',rtol=tol*.1,atol=tol*.001,dense_output=True)
    assert b.success
    X,j,c,p,s,l=b.y[:,-1]
    assert abs(X/x-1)+abs(H*x*x/h/sqrt(j)-1)<1e-8
    # Gauss quadrature on intervals resolving both decay and oscillation
    z,w=np.polynomial.legendre.leggauss(12)
    n=int(max(T/3,L))+1
    t=((np.arange(n)[:,None]+(z+1)/2)*T/n).ravel()
    A,_,C,_,S,_=b.sol(t)
    wt=np.tile(w,n)*T/(2*n)*np.exp(-g*t)*A**-1.5
    M=project(h*sqrt(j)/X**2)@np.array([[c,s],[p,l]])
    rows=[]
    for name,iv,fin in [('dust',[q,v],[Q,V]),('zero',[0,0],[B,U]),('rest',[1,1.5*h],None),('track',[1,-g-1.5*h],None)]:
        vec=M@(np.array(iv)+[-S@wt,C@wt])
        amp=hypot(*vec)
        raw=err=''
        if fin:
            raw=hypot(*(project(H)@np.array([fin[0],fin[1]+1.5*H*fin[0]])))*x**1.5
            err=abs(raw/amp-1)
            assert err<2e-6,(g,err)
        rows.append(dict(prep=name,gamma=g,h=h,xend=X,Hend_m=H,j=j,cos=vec[0],sin=vec[1],green=amp,direct=raw,relative=err))
    return rows
if __name__=='__main__':
    rows=[]
    for d in csv.DictReader((OUT/'geometry.csv').open()):
        h=.01/sqrt(float(d['lambda0']))
        for g in [.01,.03,.1,.3,1,3,10,100]:
            group=run(h,g)
            for a in group:
                A=a['green']*float(d['U'])
                ratio=A/float(d['Amax01'])
                x=(a['j']/ratio)**.4
                rows.append(dict(r=d['r'],**a,A=A,ratio_max=ratio,ratio_star=A/float(d['Qeq01']),x_cross=x,post_interval=x>a['xend'],local_ratio_star=A*a['xend']**6.5/(a['j']**2*float(d['Qeq01']))))
            print(d['r'],g,group[0]['green'],rows[-4]['x_cross'],rows[-4]['xend'],flush=True)
    write('response.csv',rows)
    print('max error',max(a['relative'] or 0 for a in rows))
