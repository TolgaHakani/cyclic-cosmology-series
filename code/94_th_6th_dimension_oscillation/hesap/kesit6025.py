"""Einstein-sigma initial constraints on S2, per external cell.
b=M6=1, W follows the deformed model with delta=0.025. Smooth local density chosen for illustration only.
Spectral representation with real cos(m phi) and normalized associated Legendre.
"""
import numpy as np
from scipy.special import roots_legendre,sph_harm_y
from scipy.linalg import cho_factor,cho_solve
from kararlilik import closure,table
from profil import tune
o=tune(.025);d=o.d;kap=o.kap
class Grid:
    def __init__(self,L,extra=0,deriv=False):
        self.L=L; n=2*L+12+extra; self.np=4*L+32+2*extra
        z,w=roots_legendre(n)
        th=np.arccos(z)
        self.w=w; self.z=z[:,None]
        self.ph=2*np.pi*np.arange(self.np)[None,:]/self.np
        self.G=1+d*(1-self.z**2)
        self.W=1-kap*self.z*(1+d-d*self.z**2/3)
        self.Q=self.W**4
        self.Y=[];self.lams=[];self.inv=[];self.grad=[]
        
        for m in range(L+1):
            ell=np.arange(m,L+1)[None,:];lam=ell*(ell+1)
            B=sph_harm_y(ell,m,th[:,None],0,diff_n=1)
            B,Bp=B
            grad=np.sqrt(2*np.pi)*Bp[:,:,0].real
            self.grad.append(grad)
            B=np.sqrt(2*np.pi)*B.real
            self.Y.append(B);self.lams.append(lam.ravel())
            M=1.5*(grad.T@((w[:,None]*self.Q*self.G)*grad)+B.T@((w[:,None]*self.Q*m*m/(self.G*(1-self.z**2)))*B))
            self.inv.append(cho_factor(M[1:,1:] if m==0 else M))
    def source(self,amp):
        # Smooth density and covariant current with |J|<=rho.
        z=self.z;s=np.sqrt(1-z*z);W=self.W
        F=(1-6*d+9*d*s*s)/self.G-2*kap*z*(1+3*d*s*s)/W+3*(kap*s*self.G/W)**2
        dot=z*o.u+s*np.sqrt(1-o.u**2)*np.cos(self.ph)
        rho=amp*np.exp(10*(dot-1))
        v=o.j*(1-kap*o.u*(1+d-d*o.u**2/3))/(o.e*np.sqrt(1-o.u**2)*(1+d*(1-o.u**2)))
        assert 0<v<1
        # J uses the projection of gradient of sin(chi) sin(phi), unit bound for d>=0.
        jchi=v*rho*z*np.sin(self.ph);jphi=v*rho*s*np.cos(self.ph)
        pi1=jchi/F;pi2=jphi/(F*s*s*self.G**2)
        err=max(abs(jchi-F*pi1).max(),abs(jphi-F*s*s*self.G**2*pi2).max())
        return rho+.5*F*(pi1*pi1+s*s*pi2*pi2),err
    def avg(self,X):
        return (self.w*self.G[:,0])@np.mean(X,axis=1)/2
    def synth(self,coef,mode=0):
        mat=self.grad if mode==1 else self.Y
        C=np.column_stack([B@((-l*v) if mode==2 else v) for B,v,l in zip(mat,coef,self.lams)])
        C[:,1:]*=.5
        return np.fft.irfft(C,n=self.np,axis=1)*self.np
    def solve(self,amp):
        S,_=self.source(amp)
        X=1.;w2=self.W**2
        for it in range(50):
            h2=self.avg(self.Q*X*S)/(3*self.avg(w2))
            rhs=self.Q*X*S-3*h2*w2
            c=np.fft.rfft(rhs,axis=1).real/self.np
            coef=[]
            for m,B in enumerate(self.Y):
                v=B.T@(self.w*self.G[:,0]*c[:,m])
                coef.append(np.r_[0.,cho_solve(self.inv[0],v[1:])] if m==0 else cho_solve(self.inv[m],2*v))
            coef[0][0]=np.sqrt(2)*(1-self.avg(w2*(self.Y[0]@coef[0])[:,None])/self.avg(w2))
            Y=self.synth(coef)
            error=np.max(abs(X-Y))
            X=Y
            if error<1e-14:break
        assert it<49 and np.min(X)>0
        return coef,h2,it+1
    def check(self,amp,coef,h2):
        S,jerr=self.source(amp)
        X=self.synth(coef)
        W=self.W;s=np.sqrt(1-self.z**2)
        second=self.synth([-m*m*c for m,c in enumerate(coef)])
        res=-1.5*(self.synth(coef,2)+(2*d*s*self.z/self.G+4*kap*s*self.G/W)*self.synth(coef,1)+(self.G**-2-1)*second/(s*s))+3*h2/W**2-X*S
        return [h2,np.min(X),np.max(X),np.max(abs(res/X)),jerr,abs(self.avg(W*W*(X-1))),np.max(abs(X-np.mean(X,axis=1)[:,None]))]
if __name__=='__main__':
    rows=[]
    for L in [12,24,36,48]:
        gr=Grid(L);test=Grid(L,extra=7,deriv=True)
        for amp in [0.,.001,.01,.1]:
            coef,h2,n=gr.solve(amp)
            checks=test.check(amp,coef,h2)
            rows.append([L,amp,n,*checks])
            print(*rows[-1])
    assert max(r[6] for r in rows[-4:])<1e-10
    table('kesit6025','L amp iterations H2 Xmin Xmax constraint_max J_error norm_error max_nonaxial',rows)
