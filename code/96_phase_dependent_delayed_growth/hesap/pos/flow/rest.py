"""Instantaneous unrestricted accelerations for the initial state; no trajectory.
Inputs: IX root and path to the density directory of the review package.
Units M_6^4. Internal pressures are isotropic. Weak sigma tested independently.
"""
from weak import Ground,np,sys,Path,geom,test,ix,norm,csv,out,sources
from scipy.special import roots_legendre
den=Path(sys.argv[2]).resolve()
results=[]; tests=[]
for tag,degree,n in [('k32',150,384),('k32fine',196,512)]:
 b=Ground(s=.5,k=32,N=degree,n=n);m=b.f.m;w=m.w
 y=np.load(ix/'h96f_32/audit'/(tag+'.npz'))['Y24'][0];assert max(abs(y[33:]))==0
 q=b.q+y[1:33]
 dy=b.rhs(0.,y);Hd=dy[33];acc=dy[34:]
 *_,J,r,L,K,H,v=b.props(y)
 assert abs(Hd-(K-r/6))<1e-14
 z,wz=roots_legendre(n);P=np.polynomial.legendre.legvander(z,n)
 ints=np.empty((n,n));ints[:,0]=z+1;ints[:,1:]=(P[:,2:]-P[:,:-2])/(2*np.arange(1,n)+1)
 I=ints@((np.arange(n)+.5)[:,None]*P[:,:n].T*wz[None,:])
 # derivative in z via Lagrange basis at Gauss-Legendre nodes
 bary=(-1.)**np.arange(n)*np.sqrt(wz*(1-z**2))
 dist=z[:,None]-z[None,:];np.fill_diagonal(dist,1.)
 dz=(bary[None,:]/bary[:,None])/dist;np.fill_diagonal(dz,0.)
 np.fill_diagonal(dz,-dz.sum(axis=1))
 rms=lambda u:np.sqrt(w@(u*u))
 dell=lambda x: -m.R/m.L*(dz@x)
 p,dp,ddp,u,du,nu,dnu,ddnu,X,dX=m.H@q
 oldp=m.H[0]@acc;olds=(m.H[3]-m.H[5])@acc/2
 f=np.arccos(z)+X/m.L;df=(1+dX-X*m.Lchi/m.L**2)/m.L
 _,_,_,_,F,_,V,Jf,_=geom(np.cos(f),8.,.2)
 B=F*Jf**2
 N2=(m.W*np.exp(p))**2;al=m.A+dp;d=m.D+dnu
 ap=m.A*(m.D-m.A)+ddp
 KB=np.exp(-2*u)*(m.K-2*m.D*dnu-dnu**2-ddnu+du*d)
 A=N2*np.exp(-2*u)*(ap+(d-du)*al+4*al**2)
 rl=N2*(KB-4*np.exp(-2*u)*(ap-du*al+al**2))
 rp=N2*(KB-4*np.exp(-2*u)*d*al)
 kin1=N2*np.exp(-2*u)*B*df**2
 kin2=N2*np.exp(-2*nu)*F*np.sin(f)**2/m.R**2
 rho=.5*(kin1+kin2)+N2*V
 Y=np.load(den/('profiles_'+tag+'.npz'))['Y'][0]
 assert abs(w@Y-r-L)<1.e-12 and (Y-r).max()<0
 # P=P0+C/N^2, with constant C free
 nz=-al*m.L/m.R
 P0=-(I@(N2*(4*Y-r)*nz))/N2
 sdd=.5*(kin1-kin2-rl+rp)
 p0=.5*(-3*(Hd+K)+2*A+N2*V-P0)
 Cmean=2*(w@(p0-oldp))/(w@(1/N2))
 # Alternative: match time derivative of total power at rest. This assumes
 # extension of the linear averages defining g and ell to general profiles.
 target=r*m.W/(w@m.W)+2*L*m.W**2/(w@(m.W**2))
 D0=4*Y-r+2*P0-target
 c0=w@(D0*p0);c1=w@((2*p0-.5*D0)/N2);c2=-w@(1/N2**2)
 roots=np.roots([c2,c1,c0]);print(tag,'mean and roots',Cmean,roots)
 candidates={'mean':Cmean}
 for j,x in enumerate(roots):
  if abs(x.imag)<1.e-14:candidates['work'+str(j)]=x.real
 for choice,C in candidates.items():
  PP=P0+C/N2; pdd=p0-.5*C/N2
  Rt=3*Hd+pdd-A;Rx=2*K+Hd+pdd-A
  Rl=rl-pdd+sdd;Rp=rp-pdd-sdd
  half=.5*(Rt+3*Rx+Rl+Rp)
  er=np.array([Rt-half+rho+Y,Rx-half+rho+Y-r/3,
     Rl-half+rho-kin1-PP,Rp-half+rho-kin2-PP])
  rad=dell(PP)+al*(4*Y-r+2*PP)
  mom=-2*dell(pdd)+dell(sdd)-4*al*pdd+2*(al+d)*sdd
  # Use differentiated no-flux momentum to reconstruct fdd; compare with
  # sigma Euler-Lagrange equation in a separate polynomial weak basis.
  fdd=mom/(B*df)
  # Gauge for the diagnostic: centre the representative of pdd along 1/N2.
  # q is arbitrary here, not the chosen mean-matching pressure constant.
  psi=pdd-(w@(pdd/N2))/(w@(1/N2**2))/N2
  Kp=24*psi**2; Ks=12*sdd**2; Kf=6*B*fdd**2; Z0=Kp+Ks+Kf
  def distance(M,Y):
   M=M/np.sqrt(w@(M*M))
   Mw=M*np.sqrt(w[:,None])
   pars=np.linalg.lstsq(Mw,Y*np.sqrt(w),rcond=None)[0]
   return rms(Y-M@pars),np.linalg.cond(Mw)
  M=np.c_[np.ones(n),psi/N2,1/N2**2]
  R,cond=distance(M,Z0)
  # Exchange with I=lambda_r Y_r pdot, adding two relaxed directions.
  Rrate,_=distance(np.c_[M,psi,1/N2],Z0)
  # Exchange with I=lambda_L Y_L pdot; include both, allowing unphysical
  # independence of q*lambda and lambda. Results are conservative lower bounds.
  Rboth,_=distance(np.c_[M,psi,1/N2,(Y-r)*psi,(Y-r)/N2],Z0)
  # A gradient/velocity energy transfer ansatz. The instantaneous shape to
  # cancel is fixed by the external identity, NOT an independently fitted result.
  Rs,_=distance(np.c_[M,Ks],Z0);Rf,_=distance(np.c_[M,Kf],Z0)
  Rsf,_=distance(np.c_[M,Ks,Kf],Z0)
  Z=24*pdd**2+Ks+Kf
  Iprime=-3*(8*pdd**2+4*sdd**2+2*B*fdd**2)
  # Widehat C_r=0, choose H triple prime from the homogeneous part
  H3=(r-12*K)*Hd/6
  ydd_geo=-12*K*Hd-6*H3-Z
  ydd_source=-r*Hd+Iprime
  cancelled=rms(ydd_geo-ydd_source)
  Icentral=Iprime-w@Iprime
  H3central=((r-12*K)*Hd-w@Z)/6
  ydd_c=-12*K*Hd-6*H3central-Z
  diff_c=rms(ydd_c+r*Hd-Icentral)
  # Bounds for work-preserving quadratic if extending reduced means
  cv=-c1/(2*c2); maxwork=c0+c1*cv+c2*cv**2
  tests.append(dict(run=tag,choice=choice,centred_Z_rms=rms(Z0),condition=cond,
       obstruction=R,relative=R/rms(Z0),rate_r=Rrate,rate_rL=Rboth,
       shear=Rs,sigma=Rf,shear_sigma=Rsf,deriv_exchange_rms=rms(Iprime),
       cancelled=cancelled,H3=H3,central_rms=rms(Icentral),central_mean=w@Icentral,central_error=diff_c,H3central=H3central,work_c0=c0,work_c1=c1,work_c2=c2,Cv=cv,maxwork=maxwork))
  print('test',tests[-1])
  Ltest=128
  T=m.R[:,None]*P[:,:Ltest]
  _,R=np.linalg.qr(np.sqrt(w)[:,None]*T)
  ph=T@np.linalg.inv(R)
  force,Am,S,zero,errc=test(m,q,Ltest)
  weak_res=norm((ph.T*w)@(B*fdd)-force)
  oldres=norm(Am@acc-force)
  mwork=w@((4*Y-r+2*PP-target)*pdd)
  DD=w@(2*pdd/N2)
  rP0=-(I@(N2*3*r*nz))/N2
  if abs(DD)>1.e-14:
   Cr=w@((r*m.W/(w@m.W)-3*r-2*rP0)*pdd)/DD
   Pr=rP0+Cr/N2;PL=PP-Pr
   err_r=w@((3*r+2*Pr-r*m.W/(w@m.W))*pdd)
   err_L=w@((4*(Y-r)+2*PL-2*L*m.W**2/(w@(m.W**2)))*pdd)
   beta=max(np.max(abs(Pr/r)),np.max(abs(PL/(Y-r))))
  else:
   err_r=err_L=beta=Cr=float('nan')
  rec=dict(tag=tag,choice=choice,constant=C,C_r=Cr,ddotHscale=Hd,Einstein_absmax=abs(er).max(),
     radial_rms=rms(rad),weak_abs=weak_res,weak_rel=weak_res/norm(force),
     old_rel=oldres/norm(force),reference_err=zero,virtual_check=errc,
     pressure_res_dd=abs(mwork),err_r=abs(err_r),err_L=abs(err_L),
     relative_beta_peak=beta,dotp_dd=DD,p_acc_norm=rms(pdd),s_acc_norm=rms(sdd),
     relative_p=rms(pdd-oldp)/rms(oldp),relative_s=rms(sdd-olds)/rms(olds),f_acc_norm=rms(fdd))
  print(choice,*(f'{k}={v:.5g}'for k,v in rec.items() if k not in ['tag','choice']))
  results.append(rec)
with (out/'rest.csv').open('w') as fp:
 wr=csv.DictWriter(fp,fieldnames=list(results[0]));wr.writeheader();wr.writerows(results)


with (out/'second.csv').open('w') as fp:
 wr=csv.DictWriter(fp,fieldnames=list(tests[0]));wr.writeheader();wr.writerows(tests)
