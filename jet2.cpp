// jet.cpp ile ayni denklemler; NV sifir-kareli degisken, ayni anda 8 ayri problem (AVX512 seritleri), zaman carpani (1+tau) jet.
#include <cmath>
#include <vector>
#include <cstring>
#include <cstdlib>
typedef double D;typedef double V __attribute__((vector_size(64)));
#define AI __attribute__((always_inline)) inline
static const V V0={0,0,0,0,0,0,0,0};
template<int n>struct Mul{static AI void go(const V*ar,const V*ai,const V*br,const V*bi,V*cr,V*ci){const int h=1<<(n-1);Mul<n-1>::go(ar,ai,br,bi,cr,ci);Mul<n-1>::go(ar,ai,br+h,bi+h,cr+h,ci+h);Mul<n-1>::go(ar+h,ai+h,br,bi,cr+h,ci+h);}};
template<>struct Mul<0>{static AI void go(const V*ar,const V*ai,const V*br,const V*bi,V*cr,V*ci){*cr+=*ar**br-*ai**bi;*ci+=*ar**bi+*ai**br;}};
template<int NV>struct S{
static const int C=1<<NV;
struct J{V r[C],i[C];};
static AI J Z(){J a;for(int k=0;k<C;k++)a.r[k]=a.i[k]=V0;return a;}
static __attribute__((noinline)) void mulp(const J&a,const J&b,J&c){for(int k=0;k<C;k++)c.r[k]=c.i[k]=V0;Mul<NV>::go(a.r,a.i,b.r,b.i,c.r,c.i);}
struct X{J j;
 AI X operator+(const X&b)const{X c;for(int k=0;k<C;k++){c.j.r[k]=j.r[k]+b.j.r[k];c.j.i[k]=j.i[k]+b.j.i[k];}return c;}
 AI X operator-(const X&b)const{X c;for(int k=0;k<C;k++){c.j.r[k]=j.r[k]-b.j.r[k];c.j.i[k]=j.i[k]-b.j.i[k];}return c;}
 AI X operator*(D s)const{X c;for(int k=0;k<C;k++){c.j.r[k]=s*j.r[k];c.j.i[k]=s*j.i[k];}return c;}
 AI X operator+(D s)const{X c=*this;c.j.r[0]+=s;return c;}
 AI X operator-(D s)const{return *this+(-s);}
 AI X operator*(const X&b)const{X c;mulp(j,b.j,c.j);return c;}
 friend AI X operator*(D s,const X&a){return a*s;}
 friend AI X operator+(D s,const X&a){return a+s;}
 friend AI X operator-(D s,const X&a){return a*(-1.)+s;}
 friend AI X operator-(const X&a){return a*(-1.);}
};
static AI X zero(){X a;a.j=Z();return a;}
static X poly(const X&a,const V*c){X d=a;d.j.r[0]=V0;d.j.i[0]=V0;X s=zero();s.j.r[0]=c[NV];for(int n=NV-1;n>=0;n--){s=s*d;s.j.r[0]+=c[n];}return s;}
// Taylor katsayilari
static X jexp(const X&a){V c[8];for(int l=0;l<8;l++){D e=std::exp(a.j.r[0][l]);for(int n=0;n<=NV;n++){c[n][l]=e;e/=n+1;}}return poly(a,c);}
static void sc(const X&a,X&s,X&c){V p[8],q[8];for(int l=0;l<8;l++){D S0=std::sin(a.j.r[0][l]),C0=std::cos(a.j.r[0][l]),f=1;D t[4]={S0,C0,-S0,-C0};for(int n=0;n<=NV;n++){p[n][l]=t[n%4]*f;q[n][l]=t[(n+1)%4]*f;f/=n+1;}}s=poly(a,p);c=poly(a,q);}
static X inv(const X&a){V c[8];V x=1./a.j.r[0];c[0]=x;for(int n=1;n<=NV;n++)c[n]=-c[n-1]*x;return poly(a,c);}
static X jsqrt(const X&a){V c[8];V x=1./a.j.r[0];for(int l=0;l<8;l++)c[0][l]=std::sqrt(a.j.r[0][l]);for(int n=1;n<=NV;n++)c[n]=c[n-1]*x*((1.5-n)/n);return poly(a,c);}
static X jasin(const X&a){V c[8];for(int l=0;l<8;l++){D x=a.j.r[0][l],u=1/(1-x*x),g[8];g[0]=std::sqrt(u);for(int n=0;n<NV;n++)g[n+1]=(x*(2*n+1)*g[n]+(n?n*g[n-1]:0.))*u/(n+1);c[0][l]=std::asin(x);for(int n=1;n<=NV;n++)c[n][l]=g[n-1]/n;}return poly(a,c);}
static AI void axpy(X&y,const X&x,D s){for(int k=0;k<C;k++){y.j.r[k]+=s*x.j.r[k];y.j.i[k]+=s*x.j.i[k];}}
struct Mo{int n,k;const D*data,*h,*q0,*d0,*g,*l;D u0,r,L,kap,ep;};
static void rhs(const Mo&m,const X*y,X*f,X*G){
 int k=m.k,n=m.n;const D sq=std::sqrt(63.),cap=m.ep/(.5*(1.+64./sq*std::asin(sq/8)));
 static thread_local X q[64],du[64],ga[64],a[64],di[64],tb[8];
 for(int i=0;i<k*k;i++)G[i]=zero();for(int i=0;i<k;i++){du[i]=zero();ga[i]=zero();}
 const X b=y[0],hh=y[k+1];const X*v=y+k+2;for(int i=0;i<k;i++)q[i]=y[1+i]+m.q0[i];
 const D*data=m.data,*h=m.h;const D*hb[8];int nb=0;
 for(int jn=0;jn<n;jn++,data+=10,h+=10*k){
  D w=data[0],W=data[1],A=data[2],Dd=data[3],K=data[4],L=data[5],Lc=data[6],R=data[7],th=data[8],F0=data[9];
  X z[10];for(int l=0;l<10;l++){z[l]=zero();for(int i=0;i<k;i++)if(h[l*k+i]!=0)axpy(z[l],q[i],h[l*k+i]);}
  X xv=zero();for(int i=0;i<k;i++)if(h[8*k+i]!=0)axpy(xv,v[i],h[8*k+i]);
  X aa=z[1]+A,ap=z[2]+A*(Dd-A),bb=z[4],cc=z[6]+Dd,ff=z[8]*(1/L)+th,xf=1.+z[9]-z[8]*(Lc/(L*L));
  X r,s;sc(ff,r,s);X rr=r*r,l2=1.+63.*rr,l=jsqrt(l2),il=inv(l),il2=il*il,ir=inv(r);
  X wf=1.-cap*.5*(s*l+(64./sq)*jasin((sq/8)*s));X af=cap*(r*inv(wf)),df=s*il*ir,kf=64.*(il2*il2),apf=af*(df-af),af2=af*af,adf=af*df;
  X F=kf-2.*adf+3.*af2,Vv=-4.*adf-6.*af2;
  X Fp=(-4.*64*63)*(r*s*il2*il2*il2*il)+2.*af*kf+2.*af2*df+6.*af*apf,Vp=4.*af*kf+4.*af2*df-12.*af*apf;
  X T=F*l2*(1/(L*L)),dT=(Fp+126.*F*r*s*il2*il)*(l2*l)*(1/(L*L*L)),Bq=F*rr*(1/(R*R)),dB=(Fp+2.*F*df)*l*rr*(1/(L*R*R));
  X eu=jexp(-2.*z[3]),ev=jexp(-2.*z[5]),e2=jexp(2.*z[0]);
  X Cp=2.*Dd*z[6]+z[6]*z[6]+z[7]-K;X dcb=cc-bb;X Y=-Cp+bb*cc-4.*(ap+dcb*aa)-10.*aa*aa;X xf2=xf*xf,eT=eu*T;
  X E=.5*eT*xf2+.5*ev*Bq+Vv-eu*Y;
  X d[10]={2.*E,eu*(4.*dcb+20.*aa),4.*eu,eu*(2.*Y-T*xf2),-(eu*(cc+4.*aa)),-(ev*Bq),eu*(2.*cc-bb+4.*aa),eu,.5*eu*dT*xf2+.5*ev*dB+Vp*l*(1/L)-eT*xf*(Lc/(L*L)),eT*xf};
  X wt=(w*W*W)*e2;for(int c=0;c<10;c++){X x=wt*d[c];for(int i=0;i<k;i++)if(h[c*k+i]!=0)axpy(du[i],x,h[c*k+i]);}
  X x=(.5*w)*(dT*xv*xv);const D*h8=h+8*k;for(int i=0;i<k;i++)if(h8[i]!=0)axpy(ga[i],x,h8[i]);
  tb[nb]=w*(T-F0);hb[nb++]=h8;
  if(nb==8||jn==n-1){for(int e=nb;e<8;e++){tb[e]=zero();hb[e]=h8;}nb=0;
   for(int i=0;i<k;i++)for(int c=0;c<=i;c++){D s_[8];bool nz=false;for(int e=0;e<8;e++){s_[e]=hb[e][i]*hb[e][c];nz|=s_[e]!=0;}if(!nz)continue;X&g=G[i*k+c];
    for(int u=0;u<C;u++){V R0=g.j.r[u],I0=g.j.i[u];for(int e=0;e<8;e++){R0+=s_[e]*tb[e].j.r[u];I0+=s_[e]*tb[e].j.i[u];}g.j.r[u]=R0;g.j.i[u]=I0;}}}
 }
 for(int i=0;i<k;i++)G[i*k+i]=G[i*k+i]+1.;
 X gd=zero(),ld=zero();for(int i=0;i<k;i++){axpy(gd,y[1+i],m.g[i]);axpy(ld,y[1+i],m.l[i]);}
 X Jv=zero();for(int i=0;i<k;i++){X t=v[i]*G[i*k+i];for(int c=0;c<i;c++)t=t+2.*(v[c]*G[i*k+c]);Jv=Jv+v[i]*t;}
 X r=m.r*jexp(gd-b),LL=m.L*jexp(ld),p=m.kap*jexp(-2.*b);
 for(int i=0;i<k;i++)a[i]=du[i]-m.d0[i]+ga[i]+r*m.g[i]+LL*m.l[i];
 for(int j=0;j<k;j++){X s=G[j*k+j];for(int t=0;t<j;t++)s=s-G[j*k+t]*G[j*k+t];s=jsqrt(s);di[j]=inv(s);
  for(int i=j+1;i<k;i++){X e=G[i*k+j];for(int t=0;t<j;t++)e=e-G[i*k+t]*G[j*k+t];G[i*k+j]=e*di[j];}}
 for(int i=0;i<k;i++){X s=a[i];for(int t=0;t<i;t++)s=s-G[i*k+t]*a[t];a[i]=s*di[i];}
 for(int i=k-1;i>=0;i--){X s=a[i];for(int t=i+1;t<k;t++)s=s-G[t*k+i]*a[t];a[i]=s*di[i];}
 for(int i=0;i<=k;i++)f[i]=y[k+1+i];
 f[k+1]=p-.5*Jv-(1./6)*r;for(int i=0;i<k;i++)f[k+2+i]=-3.*(hh*v[i])-a[i];
}
static void akis(const Mo&m,const D*A,const D*B,X*y,const X&tau,D T,int Ns){
 int Nn=2*m.k+2;X*M=(X*)aligned_alloc(64,sizeof(X)*(13*Nn+m.k*m.k));X*ks=M,*yt=M+12*Nn,*G=yt+Nn;D dt=T/Ns;bool tz=true;for(int u=0;u<C;u++)for(int l=0;l<8;l++)tz&=tau.j.r[u][l]==0&&tau.j.i[u][l]==0;X fc=tau+1.;
 for(int s=0;s<Ns;s++){for(int a=0;a<12;a++){for(int i=0;i<Nn;i++){X e=y[i];for(int b=0;b<a;b++)if(A[a*12+b]!=0)axpy(e,ks[b*Nn+i],dt*A[a*12+b]);yt[i]=e;}rhs(m,yt,ks+a*Nn,G);if(!tz)for(int i=0;i<Nn;i++)ks[a*Nn+i]=ks[a*Nn+i]*fc;}
  for(int i=0;i<Nn;i++)for(int a=0;a<12;a++)axpy(y[i],ks[a*Nn+i],dt*B[a]);}free(M);}
static void dis(int n,int k,const D*data,const D*h,const D*q0,const D*d0,const D*g,const D*l,const D*par,const D*A,const D*B,D*yy,const D*ta,D T,int Ns){
 Mo m{n,k,data,h,q0,d0,g,l,par[0],par[1],par[2],par[3],par[4]};int Nn=2*k+2;X*y=(X*)aligned_alloc(64,sizeof(X)*(Nn+1));std::memcpy((void*)y,yy,sizeof(X)*Nn);std::memcpy((void*)(y+Nn),ta,sizeof(X));akis(m,A,B,y,y[Nn],T,Ns);std::memcpy(yy,(void*)y,sizeof(X)*Nn);free(y);}
};
#define IH(N) extern "C" void akis##N(int n,int k,const D*data,const D*h,const D*q0,const D*d0,const D*g,const D*l,const D*par,const D*A,const D*B,D*yy,const D*ta,D T,int Ns){S<N>::dis(n,k,data,h,q0,d0,g,l,par,A,B,yy,ta,T,Ns);}
IH(1) IH(2) IH(3) IH(4) IH(5)

// dogrudan yorunge: 8 baslangic, NV=0, duz kesit f0.(y-y0)=0
extern "C" int uzun(int n,int k,const D*data,const D*h,const D*q0,const D*d0,const D*g,const D*l,const D*par,const D*A,const D*B,D*yy,const D*y0,const D*f0,D T,int Ns,int Nr,D*out){
 typedef S<0> Z0;typedef Z0::X X;Z0::Mo m{n,k,data,h,q0,d0,g,l,par[0],par[1],par[2],par[3],par[4]};int Nn=2*k+2;
 X*M=(X*)aligned_alloc(64,sizeof(X)*(15*Nn+k*k));X*ks=M,*yt=M+12*Nn,*y=yt+Nn,*f=y+Nn,*G=f+Nn;for(int i=0;i<Nn;i++){y[i]=Z0::zero();for(int e=0;e<8;e++)y[i].j.r[0][e]=yy[i*8+e];}
 auto adim=[&](V dt){for(int a=0;a<12;a++){for(int i=0;i<Nn;i++){V e=y[i].j.r[0];for(int b=0;b<a;b++)if(A[a*12+b]!=0)e+=dt*A[a*12+b]*ks[b*Nn+i].j.r[0];yt[i].j.r[0]=e;yt[i].j.i[0]=V0;}Z0::rhs(m,yt,ks+a*Nn,G);}
  for(int i=0;i<Nn;i++)for(int a=0;a<12;a++)y[i].j.r[0]+=dt*B[a]*ks[a*Nn+i].j.r[0];};
 V dT=V0;const D hs=T/Ns;
 for(int r=0;r<Nr;r++){for(int s=0;s<Ns;s++)adim(V0+hs);
  for(int it=0;it<3;it++){Z0::rhs(m,y,f,G);V a=V0,c=V0;for(int i=0;i<Nn;i++){a+=f0[i]*(y[i].j.r[0]-y0[i]);c+=f0[i]*f[i].j.r[0];}V dt=-a/c;bool ok=true;for(int e=0;e<8;e++)ok&=std::fabs(dt[e])<1e-10;if(ok)break;adim(dt);}
  for(int i=0;i<Nn;i++)for(int e=0;e<8;e++)out[((size_t)r*Nn+i)*8+e]=y[i].j.r[0][e];}
 for(int i=0;i<Nn;i++)for(int e=0;e<8;e++)yy[i*8+e]=y[i].j.r[0][e];free(M);return 0;}
