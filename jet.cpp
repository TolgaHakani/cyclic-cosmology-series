// 32 kipli kisitli akisin turev tasimasi: uc sifir-kareli degisken (e1,e2,e3), karmasik katsayi. Denklemler flow3.cpp ile ayni.
#include <complex>
#include <cmath>
#include <vector>
#include <cstring>
typedef double D;
struct J{D r[8],i[8];};
static inline J Z(){J a;std::memset(&a,0,sizeof a);return a;}
static inline J cst(D x){J a=Z();a.r[0]=x;return a;}
static inline J operator+(const J&a,const J&b){J c;for(int k=0;k<8;k++){c.r[k]=a.r[k]+b.r[k];c.i[k]=a.i[k]+b.i[k];}return c;}
static inline J operator-(const J&a,const J&b){J c;for(int k=0;k<8;k++){c.r[k]=a.r[k]-b.r[k];c.i[k]=a.i[k]-b.i[k];}return c;}
static inline J operator*(D s,const J&a){J c;for(int k=0;k<8;k++){c.r[k]=s*a.r[k];c.i[k]=s*a.i[k];}return c;}
static inline J operator*(const J&a,D s){return s*a;}
static inline J operator+(const J&a,D s){J c=a;c.r[0]+=s;return c;}
static inline J operator+(D s,const J&a){return a+s;}
static inline J operator-(const J&a,D s){return a+(-s);}
static inline J operator-(D s,const J&a){return (-1.*a)+s;}
static inline J operator-(const J&a){return -1.*a;}
static const int P[27][3]={{0,0,0},{1,0,1},{1,1,0},{2,0,2},{2,2,0},{3,0,3},{3,3,0},{3,1,2},{3,2,1},{4,0,4},{4,4,0},{5,0,5},{5,5,0},{5,1,4},{5,4,1},{6,0,6},{6,6,0},{6,2,4},{6,4,2},{7,0,7},{7,7,0},{7,1,6},{7,6,1},{7,2,5},{7,5,2},{7,4,3},{7,3,4}};
static inline J operator*(const J&a,const J&b){J c;
#define M(x,y) (a.r[x]*b.r[y]-a.i[x]*b.i[y])
#define N(x,y) (a.r[x]*b.i[y]+a.i[x]*b.r[y])
#define L2(k,F) F(0,k)+F(k,0)
 c.r[0]=M(0,0);c.i[0]=N(0,0);c.r[1]=L2(1,M);c.i[1]=L2(1,N);c.r[2]=L2(2,M);c.i[2]=L2(2,N);c.r[4]=L2(4,M);c.i[4]=L2(4,N);
 c.r[3]=L2(3,M)+M(1,2)+M(2,1);c.i[3]=L2(3,N)+N(1,2)+N(2,1);c.r[5]=L2(5,M)+M(1,4)+M(4,1);c.i[5]=L2(5,N)+N(1,4)+N(4,1);c.r[6]=L2(6,M)+M(2,4)+M(4,2);c.i[6]=L2(6,N)+N(2,4)+N(4,2);
 c.r[7]=L2(7,M)+M(1,6)+M(6,1)+M(2,5)+M(5,2)+M(4,3)+M(3,4);c.i[7]=L2(7,N)+N(1,6)+N(6,1)+N(2,5)+N(5,2)+N(4,3)+N(3,4);
 return c;}
static inline J fn(const J&a,D f0,D f1,D f2,D f3){J d=a;d.r[0]=0;d.i[0]=0;J d2=d*d,d3=d2*d;return f1*d+(f2/2)*d2+(f3/6)*d3+f0;}
static inline J jexp(const J&a){D e=std::exp(a.r[0]);return fn(a,e,e,e,e);}
static inline void sc(const J&a,J&s,J&c){D S=std::sin(a.r[0]),C=std::cos(a.r[0]);s=fn(a,S,C,-S,-C);c=fn(a,C,-S,-C,S);}
static inline J inv(const J&a){D x=1/a.r[0];return fn(a,x,-x*x,2*x*x*x,-6*x*x*x*x);}
static inline J jsqrt(const J&a){D s=std::sqrt(a.r[0]),x=1/a.r[0];return fn(a,s,.5*s*x,-.25*s*x*x,.375*s*x*x*x);}
static inline J jasin(const J&a){D x=a.r[0],u=1/(1-x*x),q=std::sqrt(u);return fn(a,std::asin(x),q,x*q*u,q*u*(1+3*x*x*u));}
struct Mo{int n,k;const D*data,*h,*q0,*d0,*g,*l;D u0,r,L,kap,ep;};
static void axpy(J&y,const J&x,D s){for(int k=0;k<8;k++){y.r[k]+=s*x.r[k];y.i[k]+=s*x.i[k];}}
static void rhs(const Mo&m,const J*y,J*f){
 int k=m.k,n=m.n;const D sq=std::sqrt(63.),cap=m.ep/(.5*(1.+64./sq*std::asin(sq/8)));
 std::vector<J> q(k),du(k,Z()),ga(k,Z()),G(k*k,Z()),a(k);const J b=y[0],hh=y[k+1];const J*v=y+k+2;
 for(int i=0;i<k;i++)q[i]=y[1+i]+m.q0[i];
 const D*data=m.data,*h=m.h;
 for(int jn=0;jn<n;jn++,data+=10,h+=10*k){
  D w=data[0],W=data[1],A=data[2],Dd=data[3],K=data[4],L=data[5],Lc=data[6],R=data[7],th=data[8],F0=data[9];
  J z[10];for(int l=0;l<10;l++){z[l]=Z();for(int i=0;i<k;i++)axpy(z[l],q[i],h[l*k+i]);}
  J xv=Z();for(int i=0;i<k;i++)axpy(xv,v[i],h[8*k+i]);
  J aa=z[1]+A,ap=z[2]+A*(Dd-A),bb=z[4],cc=z[6]+Dd,ff=z[8]*(1/L)+th,xf=1+z[9]-z[8]*(Lc/(L*L));
  J r,s;sc(ff,r,s);J rr=r*r,l2=1+63.*rr,l=jsqrt(l2),il=inv(l),il2=il*il,ir=inv(r);
  J wf=1-cap*.5*(s*l+(64./sq)*jasin((sq/8)*s));J af=cap*(r*inv(wf)),df=s*il*ir,kf=64.*(il2*il2),apf=af*(df-af),af2=af*af,adf=af*df;
  J F=kf-2.*adf+3.*af2,V=-4.*adf-6.*af2;
  J Fp=(-4.*64*63)*(r*s*il2*il2*il2*il)+2.*af*kf+2.*af2*df+6.*af*apf,Vp=4.*af*kf+4.*af2*df-12.*af*apf;
  J T=F*l2*(1/(L*L)),dT=(Fp+126.*F*r*s*il2*il)*(l2*l)*(1/(L*L*L)),Bq=F*rr*(1/(R*R)),dB=(Fp+2.*F*df)*l*rr*(1/(L*R*R));
  J eu=jexp(-2.*z[3]),ev=jexp(-2.*z[5]),e2=jexp(2.*z[0]);
  J Cp=2.*Dd*z[6]+z[6]*z[6]+z[7]-K;J dcb=cc-bb;J Y=-Cp+bb*cc-4.*(ap+dcb*aa)-10.*aa*aa;J xf2=xf*xf,eT=eu*T;
  J E=.5*eT*xf2+.5*ev*Bq+V-eu*Y;
  J d[10]={2.*E,eu*(4.*dcb+20.*aa),4.*eu,eu*(2.*Y-T*xf2),-(eu*(cc+4.*aa)),-(ev*Bq),eu*(2.*cc-bb+4.*aa),eu,.5*eu*dT*xf2+.5*ev*dB+Vp*l*(1/L)-eT*xf*(Lc/(L*L)),eT*xf};
  J wt=(w*W*W)*e2;for(int c=0;c<10;c++){J x=wt*d[c];for(int i=0;i<k;i++)axpy(du[i],x,h[c*k+i]);}
  J x=(.5*w)*(dT*xv*xv);J t=w*(T-F0);const D*h8=h+8*k;
  for(int i=0;i<k;i++){axpy(ga[i],x,h8[i]);J ti=t*h8[i];for(int c=0;c<=i;c++)axpy(G[i*k+c],ti,h8[c]);}
 }
 for(int i=0;i<k;i++)G[i*k+i]=G[i*k+i]+1.;
 J gd=Z(),ld=Z();for(int i=0;i<k;i++){axpy(gd,y[1+i],m.g[i]);axpy(ld,y[1+i],m.l[i]);}
 J Jv=Z();for(int i=0;i<k;i++){Jv=Jv+v[i]*v[i]*G[i*k+i];for(int c=0;c<i;c++)Jv=Jv+2.*(v[i]*v[c]*G[i*k+c]);}
 J r=m.r*jexp(gd-b),LL=m.L*jexp(ld),p=m.kap*jexp(-2.*b);
 for(int i=0;i<k;i++)a[i]=du[i]-m.d0[i]+ga[i]+r*m.g[i]+LL*m.l[i];
 std::vector<J> di(k);
 for(int j=0;j<k;j++){J s=G[j*k+j];for(int t=0;t<j;t++)s=s-G[j*k+t]*G[j*k+t];s=jsqrt(s);di[j]=inv(s);
  for(int i=j+1;i<k;i++){J e=G[i*k+j];for(int t=0;t<j;t++)e=e-G[i*k+t]*G[j*k+t];G[i*k+j]=e*di[j];}}
 for(int i=0;i<k;i++){J s=a[i];for(int t=0;t<i;t++)s=s-G[i*k+t]*a[t];a[i]=s*di[i];}
 for(int i=k-1;i>=0;i--){J s=a[i];for(int t=i+1;t<k;t++)s=s-G[t*k+i]*a[t];a[i]=s*di[i];}
 for(int i=0;i<=k;i++)f[i]=y[k+1+i];
 f[k+1]=p-.5*Jv-(1./6)*r;for(int i=0;i<k;i++)f[k+2+i]=-3.*hh*v[i]-a[i];
}
extern "C" void jrhs(int n,int k,const D*data,const D*h,const D*q0,const D*d0,const D*g,const D*l,const D*par,D*y,D*out){
 Mo m{n,k,data,h,q0,d0,g,l,par[0],par[1],par[2],par[3],par[4]};rhs(m,(J*)y,(J*)out);}
extern "C" void jakis(int n,int k,const D*data,const D*h,const D*q0,const D*d0,const D*g,const D*l,const D*par,const D*A,const D*B,D*yy,D T,int Ns){
 Mo m{n,k,data,h,q0,d0,g,l,par[0],par[1],par[2],par[3],par[4]};int Nn=2*k+2;J*y=(J*)yy;std::vector<J>ks(12*Nn),yt(Nn);D dt=T/Ns;
 for(int s=0;s<Ns;s++){for(int a=0;a<12;a++){for(int i=0;i<Nn;i++){J e=y[i];for(int b=0;b<a;b++)if(A[a*12+b]!=0)axpy(e,ks[b*Nn+i],dt*A[a*12+b]);yt[i]=e;}rhs(m,&yt[0],&ks[a*Nn]);}
  for(int i=0;i<Nn;i++)for(int a=0;a<12;a++)axpy(y[i],ks[a*Nn+i],dt*B[a]);}}
