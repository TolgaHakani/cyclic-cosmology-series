// flow3.cpp denklemleri, 8 yorunge ayni anda (AVX512), kesit f0.(y-y0)=0
#include <cmath>
#include <immintrin.h>
#include <cstring>
#include <cstdlib>
typedef double D;typedef __m512d V;
extern "C"{V _ZGVeN8v_sin(V);V _ZGVeN8v_cos(V);V _ZGVeN8v_exp(V);V _ZGVeN8v_asin(V);}
#define SQ(x) _mm512_sqrt_pd(x)
#define ST(x) _mm512_set1_pd(x)
struct Mo{int n,k;const D*data;const D*q0,*d0,*g,*l;D u0,r,L,kap,ep;int*cnt;int*ix;D*hv;};
static void rhs(const Mo&m,const V*y,V*f){
 const int k=m.k,n=m.n;const D sq=std::sqrt(63.),cap=m.ep/(.5*(1.+64./sq*std::asin(sq/8)));
 V q[64],du[64],G[64*64],a[64],z[10];const V b=y[0],hh=y[k+1];const V*v=y+k+2;
 for(int i=0;i<k*k;i++)G[i]=ST(0);for(int i=0;i<k;i++){du[i]=ST(0);q[i]=y[1+i]+m.q0[i];}
 for(int j=0;j<n;j++){const D*d=m.data+10*j;D w=d[0],W=d[1],A=d[2],Dd=d[3],K=d[4],L=d[5],Lc=d[6],R=d[7],th=d[8],F0=d[9];
  const int*cn=m.cnt+10*j;const int*ix=m.ix+10*k*j;const D*hv=m.hv+10*k*j;
  for(int l=0;l<10;l++){V s=ST(0);const int*I=ix+l*k;const D*H=hv+l*k;for(int e=0;e<cn[l];e++)s+=q[I[e]]*H[e];z[l]=s;}
  V xv=ST(0);const int n8=cn[8];const int*I8=ix+8*k;const D*H8=hv+8*k;for(int e=0;e<n8;e++)xv+=v[I8[e]]*H8[e];
  V ff=th+z[8]*(1/L),r=_ZGVeN8v_sin(ff),s=_ZGVeN8v_cos(ff),aa=A+z[1],ap=A*(Dd-A)+z[2],bb=z[4],cc=Dd+z[6],xf=1.+z[9]-z[8]*(Lc/(L*L));
  V r2=r*r,l2=1.+63.*r2,l=SQ(l2),wf=1.-cap*.5*(s*l+(64./sq)*_ZGVeN8v_asin((sq/8)*s)),af=cap*r/wf,df=s/(l*r),i2=1./l2,kf=64.*i2*i2,apf=af*(df-af);
  V F=kf-2.*af*df+3.*af*af,Vv=-4.*af*df-6.*af*af,Fp=(-4.*64*63)*r*s*i2*i2*i2/l+2.*af*kf+2.*af*af*df+6.*af*apf,Vp=4.*af*kf+4.*af*af*df-12.*af*apf;
  V T=F*l2*(1/(L*L)),dT=(Fp+126.*F*r*s*i2/l*1.)*(l2*l)*(1/(L*L*L));
  dT=(Fp+126.*F*r*s/(l2*l))*(l2*l)*(1/(L*L*L));
  V B=F*r2*(1/(R*R)),dB=(Fp+2.*F*df)*l*r2*(1/(L*R*R));
  V eu=_ZGVeN8v_exp(-2.*z[3]),ev=_ZGVeN8v_exp(-2.*z[5]),e2=_ZGVeN8v_exp(2.*z[0]);
  V Cp=2.*Dd*z[6]+z[6]*z[6]+z[7]-K,dc=cc-bb,Y=-Cp+bb*cc-4.*(ap+dc*aa)-10.*aa*aa,eT=eu*T,E=.5*eT*xf*xf+.5*ev*B+Vv-eu*Y,mm=(w*W*W)*e2;
  V dd[10]={2.*E,eu*(4.*dc+20.*aa),4.*eu,eu*(2.*Y-T*xf*xf),-eu*(cc+4.*aa),-ev*B,eu*(2.*cc-bb+4.*aa),eu,.5*eu*dT*xf*xf+.5*ev*dB+Vp*l*(1/L)-eT*xf*(Lc/(L*L)),eT*xf};
  for(int c=0;c<10;c++){V x=mm*dd[c];const int*I=ix+c*k;const D*H=hv+c*k;if(c==8)x+=.5*w*dT*xv*xv;for(int e=0;e<cn[c];e++)du[I[e]]+=x*H[e];}
  V t=w*(T-F0);for(int e=0;e<n8;e++){V x=t*H8[e];V*g=G+I8[e]*k;for(int c=0;c<=e;c++)g[I8[c]]+=x*H8[c];}}
 for(int i=0;i<k;i++)G[i*k+i]+=1.;
 V gd=ST(0),ld=ST(0),J=ST(0);for(int i=0;i<k;i++){gd+=m.g[i]*y[1+i];ld+=m.l[i]*y[1+i];V t=ST(0);for(int c=0;c<i;c++)t+=G[i*k+c]*v[c];J+=v[i]*(2.*t+G[i*k+i]*v[i]);}
 V r=m.r*_ZGVeN8v_exp(gd-b),LL=m.L*_ZGVeN8v_exp(ld),p=m.kap*_ZGVeN8v_exp(-2.*b);
 for(int i=0;i<k;i++)a[i]=du[i]-m.d0[i]+r*m.g[i]+LL*m.l[i];
 V di[64];for(int j=0;j<k;j++){V s=G[j*k+j];for(int t=0;t<j;t++)s-=G[j*k+t]*G[j*k+t];di[j]=1./SQ(s);for(int i=j+1;i<k;i++){V e=G[i*k+j];for(int t=0;t<j;t++)e-=G[i*k+t]*G[j*k+t];G[i*k+j]=e*di[j];}}
 for(int i=0;i<k;i++){V s=a[i];for(int t=0;t<i;t++)s-=G[i*k+t]*a[t];a[i]=s*di[i];}
 for(int i=k-1;i>=0;i--){V s=a[i];for(int t=i+1;t<k;t++)s-=G[t*k+i]*a[t];a[i]=s*di[i];}
 for(int i=0;i<=k;i++)f[i]=y[k+1+i];f[k+1]=p-.5*J-r*(1./6);for(int i=0;i<k;i++)f[k+2+i]=-3.*hh*v[i]-a[i];}
extern "C" int uzun(int n,int k,const D*data,const D*h,const D*q0,const D*d0,const D*g,const D*l,const D*par,const D*A,const D*B,D*yy,const D*y0,const D*f0,D T,int Ns,int Nr,D*out){
 Mo m{n,k,data,q0,d0,g,l,par[0],par[1],par[2],par[3],par[4]};m.cnt=(int*)calloc(10*n,4);m.ix=(int*)malloc(4*10*n*k);m.hv=(D*)malloc(8*10*n*k);
 for(int j=0;j<n;j++)for(int c=0;c<10;c++)for(int i=0;i<k;i++){D x=h[(j*10+c)*k+i];if(x!=0){int&u=m.cnt[10*j+c];m.ix[(j*10+c)*k+u]=i;m.hv[(j*10+c)*k+u]=x;u++;}}
 int N=2*k+2;V ks[12][130],yt[130],y[130],f[130];for(int i=0;i<N;i++)y[i]=_mm512_loadu_pd(yy+8*i);
 auto adim=[&](V dt){for(int a=0;a<12;a++){V c[12];int id[12],nc=0;for(int e=0;e<a;e++)if(A[a*12+e]!=0){c[nc]=dt*A[a*12+e];id[nc++]=e;}for(int i=0;i<N;i++){V e=y[i];for(int u=0;u<nc;u++)e+=c[u]*ks[id[u]][i];yt[i]=e;}rhs(m,yt,ks[a]);}
  for(int a=0;a<12;a++){V c=dt*B[a];for(int i=0;i<N;i++)y[i]+=c*ks[a][i];}};
 for(int r=0;r<Nr;r++){for(int s=0;s<Ns;s++)adim(ST(T/Ns));
  for(int it=0;it<2;it++){rhs(m,y,f);V a=ST(0),c=ST(0);for(int i=0;i<N;i++){a+=f0[i]*(y[i]-y0[i]);c+=f0[i]*f[i];}adim(-a/c);}
  for(int i=0;i<N;i++)_mm512_storeu_pd(out+((size_t)r*N+i)*8,y[i]);}
 for(int i=0;i<N;i++)_mm512_storeu_pd(yy+8*i,y[i]);free(m.cnt);free(m.ix);free(m.hv);return 0;}
