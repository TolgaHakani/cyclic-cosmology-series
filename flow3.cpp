// Reduced action in the polar-coordinate continuation described in h96_inner.
// Compute U, gradient, G, Christoffel contraction, area ratio and min(df/dchi).
#include <cmath>
#include <algorithm>
static thread_local double EP=.2;
extern "C" void set_ep(double e){EP=e;}

// Ayni formuller; dugumler dizi olarak islenir (SIMD), sonuc eski surumle karsilastirildi.
extern "C" void evaluate(int n,int k,const double* __restrict data,const double* __restrict h,const double* __restrict q,const double* __restrict v,double* __restrict out){
 enum{NM=512};alignas(64) static thread_local double z[10][NM],xv[NM],dd[10][NM],wt[NM],GW[NM],cT[NM],WF[NM],f_[NM],sn[NM],cs[NM],as[NM],e2p[NM],eu_[NM],ev_[NM],T_[NM],dT_[NM],tmp[64*64];
 double *du=out+3,*gamma=du+k,*g=gamma+k;const double sq=std::sqrt(63.),cap=EP/(.5*(1.+64./sq*std::asin(sq/8)));
 for(int j=0;j<n;j++){const double*hj=h+10*k*j;for(int l=0;l<10;l++){double s=0;const double*a=hj+l*k;
#pragma omp simd reduction(+:s)
   for(int i=0;i<k;i++)s+=q[i]*a[i];z[l][j]=s;}
  double s=0;const double*a=hj+8*k;
#pragma omp simd reduction(+:s)
  for(int i=0;i<k;i++)s+=v[i]*a[i];xv[j]=s;}
 for(int j=0;j<n;j++)f_[j]=data[10*j+8]+z[8][j]/data[10*j+5];
#pragma omp simd
 for(int j=0;j<n;j++)sn[j]=std::sin(f_[j]);
#pragma omp simd
 for(int j=0;j<n;j++)cs[j]=std::cos(f_[j]);
#pragma omp simd
 for(int j=0;j<n;j++)as[j]=std::asin(sq*cs[j]/8);
#pragma omp simd
 for(int j=0;j<n;j++)e2p[j]=std::exp(2*z[0][j]);
#pragma omp simd
 for(int j=0;j<n;j++)eu_[j]=std::exp(-2*z[3][j]);
#pragma omp simd
 for(int j=0;j<n;j++)ev_[j]=std::exp(-2*z[5][j]);
 double U=0,area=0,mins=2;
#pragma omp simd reduction(+:U,area) reduction(min:mins)
 for(int j=0;j<n;j++){
 const double*p0=data+10*j;double w=p0[0],W=p0[1],A=p0[2],D=p0[3],K=p0[4],L=p0[5],Lc=p0[6],R=p0[7],F0=p0[9];
 double a=A+z[1][j],ap=A*(D-A)+z[2][j],b=z[4][j],cc=D+z[6][j],xf=1+z[9][j]-z[8][j]*Lc/(L*L);
 double r=sn[j],s=cs[j],l2=1+63*r*r,l=std::sqrt(l2);
 double wf=1-cap*.5*(s*l+64./sq*as[j]),af=cap*r/wf,df=s/(l*r),kf=64/(l2*l2),apf=af*(df-af);
 double F=kf-2*af*df+3*af*af,V=-4*af*df-6*af*af;
 double Fp=-4*64*63*r*s/(l2*l2*l2*l)+2*af*kf+2*af*af*df+6*af*apf,Vp=4*af*kf+4*af*af*df-12*af*apf;
 double T=F*l2/(L*L),dT=(Fp+2*F*63*r*s/(l2*l))*(l2*l)/(L*L*L),B=F*r*r/(R*R),dB=(Fp+2*F*df)*l/L*r*r/(R*R);
 double eu=eu_[j],ev=ev_[j],Cpp=-K+2*D*z[6][j]+z[6][j]*z[6][j]+z[7][j];
 double Y=-Cpp+b*cc-4*(ap+(cc-b)*a)-10*a*a,E=.5*eu*T*xf*xf+.5*ev*B+V-eu*Y,m=w*W*W*e2p[j];
 dd[0][j]=m*2*E;dd[1][j]=m*eu*(4*(cc-b)+20*a);dd[2][j]=m*4*eu;dd[3][j]=m*eu*(2*Y-T*xf*xf);dd[4][j]=-m*eu*(cc+4*a);dd[5][j]=-m*ev*B;
 dd[6][j]=m*eu*(2*cc-b+4*a);dd[7][j]=m*eu;dd[8][j]=m*(.5*eu*dT*xf*xf+.5*ev*dB+Vp*l/L-eu*T*xf*Lc/(L*L));dd[9][j]=m*eu*T*xf;
 U+=m*E;area+=w/(e2p[j]*W*W);mins=mins<xf?mins:xf;GW[j]=w*(T-F0);cT[j]=.5*w*dT*xv[j]*xv[j];}
 for(int j=0;j<n;j++){const double*hj=h+10*k*j;
  for(int m=0;m<10;m++){const double c=dd[m][j],*a=hj+m*k;
#pragma omp simd
   for(int i=0;i<k;i++)du[i]+=c*a[i];}
  const double*a=hj+8*k,c=cT[j],gw=GW[j];
#pragma omp simd
  for(int i=0;i<k;i++)gamma[i]+=c*a[i];
  for(int i=0;i<k;i++){const double e=gw*a[i];double*gi=g+i*k;
#pragma omp simd
   for(int m=0;m<=i;m++)gi[m]+=e*a[m];}}
 out[0]=U;out[1]=area;out[2]=mins;
 for(int i=0;i<k;i++){g[i*k+i]+=1;for(int m=0;m<i;m++)g[m*k+i]=g[i*k+m];}
}

#include <vector>
#include <cstring>
struct M{int n,k;const double*data,*h;double *q0,*d0,*g,*l;double u0,r,L,kap;};
static void rhs(const M&m,const double*y,double*f,double*w,double*Cout){
 int k=m.k;double *q=w,*o=w+k; const double*dq=y+1,*v=y+k+2;double b=y[0],h=y[k+1];
 for(int i=0;i<k;i++)q[i]=m.q0[i]+dq[i];
 std::memset(o,0,sizeof(double)*(k*k+2*k+3));
 evaluate(m.n,k,m.data,m.h,q,v,o);
 double*d=o+3,*c=d+k,*G=c+k;double gd=0,ld=0,J=0;
 for(int i=0;i<k;i++){gd+=m.g[i]*dq[i];ld+=m.l[i]*dq[i];double s=0;for(int j=0;j<k;j++)s+=G[i*k+j]*v[j];J+=s*v[i];}
 double r=m.r*std::exp(gd-b),L=m.L*std::exp(ld),p=m.kap*std::exp(-2*b);
 double*a=o+k*k+2*k+3;
 if(Cout){double U=o[0]-m.u0;for(int i=0;i<k;i++)U-=m.d0[i]*q[i];*Cout=3*(h*h+p)-U-.5*J-r-L;}
 for(int i=0;i<k;i++)a[i]=d[i]-m.d0[i]+c[i]+r*m.g[i]+L*m.l[i];
 for(int j=0;j<k;j++){double s=G[j*k+j];for(int t=0;t<j;t++)s-=G[j*k+t]*G[j*k+t];s=std::sqrt(s);G[j*k+j]=s;
  for(int i=j+1;i<k;i++){double e=G[i*k+j];for(int t=0;t<j;t++)e-=G[i*k+t]*G[j*k+t];G[i*k+j]=e/s;}}
 for(int i=0;i<k;i++){double s=a[i];for(int t=0;t<i;t++)s-=G[i*k+t]*a[t];a[i]=s/G[i*k+i];}
 for(int i=k-1;i>=0;i--){double s=a[i];for(int t=i+1;t<k;t++)s-=G[t*k+i]*a[t];a[i]=s/G[i*k+i];}
 for(int i=0;i<=k;i++)f[i]=y[k+1+i];
 f[k+1]=p-.5*J-r/6;for(int i=0;i<k;i++)f[k+2+i]=-3*h*v[i]-a[i];
}
extern "C" int flow(int n,int k,const double*data,const double*h,double*q0,double*d0,double*g,double*l,double*par,
  const double*A,const double*B,const double*inv,const double*om,double*y,double dt,int sub,int nout,double Sstop,double xstop,double*out){
 M m{n,k,data,h,q0,d0,g,l,par[0],par[1],par[2],par[3]};int N=2*k+2,K=k+1;
 std::vector<double>w(k*k+6*k+20),ks(12*N),yt(N);double C,N0=0;
 for(int s=0;s<=nout;s++){
  double S=0,x=0;for(int i=0;i<K;i++){double P=0,V=0;for(int j=0;j<K;j++){P+=inv[i*K+j]*y[j];V+=inv[i*K+j]*y[K+j];}S+=P*P*om[i]*om[i]+V*V;x+=y[i]*y[i];}
  S=std::sqrt(S);x=std::sqrt(x);if(!s)N0=S;
  rhs(m,y,&ks[0],&w[0],&C);
  out[3*s]=S/N0;out[3*s+1]=x;out[3*s+2]=C/(3*par[3]);
  if(!(S==S)||S/N0>Sstop||x>xstop)return s+1;
  if(s==nout)break;
  for(int u=0;u<sub;u++){
   for(int a=0;a<12;a++){for(int i=0;i<N;i++){double e=0;for(int b=0;b<a;b++)e+=A[a*12+b]*ks[b*N+i];yt[i]=y[i]+dt*e;}rhs(m,&yt[0],&ks[a*N],&w[0],0);}
   for(int i=0;i<N;i++){double e=0;for(int a=0;a<12;a++)e+=B[a]*ks[a*N+i];y[i]+=dt*e;}
  }}
 return nout+1;}
