// Positive brane time tau=m0(t-ti). Full transfer, no slow expansion.
#include <initializer_list>
#include <cmath>
#include <cstdio>
#include <cstdlib>
constexpr int N=30;
using T=double;
using Poly=T[N+1];
inline T prod(const Poly &a,const Poly &b,int k){
 T s=0; for(int j=0;j<=k;++j)s+=a[j]*b[k-j];return s;
}
int main(int argc,char** argv){
 if(argc!=9)return 1;
 auto val=[&](int i){return atof(argv[i]);};
 const T h=val(1),g=val(2),lim=val(3),dt=val(6);
 // l=H/m0, d=rho_m/rho_i, q=Q/U, v=q', a=x^(3/2)
 Poly l{h},d{1},q{val(4)},v{val(5)-1.5*h*q[0]},a{1};
 long n=ceil(val(7)/(dt*g));
 for(long i=1;i<=n;++i){
  for(int k=0;k<N;++k){
   T f=dt/(k+1);
   l[k+1]=f*(-2*prod(l,l,k)+0.5*h*h*d[k]);
   d[k+1]=f*(-3*prod(l,d,k)-g*d[k]);
   q[k+1]=f*v[k];
   v[k+1]=f*(d[k]-q[k]-3*prod(l,v,k));
   a[k+1]=1.5*f*prod(l,a,k);
  }
  for(T *p:{l,d,q,v,a}){T sum=0;for(int k=N;k>=0;--k)sum+=p[k];p[0]=sum;}
 }
 printf("%s,%.17g,%.2f,%.9f,%.12g,%.12g,%.12g,%.12g\n",argv[8],g,dt,n*dt*g,l[0],d[0]*a[0]*a[0]*exp(n*dt*g)-1,d[0]*pow(h/l[0],2),a[0]*hypot(q[0],v[0]+1.5*l[0]*q[0])/lim);
}
