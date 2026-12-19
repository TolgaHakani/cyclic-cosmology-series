// tau=m_n(t-ti), s=m_n sigma. q=Q_n/U_n, a=x^(3/2).
#include <initializer_list>
#include <cmath>
#include <cstdio>
constexpr int N=30;
using P=double[N+1];
inline double prod(const P& x,const P& y,int k){
 double z=0;for(int i=0;i<=k;i++)z+=x[i]*y[k-i];return z;
}
int main(){
 double h,g,s,A,B,dt,end;
 while(scanf("%lf%lf%lf%lf%lf%lf%lf",&h,&g,&s,&A,&B,&dt,&end)==7){
 P l{h},d{1},q{A},v{B-1.5*h*A},a{1},z{1};
 // z=undecayed waiting stage x^-3 exp(-tau/s); d=total dust fraction relative to initial density
 const long steps=ceil(end/(dt*g));
 for(long j=0;j<steps;j++){
  for(int k=0;k<N;k++){
   double f=dt/(k+1);
   l[k+1]=f*(-2*prod(l,l,k)+0.5*h*h*d[k]);
   if(s) z[k+1]=f*(-3*prod(l,z,k)-z[k]/s);
   d[k+1]=f*(-3*prod(l,d,k)-g*(d[k]-(s?z[k]:0)));
   q[k+1]=f*v[k];v[k+1]=f*(d[k]-q[k]-3*prod(l,v,k));
   a[k+1]=1.5*f*prod(l,a,k);
  }
  for(double* p:{l,d,q,v,a,z}){double val=0;for(int k=N;k>=0;k--)val+=p[k];p[0]=val;}
 }
 printf("%.17g %.17g %.17g\n",l[0],a[0]*q[0],a[0]*(v[0]+1.5*l[0]*q[0]));
 }
}
