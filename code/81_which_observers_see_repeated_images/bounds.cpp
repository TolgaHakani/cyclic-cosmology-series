// Numerical sublevel exclusion. Dimensionless, D=1. No outward rounding.
#include <cmath>
#include <algorithm>
#include <cstdio>
using namespace std;
const double H=sqrt(.75),pi=acos(-1.);
double sq(double x){return x*x;}
double rt(double x){return sqrt(max(x,0.));}
double arc(double r2,double d){return rt(r2-d*d);}
double prim(double r,double x){
 if(r<=0)return 0;
 if(x>=r)return pi*r*r/4;
 double t=arc(r*r,x);
 return .5*(x*t+r*r*atan2(x,t));
}
double outside(double p,double q,double r){
 if(p<=0||q<=0||p*p+q*q<=r*r)return 0;
 double u=min(p,arc(r*r,q));
 return max(0.,(p-u)*q-prim(r,p)+prim(r,u));
}
long long nodes,parts;
int type;
double f,V;
bool reject(double F){return F+1e-10<f;}
// For E2: a horizontal period, b row spacing, c screw pitch.
// For E3--E5: a planar scale, c screw pitch. For E6: sorted sides.
double upper(double a,double b,double c,double shift,int n){
 double tot=0;
 parts+=n;
 if(type==6){
  double A=rt(1-a*a);
  for(int i=0;i<n;i++){
   double p=b-arc(1-c*c,a*(n-i)/n),q=c-arc(1-b*b,a*(i+1)/n);
   tot+=outside(p,q,A);
  }
  return tot/(n*b*c);
 }
 if(type==2){
  for(int i=0;i<n;i++){
   double u=(i+.5)/n-.5,w=.5/n;
   double p=arc(1-c*c,a*(abs(u)+w)),q=arc(1-c*c,a*(abs(remainder(u-shift,1.))+w));
   tot+=max(0.,b-p-q);
  }
  return tot/(n*b);
 }
 double h=a/2,k=type==3?1.:1/sqrt(3.);
 double s=type==4?0:(1-4*c*c)/(type==3?2:3),t=type==5?(1-9*c*c)/4:0;
 for(int i=0;i<n;i++){
  double u=h*(i+1)/n,w=h*(n-i)/n;
  tot+=max(0.,min(k*u,k*h-arc(s,w))-max(arc(1-c*c,u),arc(t,w)));
 }
 return 2*tot/(k*h*n);
}
bool visit(double l,double u,double d,double e,int depth){
 nodes++;
 double a=u,b=e,c=0,shift=0;
 if(type==6){
  if(l>e||2*l*sq(max(d,l))>V)return true;
  a=min({a,b,cbrt(V/2)});b=min(b,sqrt(V/(2*l)));c=V/(2*l*max(d,l));
  if(reject(outside(b,c,rt(1-a*a))/(b*c)))return true;
  if(d>=1&&reject(1-pi*min(l*(1-l*l),a*(1-a*a))/(2*V)))return true;
  if(l>=sqrt(.8)){
   // A+B <= 2 sqrt(1-l^2) <= l; three failed sets disjoint
   double miss=0;
   for(double s:{a,b,c})miss+=s*max(0.,1-s*s);
   if(reject(1-pi*miss/(2*V)))return true;
  }
 }else if(type==2){
  if(e<H*l||l*d>2*V)return true;
  a=min(a,e/H);c=min(1.,V/(l*d));
  shift=rt(1-sq(e/l));
 }else{
  double K=type==3?1:H;
  a=sqrt(V/(K*l));c=min(1.,u);
 }
 if(type!=6&&c>=H&&reject(1-pi*(1-c*c)/(type==2?a*b:(type==3?1:H)*a*a)))return true;
 double w=max(u-l,e-d);
 for(int n=8;;n*=2){
  if(reject(upper(a,b,c,shift,n)))return true;
  if(n*w>.6||n>=1048576)break;
 }
 if(w<2e-7){fprintf(stderr,"unresolved E%d %.10g %.10g %.10g\n",type,a,b,c);return false;}
 if(u-l>=e-d)return visit(l,(l+u)/2,d,e,depth+1)&&visit((l+u)/2,u,d,e,depth+1);
 return visit(l,u,d,(d+e)/2,depth+1)&&visit(l,u,(d+e)/2,e,depth+1);
}
int main(){
 puts("type,f,lower_D3,boxes,slabs,excluded");
 while(scanf("%d%lf%lf",&type,&f,&V)==3){
  nodes=parts=0;
  double m[]={0,0,2,4,3,6};
  bool ok=type==6?visit(.5,cbrt(V/2),.5,sqrt(V),0):
    type==2?visit(1,sqrt(2*V/H),H,2*V,0):visit(1/m[type],min(1.,V/(type==3?1:H)),0,0,0);
  printf("E%d,%.2f,%.14f,%lld,%lld,%d\n",type,f,V,nodes,parts,int(ok));fflush(stdout);
  if(!ok)return 1;
 }
}
