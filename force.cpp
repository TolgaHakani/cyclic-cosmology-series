// Reduced action in the polar-coordinate continuation described in h96_inner.
// Compute U, gradient, G, Christoffel contraction, area ratio and min(df/dchi).
#include <cmath>
#include <algorithm>
static double EP=.2;
extern "C" void set_ep(double e){EP=e;}
extern "C" void evaluate(int n,int k,const double* data,const double *h,const double* q,const double* v,double* out){
 double U=0,area=0,mins=2;
 double *du=out+3,*gamma=du+k,*g=gamma+k;
 const double sq=std::sqrt(63.),cap=EP/(.5*(1.+64./sq*std::asin(sq/8)));
 for(int j=0;j<n;j++,data+=10,h+=10*k){
 double w=data[0],W=data[1],A=data[2],D=data[3],K=data[4],L=data[5],Lc=data[6],R=data[7],theta=data[8],F0=data[9];
 double z[10]={},xv=0;
 for(int l=0;l<10;l++) for(int i=0;i<k;i++) z[l]+=q[i]*h[l*k+i];
 for(int i=0;i<k;i++)xv+=v[i]*h[8*k+i];
 double p=z[0],a=A+z[1],ap=A*(D-A)+z[2],u=z[3],b=z[4],vv=z[5],cc=D+z[6];
 double f=theta+z[8]/L,xf=1+z[9]-z[8]*Lc/(L*L);
 const double r=std::sin(f),s=std::cos(f),l2=1+63*r*r,l=std::sqrt(l2);
 const double wf=1-cap*.5*(s*l+64./sq*std::asin(sq*s/8));
 const double af=cap*r/wf,df=s/(l*r),kf=64/(l2*l2),apf=af*(df-af);
 const double F=kf-2*af*df+3*af*af,V=-4*af*df-6*af*af;
 const double Fp=-4*64*63*r*s/(l2*l2*l2*l)+2*af*kf+2*af*af*df+6*af*apf;
 const double Vp=4*af*kf+4*af*af*df-12*af*apf;
 double T=F*l2/(L*L),dT=(Fp+2*F*63*r*s/(l2*l))*(l2*l)/(L*L*L);
 double B=F*r*r/(R*R),dB=(Fp+2*F*df)*l/L*r*r/(R*R);
 double eu=std::exp(-2*u),ev=std::exp(-2*vv);
 double Cpp=-K+2*D*z[6]+z[6]*z[6]+z[7];
 double Y=-Cpp+b*cc-4*(ap+(cc-b)*a)-10*a*a;
 double E=.5*eu*T*xf*xf+.5*ev*B+V-eu*Y;
 double d[10]={2*E,eu*(4*(cc-b)+20*a),4*eu,eu*(2*Y-T*xf*xf),-eu*(cc+4*a),-ev*B,eu*(2*cc-b+4*a),eu,.5*eu*dT*xf*xf+.5*ev*dB+Vp*l/L-eu*T*xf*Lc/(L*L),eu*T*xf};
 double weight=w*W*W*std::exp(2*p);
 U+=weight*E;
 area+=w*std::exp(-2*p)/(W*W);
 mins=std::min(mins,xf);
 for(int i=0;i<k;i++){
    double dU=0;
    for(int m=0;m<10;m++) dU+=d[m]*h[m*k+i];
    du[i]+=weight*dU;
    gamma[i]+=.5*w*dT*xv*xv*h[8*k+i];
    for(int m=0;m<=i;m++)g[i*k+m]+=w*(T-F0)*h[8*k+i]*h[8*k+m];
 }
 }
 out[0]=U;out[1]=area;out[2]=mins;
 for(int i=0;i<k;i++){g[i*k+i]+=1;for(int m=0;m<i;m++)g[m*k+i]=g[i*k+m];}
}
