#include <cmath>
#include <algorithm>
#include <random>
#include <vector>
using namespace std;
constexpr float tau=6.28318530718f;
const int W=1920,H=1080;
struct Vec{
 float x,y,z;
 Vec rx(float a)const{float c=cosf(a),s=sinf(a);return {x,c*y-s*z,s*y+c*z};}
 Vec ry(float a)const{float c=cosf(a),s=sinf(a);return {x*c-z*s,y,x*s+z*c};}
 Vec rz(float a)const{float c=cosf(a),s=sinf(a);return {x*c-y*s,x*s+y*c,z};}
};
static unsigned char *buf;
inline void light(int x,int y,float a,float r,float g,float b){
 unsigned char* ptr=buf+(y*W+x)*4;
 ptr[0]=min(255,ptr[0]+int(a*b)); ptr[1]=min(255,ptr[1]+int(a*g)); ptr[2]=min(255,ptr[2]+int(a*r));
}
inline void dot(float x,float y,float alpha,float r,float g,float b){
 if(x<1||y<1||x>=W-2||y>=H-2||alpha<0.005f)return;
 int i=x,j=y;
 float dx=x-i,dy=y-j;
 light(i,j,alpha*(1-dx)*(1-dy),r,g,b);light(i+1,j,alpha*dx*(1-dy),r,g,b);
 light(i,j+1,alpha*(1-dx)*dy,r,g,b); light(i+1,j+1,alpha*dx*dy,r,g,b);
}
extern "C" void orb(unsigned char *pixels,float tm,float X,float Y,float R,float mix,float gold,float alpha,float seed){
 buf=pixels;
 if(alpha<.001f)return;
 float rt=tm*.38+seed;
 float cosA=cosf(rt),sinA=sinf(rt);
 auto project=[&](Vec q,float a,float warm){
   float depth=1/(1.f-q.z*.14f);
   float lum=alpha*a*(.72f+.44f*q.z)*(.56f+.44f*depth);
   float b=242-146*warm, g=197-33*warm,r=41+214*warm;
   float x=X+q.x*depth*R,y=Y+q.y*depth*R;
   dot(x,y,lum,r,g,b);
 };
 // A breathing helicoidal boundary and nested curves, rotating in three dimensions.
 float yaw=.19*tm+.37*seed, roll=-.25+.38*sinf(.54*tm+seed), pitch=.79+.35*cosf(rt+seed);
 int m=R>156?94:52,n=R>156?810:420;
 for(int j=0;j<m;j++){
  float h=2*(j+.5f)/m-1,lat=asinf(h),rr=sqrtf(1-h*h);
  for(int k=0;k<n;k++){
   float a=tau*(k+.5*(j%2))/n;
   float w=cosf(3*a+rt*1.4+3.8*lat), v=sinf(5*a-1.4*rt-2*lat);
   float r=1+rr*(.080*w+.065*v)*mix;
   Vec q={r*rr*cosf(a),r*rr*sinf(a),r*h};
   q=q.rz(yaw).ry(.4f).rx(pitch).rz(roll);
   float z=.20+.8*powf(.5f+.5f*cosf(5*a+rt+lat*6),2);
   float shade=(.16+.52*z)*((j%5==0)?1.85f:.96f)*(.6+.4*mix);
   float warm=gold+(1-gold)*.93f*powf(.5+.5*cosf(a-lat*1.2-rt*.9f),12);
   project(q,shade,warm);
  }
 }
 int L=(R>156?93:42),K=(R>156?1300:505);
 for(int j=0;j<L;j++){
   float v=(float)j/L, phi=tau*v,gap=(v-.5f);
   for(int k=0;k<K;k++){
     float a=tau*k/K;
     float f=a*3-rt*1.9;
     float r=.89+.058*cosf(phi+f)+.075*sinf(2*a+rt+1.9*v);
     float z=.22*sinf(f+phi*.12f)+.23*sinf(2*a+rt+v)+.73*gap;
     Vec q={r*cosf(a),r*sinf(a),z};
     q=q.rx(pitch+.16f).ry(.36f*cosA).rz(roll-.22f);
     float lum=(.17+.21*powf(.5+.5*cosf(4*a-rt*3+v*2),3))*((j%9==0)?2.45f:1);
     float warm=gold+(1-gold)*(.04f+.95f*powf(.5+.5*cosf(2*a-rt+phi*.13f+.2),9));
     project(q,lum,warm);
   }
 }
 for(int j=0;j<16;j++){
  float h=(float)j/16;
  for(int k=0;k<1152;k++){
   float a=tau*k/1152;
   Vec q={1.13f*cosf(a),1.13f*sinf(a),.015f*sinf(3*a+rt)};
   q=q.rx(1.08+.24*h).ry(.35f*sinA+.16f*h).rz(-.5f+roll+.35f*h);
   float f=cosf(a+2.32*rt+h*.43f);
   project(q,.055f+1.2f*powf(.5+.5*f,36),.04+.94*gold);
  }
 }
}
extern "C" void ribbon(unsigned char *pixels,float t,float X,float Y,float x2,float y2,float w,float alpha,float seed,int gold){
 buf=pixels;
 if(alpha<.01)return;
 int n=std::max(220,int((x2-X)*1.4));int l=38;
 for(int j=0;j<l;j++) {
  float v=float(j)/l-.5f;
  for(int k=1;k<n;k++){
   float a=float(k)/n,theta=a*8.2f-3.1f*t+seed;
   float q=theta*1.46f+v*2.5f;
   float u=a*a*(3-2*a),env=sin(tau*.5f*a);
   float x=X+(x2-X)*a;
   float y=Y+(y2-Y)*u+w*env*(.41f*sinf(theta+v*2)+.22*cosf(q*1.4+v*5+seed)+v*.97);
   float f=powf(.5f+.5f*cosf(theta*1.5+v),7);
   float bright=alpha*(.08f+.25f*f)*(1-.5*abs(v));
   dot(x,y,bright,gold?255:48,gold?183:207,gold?105:250);
  }
 }
}
