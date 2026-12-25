// 4. derece normal bicim akisi: dv_j/dn=(i/k_j) dH/dvbar_j ; 8 serit ; H=1/2 sum N|v|^2|v|^2+2Re sum g e^{i D n} prod
#include <immintrin.h>
#include <cmath>
#include <vector>
#include <cstdlib>
typedef double D;typedef __m512d V;extern "C"{V _ZGVeN8v_sin(V);V _ZGVeN8v_cos(V);}
#define ST(x) _mm512_set1_pd(x)
struct C{V r,i;};static inline C mul(C a,C b){return{a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};}static inline C cj(C a){return{a.r,-a.i};}
struct P{int m;const int*F;const D*d,*gr,*gi,*N,*k;int m6;const int*F6;const D*d6,*g6r,*g6i;};
static void rhs(const P&p,D n,const C*v,C*f,V*H){
 V I[32];for(int j=0;j<32;j++)I[j]=v[j].r*v[j].r+v[j].i*v[j].i;C h[32];V E=ST(0);
 for(int j=0;j<32;j++){V s=ST(0);for(int a=0;a<32;a++)s+=p.N[32*j+a]*I[a];h[j]={s*v[j].r,s*v[j].i};E+=.5*s*I[j];}
 for(int q=0;q<p.m;q++){const int*F=p.F+4*q;C c[4];for(int e=0;e<4;e++)c[e]=F[e]>0?v[F[e]-1]:cj(v[-F[e]-1]);
  D ph=std::fmod(p.d[q]*n,2*M_PI),cs=std::cos(ph),sn=std::sin(ph);C g={ST(p.gr[q]*cs-p.gi[q]*sn),ST(p.gr[q]*sn+p.gi[q]*cs)};
  C a=mul(c[0],c[1]),b=mul(c[2],c[3]),A=mul(g,a),B=mul(g,b);C t[4]={mul(B,c[1]),mul(B,c[0]),mul(A,c[3]),mul(A,c[2])};
  if(H)E+=2.*(A.r*b.r-A.i*b.i);
  // T=g*prod; H icinde T+T*; dH/dvbar_j: carpan vbar_j ise T'den, v_j ise T*'dan
  for(int e=0;e<4;e++){int j=std::abs(F[e])-1;if(F[e]<0){h[j].r+=t[e].r;h[j].i+=t[e].i;}else{h[j].r+=t[e].r;h[j].i-=t[e].i;}}}
 for(int q=0;q<p.m6;q++){const int*F=p.F6+6*q;C c[6],L[7],R[7];for(int e=0;e<6;e++)c[e]=F[e]>0?v[F[e]-1]:cj(v[-F[e]-1]);
  D ph=std::fmod(p.d6[q]*n,2*M_PI),cs=std::cos(ph),sn=std::sin(ph);L[0]={ST(p.g6r[q]*cs-p.g6i[q]*sn),ST(p.g6r[q]*sn+p.g6i[q]*cs)};R[6]={ST(1),ST(0)};
  for(int e=0;e<6;e++)L[e+1]=mul(L[e],c[e]);for(int e=5;e>=0;e--)R[e]=mul(R[e+1],c[e]);if(H)E+=2.*L[6].r;
  for(int e=0;e<6;e++){C t=mul(L[e],R[e+1]);int j=std::abs(F[e])-1;h[j].r+=t.r;if(F[e]<0)h[j].i+=t.i;else h[j].i-=t.i;}}
 for(int j=0;j<32;j++){D k=1/p.k[j];f[j]={-k*h[j].i,k*h[j].r};}if(H)*H=E;}
extern "C" void nf(int m,const int*F,const D*d,const D*gr,const D*gi,const D*N,const D*k,const D*A,const D*B,D*vv,D h,long sub,long nout,D*out,D*Hs,D n0,int m6,const int*F6,const D*d6,const D*g6r,const D*g6i){
 // out: [nout][32][2][8]
 P p{m,F,d,gr,gi,N,k,m6,F6,d6,g6r,g6i};static const D cc[12]={0,0.0526001519587677318785587544488e-0,0.0789002279381515978178381316732e-0,0.118350341907227396726757197510e0,0.281649658092772603273242802490e0,1./3,.25,0.307692307692307692307692307692,0.651282051282051282051282051282,.6,0.857142857142857142857142857142,1};
 C v[32],y[32],ks[12][32];for(int j=0;j<32;j++){v[j].r=_mm512_loadu_pd(vv+16*j);v[j].i=_mm512_loadu_pd(vv+16*j+8);}long st=0;
 for(long o=0;o<nout;o++){for(long s=0;s<sub;s++,st++){D n=n0+st*h;for(int a=0;a<12;a++){for(int j=0;j<32;j++){V r=v[j].r,i=v[j].i;for(int b=0;b<a;b++)if(A[12*a+b]!=0){r+=h*A[12*a+b]*ks[b][j].r;i+=h*A[12*a+b]*ks[b][j].i;}y[j]={r,i};}rhs(p,n+cc[a]*h,y,ks[a],0);}
   for(int a=0;a<12;a++)for(int j=0;j<32;j++){v[j].r+=h*B[a]*ks[a][j].r;v[j].i+=h*B[a]*ks[a][j].i;}}
  V H;rhs(p,n0+st*h,v,y,&H);_mm512_storeu_pd(Hs+8*o,H);for(int j=0;j<32;j++){_mm512_storeu_pd(out+o*512+16*j,v[j].r);_mm512_storeu_pd(out+o*512+16*j+8,v[j].i);}}
 for(int j=0;j<32;j++){_mm512_storeu_pd(vv+16*j,v[j].r);_mm512_storeu_pd(vv+16*j+8,v[j].i);}}
