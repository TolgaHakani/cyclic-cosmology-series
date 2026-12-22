from test import *
import sympy as sp
from itertools import product
T,bg,K=b.shootN(kr=800)
_,_,q0,_,V0,r0,*_=bg(0)
L0=V0-(.5*b.lam*q0**2+b.bb*q0**3/3+b.cc*q0**4/4)
J=np.kron(np.eye(2),[[0,1],[-1,0]])
x,p,q,y,Q,u,C,j,k,B3,B4,b2,b3=sp.symbols('x p q y Q u C j k B3 B4 b2 b3')
a=sp.exp(x);A=a**3;H=-p/(6*A);v=y/A
r=float(r0)*sp.exp(-x+float(b.g)*(q-q0));L=float(L0)*sp.exp(float(b.gl)*(q-q0))
U=float(b.lam)*q*q/2+b.bb*q**3/3+b.cc*q**4/4+L+r
D=U.diff(q);Dp=D.diff(q)
f=k/a**2;d=f-3*K/a**2;s=r/(2*f)
h=(D+3*H*v)*Q+v*u/A+3*H*j/A-r*C/3
h2=A*((u**2/A**2+(3*f/r-1.5)*j**2/A**2+(f+Dp-1.5*v*v)*Q**2+r/3*(d/f-2/3)*C**2)/2-1.5*v*Q*j/A-b.g*r*Q*C/3-(1-3*s)*h**2/(4*d)-s*C*h)
h0=A*(-3*H**2+v*v/2+U)-3*K*a
h34=A*(Dp.diff(q)*B3/6+Dp.diff(q,2)*B4/24)
dims=[2,3,2,2];keys=sorted(product(*map(range,dims)),key=sum)
ids=np.array([i*12+j*4+k1*2+l for i,j,k1,l in keys])
def exp(a):return a.exp() if isinstance(a,Jet) else np.exp(a)
def gen(args,func):
 return sp.lambdify(args,func,modules=[{'exp':exp},'numpy'],cse=True)
def ham(e,z):return [(-1)**i*e.diff(z[i^1]) for i in range(len(z))]
z=[x,p,q,y];w=[Q,u,C,j]
base=gen(z,ham(h0,z));mode=gen(z+w+[k],ham(h2,z+w))
nl=gen(z+[B3,B4],ham(h34,z)+[A*Dp.diff(q)/2,A*Dp.diff(q,2)/6])
class Jet:
 __array_priority__=2000
 def __init__(self,t):self.t=t
 def __add__(self,b):
  out=self.t.copy()
  for i,v in (b.t if isinstance(b,Jet) else {0:b}).items():out[i]=out.get(i,0)+v
  return Jet(out)
 __radd__=__add__
 def __neg__(self):return self*(-1)
 def __sub__(self,b):return self+-b
 def __rsub__(self,b):return b+-self
 def __mul__(self,b):
  if not isinstance(b,Jet):return Jet({i:v*b for i,v in self.t.items()})
  out={}
  for i,a in self.t.items():
   for j,v in b.t.items():
    if allow[i,j]:out[i+j]=out.get(i+j,0)+a*v
  return Jet(out)
 __rmul__=__mul__
 def __pow__(self,n):
  if n==2:return self*self
  if n==3:return self*self*self
  if n==4:return (self*self)**2
  t=self.t[0];u=Jet({i:v/t for i,v in self.t.items() if i})
  return (1+n*u+n*(n-1)/2*u*u+n*(n-1)*(n-2)/6*u*u*u)*t**n
 def __truediv__(self,o):return self*(o**-1)
 def __rtruediv__(self,o):return self**-1*o
 def exp(self):
  u=Jet({i:v for i,v in self.t.items() if i})
  return (1+u+u*u*.5+u*u*u/6)*np.exp(self.t[0])
allow=np.zeros((24,24),bool)
for i,a1 in zip(ids,keys):
 for j,b1 in zip(ids,keys):allow[i,j]=all(x<y for x,y in zip(np.add(a1,b1),dims))
def mul(X,Y,n):
 out=[Jet({}) for _ in range(n+1)]
 for i,x in enumerate(X):
  for j,y in enumerate(Y):
   z=x*y
   for k in range(abs(i-j),min(i+j,n)+1):out[k]+=z
 return out
def rhs(Y,n,on):
 Z=Y[0];ret=[base(*Z)]
 for i in range(1,n+1):
  h=mode(*Z,*Y[i],4*i*(i+1)*K)
  ret[0]=[u+v for u,v in zip(ret[0],h[:4])];ret.append(h[4:])
 if on:
  X=[Jet({})]+[r[0] for r in Y[1:]]
  sq=mul(X,X,2*n);cu=mul(X,sq,n)
  h=nl(*Z,cu[0],sum(y*y for y in sq))
  ret[0]=[u+v for u,v in zip(ret[0],h[:4])]
  for i in range(1,n+1):ret[i][1]-=h[4]*sq[i]+h[5]*cu[i]
 return ret
def solve(N,n,on=True):
 a,H,q,v,*_=bg(np.arange(N)*T/N)
 Z=np.array([np.log(a),-6*a**3*H,q,a**3*v])
 Y=[[Jet({0:y}) for y in Z]]+[[Jet({}) for j in range(4)]for i in range(n)]
 der=np.fft.ifft(2j*np.pi/T*np.fft.fftfreq(N,1/N)[:,None]*np.fft.fft(np.eye(N),axis=0),axis=0).real
 ops=[];freq=[];vect=[]
 for i in range(n+1):
  M=np.kron(der,np.eye(4))
  for j in range(4):
   if i==0:
    t=Z.astype(complex);t[j]+=1j*1e-20
    coeff=np.imag(base(*t))/1e-20
   else:coeff=mode(*Z,*np.eye(4)[j],4*i*(i+1)*K)[4:]
   for k in range(4):M[np.arange(N)*4+k,np.arange(N)*4+j]-=coeff[k]
  ops.append(M)
  if i<=6:
   E,V=np.linalg.eig(M)
   for target in [[.09134],[.002165,.17504],[.01536,.27435],[.03162,.37712],[.05291,.48113],[.07934,.58573],[.11087,.69064]][i]:
    j=np.argmin(abs(E*T+1j*target));w=-E[j].imag
    assert abs(w*T-target)<.002
    vec=V[:,j].reshape(N,4);vec*=np.exp(-1j*np.angle(vec[0,::2][np.argmax(abs(vec[0,::2]))]))
    vec/=np.sqrt(abs(vec[0].conj()@J@vec[0]))
    vect.append((i,vec));freq.append(w)
 sig=np.array([np.sign((v[0].conj()@J@v[0]).imag) for i,v in vect])
 alpha=np.zeros((13,13))
 import copy
 flow=np.array(base(*Z)).T
 grad=flow@J
 mats=[np.kron(der,np.eye(4))-op for op in ops]
 global allow
 basis=[1,2,4]
 for t,(i,vi) in enumerate(vect):
  for l,(j,vj) in enumerate(vect):
   U=copy.deepcopy(Y)
   # use three independent formal variables
   allow=np.array([[not (u&v) for v in range(8)] for u in range(8)])
   for idx,(m,vec) in zip(basis,[(i,vi),(j,vj),(j,vj.conj())]):
    for e in range(4):U[m][e].t[idx]=vec[:,e]
   S=rhs(U,n,True);tau=0
   def get(S,k,key):return np.stack([r.t.get(key,np.zeros(N)) for r in S[k]],axis=1)
   for idx,ww in [(3,freq[t]+freq[l]),(5,freq[t]-freq[l]),(6,0)]:
    for k in range(n+1):
     src=get(S,k,idx)
     if k==0 and ww==0:
      L=np.zeros((4*N+2,4*N+2));L[:-2,:-2]=ops[0];L[:-2,-2]=-flow.ravel();L[:-2,-1]=grad.ravel()
      L[-2,:4]=grad[0];L[-1,3]=1
      g2=-J@mats[j][:4,:4]
      sol=np.linalg.solve(L,np.r_[src.ravel(),-vj[0].conj()@g2@vj[0],0])
      tau+=sol[-2];sol=sol[:-2]
     elif np.any(src):sol=np.linalg.solve(ops[k]+1j*ww*np.eye(4*N),src.ravel())
     else:continue
     for e in range(4):U[k][e].t[idx]=sol[e::4]
   src=get(rhs(U,n,True),i,7)+tau*(mats[i]@vi.ravel()).reshape(N,4)
   proj=np.mean(np.sum((vi.conj()@J)*src,axis=1))
   alpha[t,l]=-proj.real/sig[t]/(1+(t==l))
 print(N,n,sig,abs(alpha*sig[:,None]-alpha.T*sig).max(),flush=True)
 np.savez('angles%d'%n,alpha=alpha,sig=sig,phase=np.array(freq)*T,T=T)
for N,n in [(21,12),(29,14)]:solve(N,n)
