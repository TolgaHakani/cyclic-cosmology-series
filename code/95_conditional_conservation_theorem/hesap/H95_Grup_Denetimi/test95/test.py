import sys
sys.path.insert(0,'../tez94/hesap')
import birlesik as b
import numpy as np
from scipy.integrate import solve_ivp
def run(z,method='DOP853',tol=1e-12):
 T,bg,K=b.shootN(kr=z)
 a,H,q,v,V,r,D,Dp,g=bg(0)
 # log a, H, q, v. initial slice v=0, fixed sources.
 B=np.array([[1.,0],[0,1],[(r-6*K)/D,0],[0,0]])
 def rhs(t,y):
  a,H,q,v,V,r,D,Dp,g=bg(t)
  J=np.array([[0,1,0,0],[-2*K/a**2+r/6,0,-g*r/6,-v],[0,0,0,1],[g*r,-3*v,-Dp,-3*H]])
  return (J@y.reshape(4,2)).ravel()
 sol=solve_ivp(rhs,[0,T],B.ravel(),rtol=tol,atol=tol*.001,method=method)
 M=sol.y[:,-1].reshape(4,2)
 P=M[:2].copy();P[1]+=(K-r/6)*M[3]/D
 print(z,method,T,K,r,D,P.flatten(),np.linalg.eigvals(P),np.linalg.det(P),max(abs(np.array([r-6*K,0,-D,0])@M)),flush=True)
 return P
if __name__=='__main__':
 for z in [800,10,750,850]:run(z)
 run(800,'Radau',1e-10)
