from test import *
T,bg,K=b.shootN(kr=800)
J=np.kron(np.eye(2),[[0.,1.],[-1.,0.]])
def F(t,l=2):
 a,H,q,v,V,r,D,Dp,g=bg(t)
 f=l*(l+2)*K/a**2;d=f-3*K/a**2; s=r/(2*f)
 Q,Y,S,B=np.eye(4)
 Z=(v*Q+r*B/(3*f))/2
 P=(-v*Y-D*Q+(r/3-v*v*s)*S-6*H*Z)/(2*d+r-v*v)
 L=P-s*S; Pt=Z-H*L; Lt=Pt-s*(B+(H+g*v)*S)
 C=S-3*P
 Yt=-3*H*Y-(f+Dp)*Q+v*(Lt+3*Pt)-2*L*D+g*r*C/3
 Bt=-(4*H+g*v)*B+f*(L+2*C/3+g*Q)-d*S
 A=np.array([Y,Yt,B,Bt])
 R=np.array([Q,a**3*(Y-v*L),C,a**3*r*B/(3*f)])
 U=np.array([Y,a**3*(Yt+D*L-v*Lt+3*H*Y),B-3*Pt,a**3*r/(3*f)*(Bt+(4*H+g*v)*B)])
 G=-J@U@np.linalg.inv(R)
 return A,R,G
if __name__=='__main__':
 for l in [2,3,4,5,58,59,5000]:
  A,R,G=F(0,l);print(l,'G',G if l==2 else '', 'err',np.max(abs(G-G.T)))
  L=np.linalg.cholesky(G).T@R
  Ms=b.fl((T,bg,K),l,tol=1.e-12)[1];B=L@Ms@np.linalg.inv(L)
  print('sympl',np.max(abs(Ms.T@R.T@J@R@Ms-R.T@J@R)))
  g=np.array([F(t,l)[2] for t in np.linspace(0,T,301)])
  print('eigmin',np.min(np.linalg.eigvalsh(g)), 'asym',abs(g-g.transpose(0,2,1)).max())
  X=np.eye(4);values=[]
  for i in range(2001):
   values.append(np.linalg.norm(X,2));X=B@X
  print('growth',max(values),np.argmax(values),max(values)**2)
