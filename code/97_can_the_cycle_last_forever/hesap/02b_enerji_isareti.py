# her kipi duragan cozumun kipiyle esler, acisal ilerlemenin 2pi katlarini ve enerji isaretini bulur
from katsayi import *
from scipy.optimize import linear_sum_assignment
M=np.load(VERI/'dogrusal192.npz')['M'];th,X,Y,ka,sg,mod=ozler(M);w=b.w;ph=w*T
Ma=np.array([b.inv@X[j][:33]+1j*0 for j in range(32)]);Mb=np.array([b.inv@X[j][33:]/w for j in range(32)])
C=np.full((33,32),9.);N={}
for a in range(33):
    if a==b.pos:continue
    for j in range(32):
        # x=Re-tip: e^{+i s w t}: hiz=i s w x ; bileseni p_s=(x - i s v/w)/2
        for s_ in(1,-1):
            p=abs(Ma[j,a]-1j*s_*Mb[j,a])/2*np.sqrt(w[a]);tot=np.sqrt(sum((abs(Ma[j]-1j*e*Mb[j])**2/4*w).sum() for e in(1,-1)))
            c_=1-p/tot
            if c_<C[a,j]:C[a,j]=c_;N[a,j]=(s_,round((s_*ph[a]-th[j])/P2),abs((s_*ph[a]-th[j]+np.pi)%P2-np.pi))
r,c=linear_sum_assignment(C);nph=np.zeros(32,int);E={}
for a,j in zip(r,c):
    if a!=b.pos:nph[j]=-N[a,j][1];E[j+1]=(int(a),N[a,j][0],round(1-C[a,j],3),round(N[a,j][2],3))
print('kip:(dogrusal frekans no, yon, ortusme, aci kaymasi)',E)
print('en dusuk ortusme',min(x[2] for x in E.values()),'en buyuk aci kaymasi',max(x[3] for x in E.values()));np.savez(VERI/'fiz.npz',n=nph)
n8=[j+1 for j in range(32) if (th[j]-P2*nph[j])*ka[j]<0];print('fiziksel cercevede negatif enerjili kip',n8)
