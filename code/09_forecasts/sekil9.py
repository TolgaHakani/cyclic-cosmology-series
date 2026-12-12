import sys, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0,'/home/claude/out'); sys.path.insert(0,'/home/claude/m9')
cwd=os.getcwd(); os.chdir('/home/claude/out')
import veri_uyumu as V
from bao_tahmin import euclid_errors
os.chdir(cwd)
from oznitelik import sigma_A, A_pred
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10})
C=['#257de0','#f47230','#00b894','#f2a600']
R=np.load('ayirt.npy',allow_pickle=True)
FID={'A':[0.6705,0.02229,0.1151,0.10,3.87,2.544],'B':[0.6651,0.02219,0.1128,1.00,0.757,0.433]}
mim={r[0]:r[4] for r in R if r[1]=='desi+euclid' and abs(r[2]-0.7)<1e-9}
z=np.linspace(0,2.5,400)
def wz(p): e,om,ph=p[3:]; return -1+e*np.sin(-om*np.log1p(z)+ph)**2
def Hz(p): return 100*p[0]*V.E(z,p[0],p[1],p[2],'log',tuple(p[3:]))
EUC=euclid_errors()
L={'en':dict(a='(a) equation of state',b='(b) $H(z)$: mimic / fiducial $-1$',w='$w(z)$',fa='A: $\\varepsilon=0.10$ (never halts)',fb='B: $\\varepsilon=1.0$ (halts)',ma='best mimic of A with $\\varepsilon\\geq2/3$',mb='best mimic of B with $\\varepsilon\\leq2/3$',dh='DESI final (0.7$\\times$DR2)',eu='Euclid',
            c='(c) primordial log-periodic imprint',om='dark-energy frequency $\\omega$',sig='significance $A_{\\log}/\\sigma$',base='baseline',opt='optimistic',ex='excluded (CMB)'),
   'tr':dict(a='(a) hal denklemi',b='(b) $H(z)$: taklit / referans $-1$',w='$w(z)$',fa='A: $\\varepsilon=0{,}10$ (hiç durmaz)',fb='B: $\\varepsilon=1{,}0$ (durur)',ma='A\'nın $\\varepsilon\\geq2/3$ ile en iyi taklidi',mb='B\'nin $\\varepsilon\\leq2/3$ ile en iyi taklidi',dh='DESI son (0,7$\\times$DR2)',eu='Euclid',
            c='(c) ilkel log-periyodik iz',om='karanlık enerji frekansı $\\omega$',sig='anlamlılık $A_{\\log}/\\sigma$',base='temel',opt='iyimser',ex='dışlanmış (KMA)')}
T2=np.load('tespit.npy')
def sig_curve(npoly,kmax,sig0):
    out=[]
    for o in T2[:,0]:
        wl,A=A_pred(o); sE=1.3*sigma_A(wl,npoly=npoly,kmax=kmax,sig0=sig0)
        sD=0.005/np.sqrt(3)*sE/(1.3*sigma_A(10.0,npoly=npoly,kmax=kmax,sig0=sig0)); sC=1/np.sqrt(1/sE**2+1/sD**2); out.append(A/sC)
    return np.array(out)
S_base=T2[:,8]; S_opt=sig_curve(2,0.35,5.0)
for lang in ('en','tr'):
    T=L[lang]; fig,ax=plt.subplots(1,3,figsize=(13.5,3.9))
    ax[0].plot(z,wz(FID['A']),color=C[0],lw=1.8,label=T['fa']); ax[0].plot(z,wz(mim['A']),color=C[0],lw=1.5,ls='--',label=T['ma'])
    ax[0].plot(z,wz(FID['B']),color=C[1],lw=1.8,label=T['fb']); ax[0].plot(z,wz(mim['B']),color=C[1],lw=1.5,ls='--',label=T['mb'])
    ax[0].set_xlabel('$z$'); ax[0].set_ylabel(T['w']); ax[0].set_title(T['a'],fontsize=10); ax[0].legend(frameon=False,fontsize=7.5)
    ax[1].plot(z,Hz(mim['A'])/Hz(FID['A'])-1,color=C[0],lw=1.8,label='A'); ax[1].plot(z,Hz(mim['B'])/Hz(FID['B'])-1,color=C[1],lw=1.8,label='B')
    for i,(zz,dm,sdm,dh,sdh,r) in enumerate(V.ANI[:-1]): ax[1].errorbar(zz,0,yerr=0.7*sdh/dh,fmt='s',color='0.3',ms=3,capsize=2,label=T['dh'] if i==0 else None)
    for i,(zz,fM,fH,r,*_) in enumerate(EUC): ax[1].errorbar(zz+0.02,0,yerr=fH,fmt='o',color=C[2],ms=3,capsize=2,label=T['eu'] if i==0 else None)
    ax[1].axhline(0,color='0.6',lw=0.7); ax[1].set_xlabel('$z$'); ax[1].set_title(T['b'],fontsize=10); ax[1].legend(frameon=False,fontsize=7.5)
    ax[2].plot(T2[:,0],S_base,color=C[0],lw=1.8,label=T['base']); ax[2].plot(T2[:,0],S_opt,color=C[1],lw=1.8,ls='--',label=T['opt'])
    ax[2].axhline(3,color='0.5',ls=':',lw=0.9); ax[2].axvspan(0.5,0.7,color='0.88',zorder=0); ax[2].text(0.72,4.6,T['ex'],fontsize=8,color='0.3')
    ax[2].set_xlim(0.5,6); ax[2].set_xlabel(T['om']); ax[2].set_ylabel(T['sig']); ax[2].set_title(T['c'],fontsize=10); ax[2].legend(frameon=False,fontsize=8)
    for A_ in ax:
        for s in ('top','right'): A_.spines[s].set_visible(False)
    plt.tight_layout(); plt.savefig('fig_tahmin_%s.pdf'%lang); plt.close()
print('ok')
