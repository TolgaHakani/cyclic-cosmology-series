import sys, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from modlar import spektrum, uydur
plt.rcParams.update({"font.size":9.5,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"savefig.dpi":300})
MAVI,KIR,GRI,YES,TUR="#1f4e79","#c0504d","#555555","#4a7c59","#d08c2f"
TR=np.load('transfer.npy'); Tfit=lambda W:(1+4*W**2/np.pi**2)**-0.25
L={'tr':dict(lnk=r"$\ln(k/k_0)$",dlp=r"$\delta\ln\mathcal{P}_\sigma$",num="Sayısal çözüm",fit=r"Uyum: eğim + $A_{\log}\cos(\omega_{\log}\ln k+\phi)$",
  Om=r"$\omega_{\log}=2\omega/(1-3\varepsilon/4)$",T=r"Aktarım çarpanı $T(\omega_{\log})$",tfit=r"$[1+4\omega_{\log}^2/\pi^2]^{-1/4}$",asym=r"$\sqrt{\pi/2}\,\omega_{\log}^{-1/2}$",
  eps=r"$\varepsilon$",tilt=r"$n_s-1$",tp=r"$-6\varepsilon/(4-3\varepsilon)$",nsband=r"Planck $n_s$ (1$\sigma$)",
  Alog=r"$A_{\log}$",pred=r"Öngörü, $\varepsilon=0{,}023\pm0{,}003$",pl="Planck (%95)",plb="P-ACT-LB (%95)",desi=r"DESI DR1, $\omega_{\log}\in(5,10)$",
  om=r"$\omega$ (geç evren frekansı)",dchi=r"$\chi^2-\chi^2_{\Lambda{\rm CDM}}$",pp="Pantheon+",des="DES-SN5YR"),
 'en':dict(lnk=r"$\ln(k/k_0)$",dlp=r"$\delta\ln\mathcal{P}_\sigma$",num="Numerical solution",fit=r"Fit: tilt + $A_{\log}\cos(\omega_{\log}\ln k+\phi)$",
  Om=r"$\omega_{\log}=2\omega/(1-3\varepsilon/4)$",T=r"Transfer factor $T(\omega_{\log})$",tfit=r"$[1+4\omega_{\log}^2/\pi^2]^{-1/4}$",asym=r"$\sqrt{\pi/2}\,\omega_{\log}^{-1/2}$",
  eps=r"$\varepsilon$",tilt=r"$n_s-1$",tp=r"$-6\varepsilon/(4-3\varepsilon)$",nsband=r"Planck $n_s$ (1$\sigma$)",
  Alog=r"$A_{\log}$",pred=r"Prediction, $\varepsilon=0.023\pm0.003$",pl="Planck (95%)",plb="P-ACT-LB (95%)",desi=r"DESI DR1, $\omega_{\log}\in(5,10)$",
  om=r"$\omega$ (late-time frequency)",dchi=r"$\chi^2-\chi^2_{\Lambda{\rm CDM}}$",pp="Pantheon+",des="DES-SN5YR")}
# örnek spektrum (bir kez)
eps,om,ph=0.03,1.0,0.4
Lk=np.linspace(4,10,160); P=spektrum(Lk,eps,om,ph); r=uydur(Lk,P,2*om/(1-.75*eps))
Xf=np.c_[np.ones_like(Lk),Lk,np.cos(r['w']*Lk),np.sin(r['w']*Lk)]; cf,*_=np.linalg.lstsq(Xf,P,rcond=None); res=P-Xf[:,:2]@cf[:2]; osc=Xf[:,2:]@cf[2:]
Ee=np.array([0.01,0.03,0.1,0.3]); Tt=np.array([-0.0151,-0.0460,-0.1622,-0.5806])
pp=np.load('omprof_pp_0.023.npy',allow_pickle=True).item(); dd=np.load('omprof_des_0.023.npy',allow_pickle=True).item()
def Alog(eps,om): b=1-0.75*eps; W=2*om/b; return W, 3*eps/(4*om*b)*Tfit(W)
for lang in sys.argv[1:] or ['tr','en']:
    l=L[lang]
    fig,ax=plt.subplots(1,3,figsize=(12,3.6))
    ax[0].plot(Lk-4,res,'.',color=GRI,ms=3,label=l['num'])
    ax[0].plot(Lk-4,osc,color=MAVI,lw=1.4,label=l['fit'])
    ax[0].set_xlabel(l['lnk']); ax[0].set_ylabel(l['dlp']); ax[0].legend(frameon=False,fontsize=7,loc='upper right')
    ax[0].text(-0.15,1.02,"(a)",transform=ax[0].transAxes,fontweight='bold')
    W=np.geomspace(0.08,40,300)
    ax[1].semilogx(TR[:,1],TR[:,2],'o',color=MAVI,ms=5,label=l['num'])
    ax[1].semilogx(W,Tfit(W),'-',color=KIR,lw=1.3,label=l['tfit'])
    ax[1].semilogx(W[W>2],np.sqrt(np.pi/2/W[W>2]),'--',color=GRI,lw=1,label=l['asym'])
    ax[1].set_xlabel(l['Om']); ax[1].set_ylabel(l['T']); ax[1].set_ylim(0,1.08); ax[1].legend(frameon=False,fontsize=7.5)
    ax[1].text(-0.15,1.02,"(b)",transform=ax[1].transAxes,fontweight='bold')
    e=np.linspace(0,0.35,100)
    ax[2].axhspan(0.9649-0.0042-1,0.9649+0.0042-1,color=YES,alpha=0.25,label=l['nsband'])
    ax[2].plot(e,-6*e/(4-3*e),color=KIR,lw=1.3,label=l['tp']); ax[2].plot(Ee,Tt,'o',color=MAVI,ms=5,label=l['num'])
    ax[2].set_xlabel(l['eps']); ax[2].set_ylabel(l['tilt']); ax[2].legend(frameon=False,fontsize=7.5,loc='lower left')
    ax[2].text(-0.15,1.02,"(c)",transform=ax[2].transAxes,fontweight='bold')
    fig.tight_layout(); fig.savefig(f'fig12_{lang}.pdf'); fig.savefig(f'fig12_{lang}.png',dpi=110); plt.close(fig)
    # fig13
    fig,ax=plt.subplots(1,2,figsize=(10,3.8))
    om=np.geomspace(0.3,10,300)
    W0,A0=Alog(0.023,om); _,A1=Alog(0.0203,om); _,A2=Alog(0.0257,om)
    ax[0].fill_between(W0,A1,A2,color=MAVI,alpha=0.25,lw=0); ax[0].loglog(W0,A0,color=MAVI,lw=1.6,label=l['pred'])
    ax[0].axhline(0.032,color=GRI,ls='--',lw=1,label=l['pl']); ax[0].axhline(0.022,color=KIR,ls='--',lw=1,label=l['plb'])
    ax[0].plot([5,10],[0.01,0.01],color=TUR,lw=2.5,label=l['desi'])
    ax[0].set_xlabel(r"$\omega_{\log}$"); ax[0].set_ylabel(l['Alog']); ax[0].legend(frameon=False,fontsize=7.5,loc='lower left'); ax[0].set_ylim(1e-3,0.1)
    ax[0].text(-0.13,1.02,"(a)",transform=ax[0].transAxes,fontweight='bold')
    o1=sorted(o for o in pp if pp[o][0]<1e9); o2=sorted(o for o in dd if dd[o][0]<1e9)
    ax[1].plot(o1,[pp[o][0]-1400.962 for o in o1],'o-',color=MAVI,lw=1.5,label=l['pp'])
    ax[1].plot(o2,[dd[o][0]-1646.869 for o in o2],'^-',color=TUR,lw=1.5,label=l['des'])
    ax[1].axhline(0,color=GRI,lw=0.6)
    ax[1].axhline(1394.827-1400.962,color=MAVI,ls=':',lw=1); ax[1].axhline(1638.388-1646.869,color=TUR,ls=':',lw=1)
    ax[1].set_xlabel(l['om']); ax[1].set_ylabel(l['dchi']); ax[1].legend(frameon=False,fontsize=8)
    ax[1].text(-0.13,1.02,"(b)",transform=ax[1].transAxes,fontweight='bold')
    fig.tight_layout(); fig.savefig(f'fig13_{lang}.pdf'); fig.savefig(f'fig13_{lang}.png',dpi=110); plt.close(fig)
for o in (0.5,0.7,1,1.5,2,3,4): W,A=Alog(0.023,o); print(o, round(W,3), round(A,4))
print('eps from ns', 4*0.0351/(6+3*0.0351), 4*(0.0351+0.0042)/(6+3*(0.0351+0.0042)), 4*(0.0351-0.0042)/(6+3*(0.0351-0.0042)))
