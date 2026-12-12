import sys, numpy as np, veri_uyumu as V, sn_uyumu as S
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":9.5,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"savefig.dpi":300})
D=np.load('sn_R_0.01.npy',allow_pickle=True).item(); R=D['R']
PS=np.load('sn_prof.npy',allow_pickle=True).item()
B=np.load('uyum_R.npy',allow_pickle=True).item()
DD=np.load('des_R_0.0.npy',allow_pickle=True).item(); DP=np.load('des_prof.npy',allow_pickle=True).item()
TURUNCU='#d08c2f'
# global best of log model = best entry among run profile
logbest=min(D['prof'].values(),key=lambda t:t[0])[1]
smooth=PS[0.5][1]
MAVI,KIRMIZI,GRI,YESIL="#1f4e79","#c0504d","#555555","#4a7c59"
L={'tr':dict(z="Kırmızıya kayma $z$",mu="$\\Delta\\mu$ ($\\Lambda$CDM'ye göre, mag)",w="$w(z)$ (en iyi uyum)",lc="$\\Lambda$CDM",cpl="CPL",
          lb="Log-periyodik (en iyi, $\\varepsilon=%.2f$)",ls="Log-periyodik ($\\varepsilon=0{,}5$)",sn="Pantheon+ (kutulanmış)",
          eps="$\\varepsilon$ (sabit)",dchi="$\\Delta\\chi^2$ (profil)",bao="BAO+BBN+$\\theta_*$",baosn="+ Pantheon+",cplbao="CPL (yalnız BAO)",des="+ DES-SN5YR",desl="Log-periyodik, DES ($\\varepsilon=%.2f$)"),
   'en':dict(z="Redshift $z$",mu="$\\Delta\\mu$ (relative to $\\Lambda$CDM, mag)",w="$w(z)$ (best fit)",lc="$\\Lambda$CDM",cpl="CPL",
          lb="Log-periodic (best, $\\varepsilon=%.2f$)",ls="Log-periodic ($\\varepsilon=0.5$)",sn="Pantheon+ (binned)",
          eps="$\\varepsilon$ (fixed)",dchi="$\\Delta\\chi^2$ (profile)",bao="BAO+BBN+$\\theta_*$",baosn="+ Pantheon+",cplbao="CPL (BAO only)",des="+ DES-SN5YR",desl="Log-periodic, DES ($\\varepsilon=%.2f$)")}
def mu(model,x,z,zh):
    h,omb,omc=x[:3]; _,_,dm,_=V._grids(h,omb,omc,model,tuple(x[3:]))
    return 5*np.log10((1+zh)*np.interp(np.log1p(z),V._X,dm))+25
sn=S.SN(0.01)
def Mbest(model,x):
    r=sn.mb-mu(model,x,sn.zhd,sn.zhel); Cr=sn.Ci@r; return Cr.sum()/sn.s0
for lang in sys.argv[1:] or ['tr','en']:
    l=L[lang]; fig,ax=plt.subplots(1,3,figsize=(12,3.6))
    zz=np.geomspace(0.012,2.3,300)
    m0=mu('lcdm',R['lcdm'],zz,zz)+Mbest('lcdm',R['lcdm'])
    res=sn.mb-(mu('lcdm',R['lcdm'],sn.zhd,sn.zhel)+Mbest('lcdm',R['lcdm']))
    edges=np.geomspace(0.01,2.3,16); err=np.sqrt(np.diag(np.linalg.inv(sn.Ci)))
    for a,b in zip(edges[:-1],edges[1:]):
        s=(sn.zhd>a)&(sn.zhd<=b)
        if s.sum()<3: continue
        wgt=1/err[s]**2; ax[0].errorbar(np.sqrt(a*b),np.sum(res[s]*wgt)/wgt.sum(),yerr=1/np.sqrt(wgt.sum()),fmt='o',color=GRI,ms=4)
    ax[0].errorbar([],[],fmt='o',color=GRI,ms=4,label=l['sn'])
    for m,x,c,ls,lab in (('cpl',R['cpl'],KIRMIZI,'--',l['cpl']),('log',logbest,MAVI,'-',l['lb']%logbest[3]),('log',smooth,YESIL,'-.',l['ls'])):
        ax[0].plot(zz,mu(m,x,zz,zz)+Mbest(m,x)-m0,color=c,ls=ls,lw=1.6,label=lab)
    ax[0].axhline(0,color='k',lw=0.6); ax[0].set_xscale('log'); ax[0].set_xlabel(l['z']); ax[0].set_ylabel(l['mu']); ax[0].set_ylim(-0.12,0.12)
    ax[0].legend(frameon=False,fontsize=6.5,loc='lower left'); ax[0].text(-0.15,1.02,"(a)",transform=ax[0].transAxes,fontweight='bold')
    z2=np.linspace(0,2.3,300); a=1/(1+z2)
    ax[1].fill_between(z2,-2.2,-1,color=KIRMIZI,alpha=0.07)
    w0b,wab=B['R']['cpl'][3:]; ax[1].plot(z2,w0b+wab*(1-a),color=KIRMIZI,ls=':',lw=1.0,alpha=0.6,label=l['cplbao'])
    w0,wa=R['cpl'][3:]; ax[1].plot(z2,w0+wa*(1-a),color=KIRMIZI,ls='--',lw=1.8,label=l['cpl'])
    for x,c,ls,lab in ((logbest,MAVI,'-',l['lb']%logbest[3]),(smooth,YESIL,'-.',l['ls'])):
        e,o,p=x[3:]; ax[1].plot(z2,-1+e*np.sin(o*np.log(a)+p)**2,color=c,ls=ls,lw=1.6,label=lab)
    xd=DD['R']['log']; e,o,p=xd[3:]; ax[1].plot(z2,-1+e*np.sin(o*np.log(a)+p)**2,color=TURUNCU,ls='--',lw=1.3,label=l['desl']%e)
    ax[1].axhline(-1,color=GRI,ls=':',lw=1,label=l['lc'])
    ax[1].set_xlabel(l['z']); ax[1].set_ylabel(l['w']); ax[1].set_ylim(-2.2,0.1); ax[1].legend(frameon=False,fontsize=6.5,loc='lower left')
    ax[1].text(-0.15,1.02,"(b)",transform=ax[1].transAxes,fontweight='bold')
    ee=[0]+sorted(PS); cc=np.array([D['chi']['lcdm']]+[PS[k][0] for k in sorted(PS)]); cmin=min(cc.min(),D['chi']['log'],min(t[0] for t in D['prof'].values()))
    ax[2].plot(ee,cc-cmin,'o-',color=MAVI,lw=1.8,label=l['baosn'].replace('+ ','+ ')+'')
    ed=[0]+sorted(DP); cd=np.array([DD['chi']['lcdm']]+[DP[k][0] for k in sorted(DP)]); cdm=min(cd.min(),DD['chi']['log'])
    ax[2].plot(ed,cd-cdm,'^-',color=TURUNCU,lw=1.6,label=l['des'])
    eb=[0]+sorted(B['prof']); cb=np.array([B['chi']['lcdm']]+[B['prof'][k][0] for k in sorted(B['prof'])])
    ax[2].plot(eb,cb-cb.min(),'s--',color=GRI,lw=1.2,mfc='white',label=l['bao']+" ($\\varepsilon\\leq$)")
    ax[2].axvline(4/3,color=KIRMIZI,ls=':',lw=1); ax[2].axhline(1,color=GRI,lw=0.5,ls=':'); ax[2].axhline(4,color=GRI,lw=0.5,ls=':')
    ax[2].set_xlabel(l['eps']); ax[2].set_ylabel(l['dchi']); ax[2].legend(frameon=False,fontsize=7)
    ax[2].text(-0.15,1.02,"(c)",transform=ax[2].transAxes,fontweight='bold')
    fig.tight_layout(); fig.savefig(f'fig11_{lang}.pdf'); fig.savefig(f'fig11_{lang}.png',dpi=110); plt.close(fig)
print('ok', logbest)
