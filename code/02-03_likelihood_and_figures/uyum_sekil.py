import sys, numpy as np, veri_uyumu as V
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":9.5,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"savefig.dpi":300})
D=np.load('uyum_R.npy',allow_pickle=True).item(); R=D['R']; CH=D['chi']; PR=D['prof']
MAVI,KIRMIZI,GRI,YESIL="#1f4e79","#c0504d","#555555","#4a7c59"
L={'tr':dict(res="$(X-X_{\\Lambda{\\rm CDM}})/\\sigma$",z="Kırmızıya kayma $z$",w="$w(z)$ (en iyi uyum)",lc="$\\Lambda$CDM",cpl="CPL",log="Log-periyodik ($\\varepsilon\\leq1$)",
          emax="$\\varepsilon$ üst sınırı",chi="En küçük $\\chi^2$",dm="$D_M/r_d$",dh="$D_H/r_d$",dv="$D_V/r_d$",bound="Teorem 1: $\\varepsilon<4/3$"),
   'en':dict(res="$(X-X_{\\Lambda{\\rm CDM}})/\\sigma$",z="Redshift $z$",w="$w(z)$ (best fit)",lc="$\\Lambda$CDM",cpl="CPL",log="Log-periodic ($\\varepsilon\\leq1$)",
          emax="Upper bound on $\\varepsilon$",chi="Minimum $\\chi^2$",dm="$D_M/r_d$",dh="$D_H/r_d$",dv="$D_V/r_d$",bound="Theorem 1: $\\varepsilon<4/3$")}
def pred(model,x):
    h,omb,omc=x[:3]; p=tuple(x[3:])
    z,Ez,dm,rsg=V._grids(h,omb,omc,model,p)
    rd=V.CAL_RD_F*np.interp(np.log1p(V.z_drag(omb,omb+omc)),V._X,rsg)
    DMf=lambda zz:np.interp(np.log1p(zz),V._X,dm)/rd
    DHf=lambda zz:V.C/(100*h)/V.E(zz,h,omb,omc,model,p)/rd
    return DMf,DHf
for lang in sys.argv[1:] or ['tr','en']:
    l=L[lang]
    fig,ax=plt.subplots(1,3,figsize=(12,3.6))
    zz=np.linspace(0.1,2.5,300)
    dm0,dh0=pred('lcdm',R['lcdm'])
    for m,c,ls,lab in (('cpl',KIRMIZI,'--',l['cpl']),('log',MAVI,'-',l['log'])):
        dm,dh=pred(m,R[m])
        ax[0].plot(zz,dm(zz)/dm0(zz)-1,color=c,ls=ls,lw=1.8,label=lab+" "+l['dm'])
        ax[0].plot(zz,dh(zz)/dh0(zz)-1,color=c,ls=ls,lw=1.0,alpha=0.6,label=lab+" "+l['dh'])
    for zq,dmo,sdm,dho,sdh,r in V.ANI:
        ax[0].errorbar(zq,dmo/dm0(zq)-1,yerr=sdm/dm0(zq),fmt='o',color=GRI,ms=4)
        ax[0].errorbar(zq+0.02,dho/dh0(zq)-1,yerr=sdh/dh0(zq),fmt='s',color=GRI,ms=3,mfc='white')
    ax[0].axhline(0,color='k',lw=0.6); ax[0].set_xlabel(l['z']); ax[0].set_ylabel("$X/X_{\\Lambda{\\rm CDM}}-1$")
    ax[0].legend(frameon=False,fontsize=6.5,loc='lower left'); ax[0].text(-0.15,1.02,"(a)",transform=ax[0].transAxes,fontweight='bold')
    a=1/(1+zz)
    w0,wa=R['cpl'][3:]; e,o,p=R['log'][3:]
    ax[1].fill_between(zz,-2.2,-1,color=KIRMIZI,alpha=0.07)
    ax[1].plot(zz,w0+wa*(1-a),color=KIRMIZI,ls='--',lw=1.8,label=l['cpl'])
    ax[1].plot(zz,-1+e*np.sin(o*np.log(a)+p)**2,color=MAVI,lw=1.8,label=l['log'])
    ax[1].axhline(-1,color=GRI,ls=':',lw=1,label=l['lc'])
    ax[1].set_xlabel(l['z']); ax[1].set_ylabel(l['w']); ax[1].set_ylim(-2.2,0.1); ax[1].legend(frameon=False,fontsize=7.5,loc='lower left')
    ax[1].text(-0.15,1.02,"(b)",transform=ax[1].transAxes,fontweight='bold')
    em=sorted(PR); ch=[PR[k][0] for k in em]
    ax[2].plot(em,ch,'o-',color=MAVI,lw=1.8,label=l['log'].split(' (')[0])
    ax[2].axhline(CH['lcdm'],color=GRI,ls=':',label=l['lc']); ax[2].axhline(CH['cpl'],color=KIRMIZI,ls='--',label=l['cpl'])
    ax[2].axvline(4/3,color=YESIL,lw=1,ls='-.',label=l['bound'])
    ax[2].set_xlabel(l['emax']); ax[2].set_ylabel(l['chi']); ax[2].legend(frameon=False,fontsize=7.5)
    ax[2].text(-0.15,1.02,"(c)",transform=ax[2].transAxes,fontweight='bold')
    fig.tight_layout()
    for ext in ('pdf','png'): fig.savefig(f'fig10_{lang}.{ext}',bbox_inches='tight')
    plt.close(fig)
print('ok')
