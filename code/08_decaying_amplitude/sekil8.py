import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10})
C=['#00b894','#f47230','#257de0']
R=np.load('chains_d.npy',allow_pickle=True); e=0.75*0.023
L={'en':dict(a='(a) decay rate $\\gamma$',g='decay rate $\\gamma$',d='posterior density',lt='late-time data',pl='+ Planck running',
            b='(b) predicted running',al='running $\\alpha_s=dn_s/d\\ln k$',planck='Planck 2018 ($1\\sigma$)',fut='future target $\\sim10^{-3}$'),
   'tr':dict(a='(a) sönüm hızı $\\gamma$',g='sönüm hızı $\\gamma$',d='sonsal yoğunluk',lt='geç zaman verisi',pl='+ Planck koşumu',
            b='(b) öngörülen koşum',al='koşum $\\alpha_s=dn_s/d\\ln k$',planck='Planck 2018 ($1\\sigma$)',fut='gelecek hedef $\\sim10^{-3}$')}
for lang in ('en','tr'):
    T=L[lang]; fig,ax=plt.subplots(1,2,figsize=(10.5,3.9))
    for ds,lab,c in (('pp','Pantheon+',C[0]),('des','DES-SN5YR',C[1])):
        S=np.vstack([o[len(o)//4:] for d,s,o,a in R if d==ds]); g=S[:,6]; a=2*g*e/(1-e)**3
        w=np.exp(-0.5*((a+0.0045)/0.0067)**2)
        ax[0].hist(g,bins=np.linspace(0,1,41),density=True,histtype='step',lw=1.8,color=c,label=lab+', '+T['lt'])
        ax[0].hist(g,bins=np.linspace(0,1,41),weights=w,density=True,histtype='step',lw=1.8,ls='--',color=c,label=lab+' '+T['pl'])
        ax[1].hist(a,bins=np.linspace(0,0.037,38),weights=w,density=True,histtype='step',lw=1.8,ls='--',color=c,label=lab+' '+T['pl'])
        ax[1].hist(a,bins=np.linspace(0,0.037,38),density=True,histtype='step',lw=1.8,color=c,label=lab+', '+T['lt'])
    ax[1].axvspan(-0.0045-0.0067,-0.0045+0.0067,color='0.85',zorder=0,label=T['planck']); ax[1].axvline(1e-3,color='0.4',ls=':',lw=1); ax[1].text(1.3e-3,ax[1].get_ylim()[1]*0.55,T['fut'],fontsize=8,color='0.3')
    ax[1].set_xlim(-0.012,0.037)
    ax[0].set_xlabel(T['g']); ax[0].set_ylabel(T['d']); ax[0].set_title(T['a'],fontsize=10); ax[0].legend(frameon=False,fontsize=7.5)
    ax[1].set_xlabel(T['al']); ax[1].set_ylabel(T['d']); ax[1].set_title(T['b'],fontsize=10); ax[1].legend(frameon=False,fontsize=7.5,loc='upper right')
    for A in ax:
        for s in ('top','right'): A.spines[s].set_visible(False)
    plt.tight_layout(); plt.savefig('fig_sonum_%s.pdf'%lang); plt.close()
print('ok')
