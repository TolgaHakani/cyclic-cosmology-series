import numpy as np, matplotlib, warnings; matplotlib.use('Agg'); warnings.filterwarnings('ignore')
import matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10})
C=['#257de0','#f47230','#00b894']
o=np.load('tasarim_sonuc.npy',allow_pickle=True).item()
L={'en':dict(a='(a) design information through quantum noise',N='number of independent modes $N$',I='$I(\\theta;U)$ [bits]',ex='exact (numerical)',asy='asymptotic (Clarke–Barron)',
            b='(b) quantum design resolution vs. tuning windows',r='relative resolution of spectral amplitude',res='$\\sqrt{2/N}$ (1σ)',
            q='life-permitting window of $Q$ (factor 100)',pl='Planck, $\\ell_{\\max}\\simeq2500$',ss='future 3D surveys'),
   'tr':dict(a='(a) kuantum gürültüsü içinden tasarım bilgisi',N='bağımsız mod sayısı $N$',I='$I(\\theta;U)$ [bit]',ex='kesin (sayısal)',asy='asimptotik (Clarke–Barron)',
            b='(b) kuantum tasarım çözünürlüğü ve ayar pencereleri',r='spektral genliğin göreli çözünürlüğü',res='$\\sqrt{2/N}$ (1σ)',
            q='$Q$ için yaşama izin veren pencere (100 kat)',pl='Planck, $\\ell_{\\max}\\simeq2500$',ss='gelecek 3B taramalar')}
mi=np.array(o['mi'])
for lang in ('en','tr'):
    T=L[lang]; fig,ax=plt.subplots(1,2,figsize=(10.5,3.9))
    NN=np.logspace(1,5.2,100); D=2*np.log(100)
    ax[0].plot(NN,0.5*np.log2(NN/(2*np.pi*np.e))+np.log2(D*np.sqrt(0.5)),color=C[0],lw=1.8,label=T['asy'])
    ax[0].plot(mi[:,0],mi[:,1],'o',color=C[1],ms=6,label=T['ex'])
    ax[0].set_xscale('log'); ax[0].set_xlabel(T['N']); ax[0].set_ylabel(T['I']); ax[0].set_title(T['a'],fontsize=10); ax[0].legend(frameon=False,fontsize=9)
    N=np.logspace(1,10,200); ax[1].plot(N,np.sqrt(2/N),color=C[0],lw=1.8,label=T['res'])
    ax[1].axhspan(4.6,9.2,color=C[2],alpha=0.25,lw=0); ax[1].text(15,5.5,T['q'],fontsize=8.5,color='0.2')
    for n,lab,c in [(6.25e6,T['pl'],'0.3'),(1e9,T['ss'],'0.3')]:
        ax[1].axvline(n,color=c,ls=':',lw=0.9); ax[1].text(n*1.3,2e-2 if n<1e8 else 2e-3,lab,fontsize=8,rotation=90,color='0.3')
    ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_ylim(1e-5,30); ax[1].set_xlabel(T['N']); ax[1].set_ylabel(T['r']); ax[1].set_title(T['b'],fontsize=10); ax[1].legend(frameon=False,fontsize=9,loc='lower left')
    for A in ax:
        for s in ('top','right'): A.spines[s].set_visible(False)
    plt.tight_layout(); plt.savefig('fig_tas_%s.pdf'%lang); plt.close()
print('ok')
