import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from gelecek import history, events
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10})
C=['#257de0','#f47230','#00b894','#f2a600']
pp=np.load('allprof_pp.npy',allow_pickle=True).item(); de=np.load('allprof_des.npy',allow_pickle=True).item()
L={'en':dict(t='time from today [Gyr]',q='deceleration parameter $q$',today='today',acc='$q<0$: accelerating',
   a='(a) acceleration history and future',b='(b) first halt (profile best fits)',e='oscillation amplitude $\\varepsilon$',
   h='first halt [Gyr from today]',nh='no halt',c1='Pantheon+ best fit, $\\varepsilon=0.10$',c2='DES, $\\varepsilon=0.65$',c3='DES, $\\varepsilon=1.0$',c4='Pantheon+, $\\varepsilon=1.0$',
   pa='(a) posterior of $\\varepsilon$',pb='(b) time of first halt, if any',dens='posterior density',uni='uniform $\\omega$',lg='log-uniform $\\omega$',
   frac='DES, log-uniform $\\omega$: P(halt) = 0.13',cnt='fraction of samples'),
   'tr':dict(t='bugünden itibaren zaman [Gyr]',q='yavaşlama parametresi $q$',today='bugün',acc='$q<0$: hızlanma',
   a='(a) hızlanmanın geçmişi ve geleceği',b='(b) ilk durma (profil en iyi uyumları)',e='salınım genliği $\\varepsilon$',
   h='ilk durma [bugünden Gyr]',nh='durma yok',c1='Pantheon+ en iyi uyum, $\\varepsilon=0.10$',c2='DES, $\\varepsilon=0.65$',c3='DES, $\\varepsilon=1.0$',c4='Pantheon+, $\\varepsilon=1.0$',
   pa='(a) $\\varepsilon$ sonsal dağılımı',pb='(b) varsa ilk durma zamanı',dens='sonsal yoğunluk',uni='düzgün $\\omega$',lg='log-düzgün $\\omega$',
   frac='DES, log-düzgün $\\omega$: P(durma) = 0,13',cnt='örnek oranı')}
R1=np.load('chains.npy',allow_pickle=True); R2=np.load('chains_logom4.npy',allow_pickle=True)
def eps(R,ds): return np.concatenate([o[len(o)//4:,3] for d,s,o,a in R if d==ds])
hl=np.load('postlog_des.npy',allow_pickle=True).item()['halt']
for lang in ('en','tr'):
    T=L[lang]
    fig,ax=plt.subplots(1,2,figsize=(10.5,4.2))
    for th,l,c in [(pp[0.1][1],T['c1'],'0.4'),(de[0.65][1],T['c2'],C[0]),(de[1.0][1],T['c3'],C[1]),(pp[1.0][1],T['c4'],C[2])]:
        x,a,q,t,w=history(th,lnamax=6); m=(t>-12)&(t<70); ax[0].plot(t[m],q[m],color=c,lw=1.8,label=l)
    ax[0].axhline(0,color='0.6',lw=0.7); ax[0].axvline(0,color='0.6',lw=0.7,ls=':')
    ax[0].text(0.8,0.5,T['today'],fontsize=9,color='0.4'); ax[0].text(68,-0.09,T['acc'],fontsize=9,color='0.4',ha='right')
    ax[0].set_xlabel(T['t']); ax[0].set_ylabel(T['q']); ax[0].set_ylim(-1.05,0.6); ax[0].set_title(T['a'],fontsize=10)
    ax[0].legend(frameon=False,fontsize=8,loc='lower center',bbox_to_anchor=(0.5,-0.42),ncol=2)
    for P,lab,c in [(pp,'Pantheon+',C[2]),(de,'DES-SN5YR',C[1])]:
        E=[];Tt=[]
        for e in sorted(P):
            q0,ev,tm=events(P[e][1]); fut=[tt for xx,tt,k in ev if tt>0 and k=='acc_end']
            if fut: E.append(e);Tt.append(fut[0])
        ax[1].plot(E,Tt,'-o',color=c,lw=1.8,ms=4,label=lab)
    ax[1].axvline(2/3,color='0.5',ls='--',lw=0.9); ax[1].text(0.69,54,'$\\varepsilon=2/3$',fontsize=9,color='0.3')
    ax[1].axvspan(0,0.6,color='0.92',zorder=0); ax[1].text(0.3,30,T['nh'],ha='center',fontsize=9,color='0.3')
    ax[1].set_xlim(0,1.35); ax[1].set_ylim(0,58); ax[1].set_xlabel(T['e']); ax[1].set_ylabel(T['h']); ax[1].set_title(T['b'],fontsize=10)
    ax[1].legend(frameon=False,fontsize=8,loc='lower center',bbox_to_anchor=(0.5,-0.42),ncol=2)
    for A in ax:
        for s in ('top','right'): A.spines[s].set_visible(False)
    plt.tight_layout(); plt.savefig('/home/claude/m6/fig1_%s.pdf'%lang); plt.close()
    fig,ax=plt.subplots(1,2,figsize=(10.5,3.9))
    bins=np.linspace(0,4/3,41)
    for R,ds,lab,c,ls in [(R1,'pp','Pantheon+, '+T['uni'],C[2],'-'),(R1,'des','DES, '+T['uni'],C[1],'-'),(R2,'pp','Pantheon+, '+T['lg'],C[2],'--'),(R2,'des','DES, '+T['lg'],C[1],'--')]:
        ax[0].hist(eps(R,ds),bins=bins,density=True,histtype='step',lw=1.8,color=c,ls=ls,label=lab)
    ax[0].axvline(2/3,color='0.5',ls='--',lw=0.9); ax[0].text(0.69,ax[0].get_ylim()[1]*0.9,'$\\varepsilon=2/3$',fontsize=9,color='0.3')
    ax[0].set_xlabel(T['e']); ax[0].set_ylabel(T['dens']); ax[0].set_title(T['pa'],fontsize=10); ax[0].legend(frameon=False,fontsize=8)
    h=hl[np.isfinite(hl)]
    ax[1].hist(h,bins=np.arange(0,56,3),weights=np.ones_like(h)/len(hl),color=C[1],alpha=0.85,rwidth=0.9)
    ax[1].set_xlabel(T['h']); ax[1].set_ylabel(T['cnt']); ax[1].set_title(T['pb'],fontsize=10)
    ax[1].text(0.97,0.92,T['frac'],transform=ax[1].transAxes,ha='right',fontsize=9)
    for A in ax:
        for s in ('top','right'): A.spines[s].set_visible(False)
    plt.tight_layout(); plt.savefig('/home/claude/m6/fig2_%s.pdf'%lang); plt.close()
print('ok')
