import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from profil import Model,tune,limit
fig,axs=plt.subplots(1,2,figsize=(9,3.3),gridspec_kw={'width_ratios':[.83,1.5]})
for ax in axs:
 ax.set_axisbelow(True);ax.grid(color='#e6edf1',linewidth=.8)
 ax.spines[['top','right']].set_visible(False)
 ax.spines[['left','bottom']].set_color('#8ba6b3')
 ax.tick_params(labelsize=9,colors='#304f62')
 for a in (ax.xaxis,ax.yaxis):a.set_major_formatter(FuncFormatter(lambda x,p:('%g'%x).replace('.',',')))
ax=axs[0]
for i,d in enumerate([0,.025,.05,.08]):
 c=['#143a57','#01796b','#c66216','#884165'][i]
 x=np.linspace(0,np.pi,501)
 ax.plot(x*180/np.pi,np.sin(x)*(1+d*np.sin(x)**2),color=c,lw=1.7)
 r=np.expm1(np.linspace(0,np.log1p(500),65))
 rho=[Model(d,q).turn for q in r]
 axs[1].plot(np.log10(1+r),rho,c=c,label='δ = '+str(d).replace('.',','),lw=1.9)
 if d<.08:axs[1].scatter(np.log10(1+tune(d).r),2/3,color=c,s=34,zorder=4)
ax.set(xlabel='Kutup açısı (derece)',ylabel='Yerel yarıçap / b',xticks=[0,45,90,135,180],xlim=(0,180),ylim=(0,1.14))
ax=axs[1];ax.axhline(2/3,ls='--',color='#445566',lw=1.2)
ax.set(xticks=np.log10([1,2,6,21,101,501]),xlabel='Işınım parametresi  r',ylabel='Çevrim başına tur payı',xlim=(0,2.71),ylim=(.612,.698))
ax.set_xticklabels(['0','1','5','20','100','500'])
ax.text(2.47,.668,'2/3',fontsize=9)
ax.legend(frameon=False,loc='lower right',ncol=2,fontsize=8.5)
fig.tight_layout(pad=.35);fig.savefig('bicim.pdf')
