import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter
nav='#16364C'; teal='#007C78'; gold='#B06325'
mpl.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9DB3B9','text.color':nav,'xtick.color':nav,'ytick.color':nav,'axes.labelcolor':nav,'pdf.fonttype':42})
d=np.genfromtxt('tarama_ic.csv',delimiter=',',names=True)
u=np.genfromtxt('kipler.csv',delimiter=',',names=True)
fig,ax=plt.subplots(1,2,figsize=(9.15,2.92),layout='constrained')
fmt=FuncFormatter(lambda n,i:('%g'%n).replace('.',',').replace('-','−'))
for a in ax:
    a.grid(axis='y',color='#D9E4E5',linewidth=.7);a.set_axisbelow(True)
    a.yaxis.set_major_formatter(fmt); a.xaxis.set_major_formatter(fmt)
a=ax[0]
v=d[d['delta']==.025]
a.plot(v['eps'],v['l0'],color=teal,linewidth=2.2,marker='o',markersize=5)
a.set_xlabel(r'Dış ölçeğin değişim parametresi  $\varepsilon$')
a.set_xticks([0,.05,.10,.15,.20]);a.set_yticks([0,.03,.06,.09,.12,.15])
a.set_title(r'En düşük $\lambda$  ·  $\delta = 0{,}025$',loc='left',fontweight='bold',fontsize=11)
a.scatter([.2],[v['l0'][-2]],s=60,c=gold,zorder=3)
a.annotate('0,10423',(.2,v['l0'][-2]),(-16,6),textcoords='offset points',ha='right',color=gold,weight='bold')
a=ax[1]; k=u['mode'][:3]; t=np.linspace(0,1,300)
a.axhline(0,color='#94A7AA',lw=.85)
for i,c in zip([0,1,2],[teal,gold,nav]):
    a.plot(t,u['shape'][i]*np.cos(2*np.pi*t),label='Kip %d'%i,color=c,lw=2.2,ls=['-','--',':'][i])
a.set_ylim(-1.36,1.76);a.set_yticks([-1.2,-.6,0,.6,1.2]);a.set_xticks([0,.25,.5,.75,1]);a.legend(ncols=3,loc='upper center',fontsize=9,frameon=False)
a.set_xlabel(r'Her kipin kendi dönemi içinde  $t/T_n$')
a.set_title(r'Biçim değişimi  $\Delta\ln(C_{\max}/L)/\alpha$',loc='left',fontweight='bold',fontsize=11)
fig.savefig('kipgrafik.pdf')
