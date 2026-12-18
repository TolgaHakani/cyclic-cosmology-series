from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent/'out'
fig,axs=plt.subplots(2,1,figsize=(7,4.45),sharex=True,layout='constrained')
for r,color in zip([1,2,5,10],['#075857','#289685','#c18945','#853b51']):
    t,a,q,v,y,env,I=np.loadtxt(p/f'trace_r{r}.csv',delimiter=',',skiprows=1).T
    if r==10:
        axs[0].plot(a,q,color='#235070',lw=.95)
        for sign in [-1,1]:axs[0].plot(a,sign*a**(-1.5),'--',color='#a05136',lw=1.1)
    axs[1].plot(a,(q-y)/env*1e7,lw=.9,color=color,label=f'r = {r}')
for ax in axs:
    ax.grid(alpha=.15);ax.spines[['top','right']].set_visible(False);ax.set_xlim(1,2)
axs[0].set_ylabel('Q  (r = 10)')
axs[1].set_ylabel(r'$10^7 (Q-Q_{WKB})/A_{WKB}$');axs[1].set_xlabel(r'$R/R_i$')
axs[1].legend(ncol=4,fontsize=8,loc='upper left')
fig.savefig(p/'wkb.pdf',metadata={'CreationDate':None})

# Turkish proof shares the numerical arrays and uses decimal commas.
from matplotlib.ticker import FuncFormatter
def comma(value, pos):
    return f'{value:g}'.replace('.', ',').replace('-', '−')
for ax in axs:
    ax.yaxis.set_major_formatter(FuncFormatter(comma))
axs[1].xaxis.set_major_formatter(FuncFormatter(comma))
fig.savefig(p/'wkb_TR.pdf',metadata={'CreationDate':None})
