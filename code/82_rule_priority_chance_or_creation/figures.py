from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import csv
from matplotlib.ticker import FuncFormatter
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8194a1','text.color':'#132f44','axes.labelcolor':'#132f44','axes.titleweight':'bold','axes.titlesize':11,'pdf.fonttype':42})
blue='#19546f';gold='#bb4a26';green='#0a796e'
data=list(csv.DictReader(open('inverse.csv')))
for lang in ['TR','EN']:
    def L(a,b):return a if lang=='TR' else b
    def num(x):return str(x).replace('.',L(',','.'))
    def save(fig,name):
        fig.savefig(name+lang+'.pdf',metadata={'CreationDate':None,'ModDate':None})
        plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(8,2.88))
    theta=np.linspace(0,2*np.pi,500)
    for ax,n in zip(axs,[0,2,8]):
        ax.plot(np.cos(theta),np.sin(theta),c='#b4c0c9',ls='--',lw=1)
        ax.fill(.6**n*np.cos(theta),np.sin(theta),color='#d2ebe8',ec=green,lw=1.6)
        ax.plot([0,0],[-1,1],c=blue,lw=1.7)
        ax.scatter([0,0],[.75,-.75],c=gold,s=28,zorder=5)
        ax.set_aspect('equal');ax.set_xlim(-1.13,1.13);ax.set_ylim(-1.1,1.1)
        ax.set_xticks([-1,0,1]);ax.set_yticks([-1,0,1]);ax.set_xlabel('x',labelpad=-4)
        ax.set_ylabel('z',rotation=0,labelpad=-1)
        ax.set_title('n = '+str(n))
    fig.tight_layout(pad=.6)
    save(fig,'memory')
    fig,axs=plt.subplots(1,2,figsize=(8.25,3.5))
    for j,ax in enumerate(axs):
        for s,col,m in [(1,blue,'o'),(3,green,'s'),(9,gold,'^')]:
            rows=[r for r in data if float(r['s'])==s]
            y=[abs(float(r['holdout'])) if j==0 else 100*(1-float(r['beta_fit'])/.1) for r in rows]
            ax.plot(range(4),y,marker=m,c=col,label='s = '+str(s),lw=1.8)
        ax.set_xticks(range(4),[1,2,5,10]);ax.set_xlabel(L('Geometri, r','Geometry, r'))
        ax.grid(axis='y',color='#dbe3e5',lw=.65)
        if j==0:
            ax.set_yscale('log')
            ax.set_title(L('Üçüncü kipte mutlak bağıl hata','Absolute relative error in third mode'))
            ax.set_ylabel(r'$|E_2|$')
            ax.set_ylim(1e-8,4e-4)
        else:
            ax.set_title(L('Aktarım hızındaki eksik tahmin','Underestimation of transfer rate'))
            ax.set_ylabel(r'$100(1-\widehat{\beta}/\beta)$   (%)')
            ax.set_ylim(0,32)
    fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False)
    fig.tight_layout(rect=[0,.095,1,1])
    save(fig,'inverse')
