from tools83 import *
import matplotlib as mpl
mpl.use('Agg')
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'text.color':'#172f47','axes.labelcolor':'#172f47','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#94a3ab','xtick.color':'#354f5e','ytick.color':'#354f5e','axes.titleweight':'bold'})
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
colors=['#007368','#B84C21','#2B538A']
data=list(csv.DictReader(open('simulation.csv')))
for lang in ('TR','EN'):
    def t(a,b):return a if lang=='TR' else b
    def val(x,pos=None):return f'{x:g}'.replace('.',t(',','.'))
    def fmt(ax):
        ax.grid(axis='y',linewidth=.65,color='#dfe6e9')
        ax.set_axisbelow(True)
        ax.xaxis.set_major_formatter(FuncFormatter(val))
        ax.yaxis.set_major_formatter(FuncFormatter(val))
    def save(fig,name):
        fig.savefig(name+lang+'.pdf',bbox_inches='tight',pad_inches=.045,metadata={'CreationDate':None,'ModDate':None})
        plt.close(fig)
    f,axes=plt.subplots(1,2,figsize=(9.2,3.45),gridspec_kw={'wspace':.3})
    ax,ay=axes
    for q in axes:
        fmt(q);q.set_xlim(-.02,1.02);q.set_xlabel(t('Ekseni koruma olasılığı  r','Axis retention probability  r'))
    x=np.linspace(0,1,401)
    for (n,w),col,marker in zip([(n,w) for n,w in groups() if n in (4,13,49)],colors,['o','s','^']):
        label='n = '+str(n)
        ax.plot(x,[moments(w,a)[1] for a in x],lw=2.25,color=col,label=label)
        for row in data:
            if int(row['n'])==n:
                ax.errorbar(float(row['r']),float(row['sampleK']),yerr=2*float(row['se']),marker=marker,color=col,mfc='white',ms=5,capsize=2,linestyle='none')
        ay.plot(x,x**(n-1),color=col,lw=2.25,label=label)
    ax.axhline(3,ls=':',c='#4a5363',lw=1.1)
    ax.set_title(t('A    Dördüncü moment','A    Fourth moment'),loc='left',pad=10)
    ay.set_title(t('B    İlk ve son olay arasındaki iz','B    First-to-last trace'),loc='left',pad=10)
    ax.set_ylabel(r'$K$');ay.set_ylabel(r'$R_2(n-1)$')
    ay.legend(loc='upper left',frameon=False);save(f,'axis')
    f,axes=plt.subplots(1,2,figsize=(9.2,3.05),gridspec_kw={'wspace':.31})
    for q in axes:fmt(q)
    ax,ay=axes
    for count,col in zip([1000,10000,1000000],colors):
        x=np.arange(1,51)
        ax.plot(x,(4*math.sqrt(2*math.log(40)/count)/.8)**(1/x),lw=2,color=col,label='N = '+str(count))
    ax.set_ylabel(t('Yeterli alt eşik','Sufficient threshold'));ax.set_xlabel(t('Geçiş sayısı  ℓ','Number of steps  ℓ'))
    ax.set_ylim(0,1.02);ax.set_xlim(1,50);ax.legend(frameon=False,loc='lower right',fontsize=9)
    ax.set_title(t('A    İki kayıttan okuma','A    Two-record test'),loc='left',pad=10)
    for sig,col in zip([0,.1,.25],colors):
        x=np.arange(1,11)
        y=np.where(x%2==0,.8**8*np.exp(-4*x**2*sig**2),0.)
        ay.plot(x,y,lw=0,marker='o',markeredgecolor='white',color=col,ms=7)
        ay.plot(x[1::2],y[1::2],color=col,label='σ = '+val(sig))
    ay.set_ylim(-.01,.21); ay.set_ylabel(r'$Q_j$');ay.set_xlabel(t('Harmonik  j','Harmonic  j'))
    ay.set_xticks([1,2,4,6,8,10]);ay.legend(frameon=False,ncol=3,loc='upper center',columnspacing=.8,handlelength=1,fontsize=8)
    ay.set_title(t('B    Faz gürültüsü','B    Phase noise'),loc='left',pad=10)
    save(f,'read')
