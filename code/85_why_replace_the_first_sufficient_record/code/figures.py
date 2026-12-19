from single import out,np,a
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
mpl.rcParams.update({'font.size':9,'pdf.fonttype':42,'text.color':'#1e384b','axes.labelcolor':'#1e384b',
 'xtick.color':'#1e384b','ytick.color':'#1e384b','axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':'#98aeb5','xtick.major.size':3,'ytick.major.size':3})
for lang in ('TR','EN'):
    loc=lambda tr,en: tr if lang=='TR' else en
    fig,ax=plt.subplots(1,2,figsize=(6.55,2.46),width_ratios=[1.5,1],gridspec_kw={'wspace':.31})
    def fmt(x,p=None):return ('%g'%x).replace('.',loc(',','.'))
    d=np.linspace(0,.5,1001)
    for j,z in enumerate(ax):
        z.grid(axis='y',color='#d6e2e4',linewidth=.6)
        z.axvspan(0,16.2,color='#eef3f5',zorder=-2)
        z.yaxis.set_major_formatter(FuncFormatter(fmt))
        z.xaxis.set_major_formatter(FuncFormatter(fmt))
        z.set_xlabel(loc('Eksenler arası açı (°)','Angle between axes (°)'))
        z.set_ylim((-.012,.44) if not j else (-.005,.13))
        z.set_xlim(0,90 if not j else 21.6)
        z.set_xticks([0,15,30,45,60,75,90] if not j else [0,7.2,14.4,21.6])
        z.set_yticks(np.arange(0,.401,.1) if not j else np.arange(0,.121,.04))
        z.plot(180*d,(np.minimum(2*d,.5-a)+np.maximum(2*d-.5-a,0))/2,lw=2.3,c='#007669',label=loc('Üç koşul','Three arms')+r'  $G$')
        z.plot(180*d,np.maximum(0,d-a),lw=1.6,ls=(0,(4,2)),c='#a3441d',label=loc('İki koşul','Two arms')+r'  $\epsilon_*$')
        z.set_title(loc('Tüm açılar','Full range') if not j else loc('Küçük açılar','Small angles'),loc='left',fontsize=9.5,weight='bold')
    ax[0].legend(loc='upper left',frameon=False,fontsize=8.3)
    ax[1].plot([14.4]*2,[0,.08],lw=1.0,c='#3b5563',ls=':')
    ax[1].scatter([14.4]*2,[0,.08],c=['#a3441d','#007669'],s=21,zorder=4)
    ax[1].annotate(loc('0,08','0.08'),(14.4,.08),xytext=(-6,4),textcoords='offset points',ha='right',fontsize=9,weight='bold',color='#007669')
    fig.savefig(out/('angle_'+lang+'.pdf'),bbox_inches='tight',pad_inches=.03,metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
