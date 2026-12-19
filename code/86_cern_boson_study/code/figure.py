"""Plot the two attainable value limits. Run value.py first."""
from fractions import Fraction
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter
D=Path(__file__).resolve().parents[1]/'results'
with (D/'value.csv').open() as file:
    pts=list(csv.DictReader(file))
x,lo,hi=[[float(Fraction(r[k])) for r in pts] for k in ('tv','V_min','V_max')]
ink='#223749'; red='#A44526';teal='#00675F'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.5,'pdf.fonttype':42,
    'axes.edgecolor':ink,'xtick.color':ink,'ytick.color':ink,'text.color':ink,'axes.labelcolor':ink})
for lang in ['TR','EN']:
    tr=lang=='TR'
    fig,ax=plt.subplots(figsize=(6.05,2.60))
    fig.subplots_adjust(left=.14,right=.969,bottom=.207,top=.943)
    ax.set_xlim(0,1);ax.set_ylim(.69,1.54)
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',color='#d9e0e4',lw=.65)
    ax.set_axisbelow(True)
    ax.set_xticks([0,1/3,.5,2/3,1],['0','1/3','1/2','2/3','1'])
    ax.set_yticks([.75,1,1.25,1.50]);ax.yaxis.set_major_formatter(FuncFormatter(lambda y,pos:(f'{y:.2f}'.replace('.',',') if tr else f'{y:.2f}')))
    ax.fill_between(x,lo,hi,color='#e4f2f0')
    ax.plot(x,hi,lw=1.9,color=teal,label='Silinme' if tr else 'Erasure')
    ax.plot(x,lo,lw=1.9,color=red,linestyle=(0,(5,2)),label='Simetrik hata' if tr else 'Symmetric error')
    ax.plot([.5,.5],[.875,1.125],color=ink,linestyle=':',lw=1.25)
    for y,col,sep in [(1.125,teal,9),(.875,red,-13)]:
        ax.scatter([.5],[y],color=col,zorder=5,s=21)
        ax.annotate('9/8' if y>1 else '7/8',(.5,y),xytext=(0,sep),textcoords='offset points',ha='center',fontsize=9)
    ax.set_ylabel('En iyi beklenen getiri' if tr else 'Optimal expected payoff')
    ax.set_xlabel('Toplam değişim uzaklığı  t' if tr else 'Total variation distance  t',labelpad=2)
    ax.legend(loc='upper left',frameon=False,fontsize=9)
    fig.savefig(D/('value_'+lang+'.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'H86','Producer':'Matplotlib'})
    plt.close(fig)
