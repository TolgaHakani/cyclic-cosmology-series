import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
mpl.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#8094A1','axes.titlelocation':'left','axes.titleweight':'bold','axes.titlecolor':'#18394f','text.color':'#18394f','axes.labelcolor':'#18394f','xtick.color':'#365268','ytick.color':'#365268','pdf.fonttype':42})
ink='#153755';blue='#086e78';amber='#ad531c'
def read(name):
    return np.loadtxt(name+'.csv',skiprows=1,delimiter=',').T
def fmt(x,p):return ('%g'%x).replace('.',',')
def style(ax):
    ax.xaxis.set_major_formatter(FuncFormatter(fmt))
    ax.yaxis.set_major_formatter(FuncFormatter(fmt))
    ax.grid(axis='y',color='#dce3e7',lw=.65)
    ax.set_axisbelow(True)
al,tr,m=read('tarama')
fig,ax=plt.subplots(figsize=(8.45,2.45))
style(ax)
ax.fill_between(al,1,m,color='#9fdad3',alpha=.9)
ax.plot(al,m,color=blue,lw=1.7)
for i,l,h,k1,k2,p,v in read('bantlar').T:
    ax.scatter(p,v,color=amber,s=14,zorder=5)
    ax.text(p+.085,v+.02,('%0.4f'%v).replace('.',','),fontsize=9)
ax.set(xlim=(.05,4.57),ylim=(.98,1.66),yticks=[1,1.2,1.4,1.6],xlabel='Bağıl dalga sayısı  k / k₀',ylabel='Genlik çarpanı')
ax.set_xticks([.5,1,1.5,2,2.5,3,3.5,4])
fig.tight_layout(pad=.35)
fig.savefig('bant.pdf')
t,h,lo,hi,E,phi,et=read('geri')
fig,ax=plt.subplots(2,1,figsize=(8.45,3.6),sharex=True)
for a in ax:
    style(a)
    a.axvspan(19.8,21.2,color='#ffe5cd',zorder=-1)
    a.set_xlim(-.25,35.25)
ax[0].plot(t,E,'o-',color=amber,markersize=3,linewidth=1.5)
ax[0].set(ylim=(-.02,.46),yticks=[0,.2,.4],ylabel='Kip enerjisi')
ax[0].annotate('21. dönüşte 0,38805',(21,E[21]),xytext=(23,.34),arrowprops={'arrowstyle':'-','color':amber},fontsize=9)
ax[1].plot(t,hi,'o-',color=blue,markersize=3,linewidth=1.5)
ax[1].set(ylim=(.997,1.106),yticks=[1,1.04,1.08],ylabel='Sonraki en\nbüyük ölçek',xlabel='Minimuma dönüş sayısı  N')
ax[1].annotate('20. dönüşten sonra 1,00779',(20,hi[20]),xytext=(3.4,1.018),arrowprops={'arrowstyle':'-','color':blue},fontsize=9)
fig.tight_layout(pad=.4)
fig.savefig('degisim.pdf')
