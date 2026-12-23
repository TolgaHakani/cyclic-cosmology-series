from report import here,get,series,times,at
import numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter,MultipleLocator
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'font.family':'DejaVu Sans','axes.labelcolor':'#15344a','xtick.color':'#36556a','ytick.color':'#36556a','axes.edgecolor':'#a2b4be'})
teal='#006c70';navy='#213f60';red='#ac4627'
def fmt(x,_):
 return ('%g'%x).replace('.',',')
def panel(ax):
 ax.yaxis.set_major_formatter(FuncFormatter(fmt));ax.xaxis.set_major_formatter(FuncFormatter(fmt))
 ax.grid(axis='y',alpha=.35,color='#a9b8bf');ax.tick_params(length=3)
x=series('x768')
fig,(a,b)=plt.subplots(2,1,figsize=(7.7,3.95),sharex=True,constrained_layout=True,height_ratios=(1.22,1))
for ax in (a,b):panel(ax);ax.set_xlim(0,340);ax.set_xticks([0,50,100,150,200,250,300,340])
a.plot(x['t'],x['bratio'],color=navy,lw=2)
a.set(ylabel='Dış ölçek  a/a₀',ylim=(.941,1.011))
b.plot(x['t'],x['area']/x['area'][0],color=teal,lw=1.45);b.axhline(1,ls='--',lw=.8,color=navy)
b.set(xlabel='Model zamanı  t',ylabel='İç alan  A/A₀');b.yaxis.set_major_locator(MultipleLocator(.005))
for i,u in times(x):
 t=at(x['t'],i,u);h=at(x['bratio'],i,u)
 for ax in (a,b):ax.axvline(t,ls=':',color='#708897',lw=1)
 a.plot(t,h,'o',ms=5,color=red)
 a.annotate(('Dip  ' if x['H'][i]<0 else 'Tepe  ')+('%.2f'%t).replace('.',','),(t,h),xytext=(0,10) if x['H'][i]<0 else (-10,-21),textcoords='offset points',ha='center',color=red,fontsize=9)
fig.savefig(here/'olcek.pdf');plt.close(fig)
fig,(a,b)=plt.subplots(1,2,figsize=(7.7,2.72),constrained_layout=True)
for ax,tag,t0,end0,end,title in [(a,'front',0,.1265,.14,'Yerel farkın tümü L bileşeninde'),(b,'tight',0.,4.891,5.,'Yerel fark ikiye bölündüğünde')]:
 p=get('fdata/'+tag)
 panel(ax);ax.set_ylim(0,1.2);ax.set_xlim(0,end);ax.set_title(title,color=navy,fontsize=10,pad=8)
 ax.axhline(1,lw=.9,color=red,ls='--')
 ax.axvline(end0,lw=.8,color=red,ls=':')
 cut=p['t']<=end0+.00001
 ax.plot(p['t'][cut],p['max_qL'][cut],color=teal,lw=2)
 ax.set_xlabel('Model zamanı  t')
 ax.text(.07,.92,'İlk ihlal  '+str(end0).replace('.',','),color=red,transform=ax.transAxes,fontsize=9)
a.set_xticks([0,.03,.06,.09,.12]);a.set_ylabel('Akı oranının en büyük değeri')
fig.savefig(here/'aki.pdf');plt.close(fig)

