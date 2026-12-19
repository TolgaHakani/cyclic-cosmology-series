from common import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
teal,blue,brick='#00776c','#254970','#ab4b23'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bfcad0','axes.labelcolor':blue,'text.color':'#172f45','xtick.color':blue,'ytick.color':blue})
def fmt(x,_=None):return f'{x:g}'.replace('.',',')
def new():
    f,z=plt.subplots(figsize=(7.2,2.28))
    z.grid(axis='y',lw=.6,color='#d9e2e8')
    z.set_axisbelow(True)
    z.xaxis.set_major_formatter(FuncFormatter(fmt))
    z.yaxis.set_major_formatter(FuncFormatter(fmt))
    return f,z
def savefig(f,name):
    f.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.05,metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)
f,z=new()
k=np.arange(535,812)
for p,col,name in [(p0,blue,'Ayrı faz dizileri'),(prob(r0),teal,'Ortak faz, r = 0,8')]:
    y=binom.pmf(k,N,p)
    z.plot(k,y,color=col,label=name,lw=2)
    z.fill_between(k,0,y,color=col,alpha=.085)
z.set_ylim(0,.0202)
z.set_xlabel('İkinci kaydın olumlu çıktığı dizi sayısı')
z.set_ylabel('Olasılık')
z.axvline(665,color='#657485',ls='--',lw=1)
z.text(661,.0180,'Eşik 665',ha='right',fontsize=8)
z.axvline(718,color=brick,lw=1.35)
z.text(722,.0180,'Deney 718',ha='left',fontsize=8,color=brick)
z.legend(frameon=False,ncol=2,loc='lower center',bbox_to_anchor=(.5,1),fontsize=9)
savefig(f,'phase')
f,z=new()
rows=read('observer')
x=[float(row['floor']) for row in rows]
z.axhline(1,lw=1,color='#505a60',ls='--')
for field,col,name,mark in [('B21',teal,'G / tek kip','o'),('B23',brick,'G / üç kip','s')]:
    z.plot(x,[float(row[field]) for row in rows],color=col,label=name,marker=mark,lw=2,ms=4)
z.set_xlabel('Varsayılan alt sınır  c')
z.set_ylabel('Bayes çarpanı')
z.set_ylim(.72,1.7)
z.set_xlim(-.015,1.)
z.text(.325,1.04,'İki kipte her zaman 1',fontsize=8,color='#36475b')
z.legend(frameon=False,loc='upper right',ncol=2)
savefig(f,'selection')
f,z=new()
a=np.linspace(.3,.999,350)
z.axhline(1,ls='--',color='#657485',lw=1)
z.plot(a,(1-a)/(a*np.log(1/a)),color=blue,lw=2,label='G₂ / düzgün dağılmış kipler')
z.plot(a,-np.log(a)/(1-a),color=brick,lw=2,label='G₃ / Poisson')
z.plot(a,np.ones_like(a),color=teal,lw=1.8,label='G₂ / Poisson (hız 2)')
t=2**(-.1)
z.axvspan(t,1,color='#dae7ed',alpha=.7)
z.annotate('On geçişte yarı koruma',xy=(t,1.06),xytext=(.7,1.5),arrowprops={'arrowstyle':'->','color':blue},fontsize=8)
z.set_xlabel('İkinci kip ve seçilimden gelen alt sınır  a')
z.set_ylabel('Ek kanıtın üst sınırı')
z.set_ylim(.95,2.)
z.set_xlim(.30,1.)
z.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=3,frameon=False,fontsize=8,columnspacing=1.3)
savefig(f,'bounds')
# Third channel accuracy. The band of non-zero gains begins at h.
from third_model import gain, threshold
f,z=new()
v=np.linspace(0.,1.,701)
for ss,col,sty in [(.80,teal,'-'),(.65,blue,'--'),(.40,brick,':')]:
    line=100*gain(.9,ss,ss*v,1)
    z.plot(v,line,sty,label='S = '+fmt(ss),lw=2.5,color=col)
    h=threshold(.9,ss,1)
    if h<1:
        z.axvline(h,ls=':',color=col,lw=1)
        z.text(h-.01,5.75,'h ≈ '+fmt(round(h,3)),ha='right',va='center',color=col,fontsize=8.5)
z.set(xlim=(0,1),ylim=(-.35,7.1),xlabel='Üçüncü kipin ikinciye oranı  V',ylabel='Kazanç (yüzde puanı)')
z.legend(frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.5,1),fontsize=9)
savefig(f,'gain3')
f,z=new()
for model,col,name in [('P',blue,'Poisson'),('D',teal,'Koşullu seçim')]:
    data=[d for d in read('censor3') if d['model']==model and float(d['T_floor'])<=.4]
    x=[float(d['T_floor']) for d in data]
    for key,st,lab in [('corrected_rate','-o','ortak eşik'),('naive_rate','--s','silme')]:
        z.plot(x,[float(d[key]) for d in data],st,lw=1.9,ms=4,color=col,label=name+' • '+lab)
z.set(xlabel='Mutlak algılama sınırı',ylabel='E grubunun kazanma payı',xlim=(-.007,.407),ylim=(.28,.57))
z.set_xticks(np.arange(0,.41,.05))
z.legend(frameon=False,ncol=2,loc='lower center',bbox_to_anchor=(.5,1),fontsize=8.6)
savefig(f,'detect3')
