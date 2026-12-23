"""Beşinci, sekizinci ve dokuzuncu hesap arşivlerinden makale şekillerini üretir."""
from pathlib import Path
from verifyarc import files
import io,csv,zipfile,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as pl
from matplotlib.ticker import FuncFormatter
root=Path(__file__).resolve().parent
zz=list(files())
def read(i,part):
 with zipfile.ZipFile(zz[i-1]) as fo:
  return fo.read(next(t for t in fo.namelist() if t.endswith('/'+part)))
def data(i,part):
 return list(csv.DictReader(read(i,part).decode().splitlines()))
def xy(q,key):
 return np.array([float(r[key]) for r in q])
def series(name):
 d=np.load(io.BytesIO(read(9,'h96f_32/audit/'+name+'.npz')))
 return d['t'],d['S']
teal='#006e72'; navy='#18334c'; red='#b34623'; grey='#607389'
pl.rcParams.update({'font.size':9,'axes.labelcolor':navy,'axes.titlecolor':navy,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.edgecolor':'#93a6ae','axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','pdf.fonttype':42,'lines.linewidth':1.55,'axes.titlepad':7,'legend.frameon':False,'legend.fontsize':8.3,'axes.axisbelow':True})
def pair(t1,t2):
 fig,ax=pl.subplots(ncols=2,figsize=(6.72,2.47),layout='constrained')
 for a,ti in zip(ax,[t1,t2]):
  a.grid(axis='y',color='#dce4e7',lw=.55)
  a.tick_params(length=2.6)
  a.set_title(ti,loc='left',fontsize=9.3)
  for o in (a.xaxis,a.yaxis):o.set_major_formatter(FuncFormatter(lambda x,i:('%g'%x).replace('.',',')))
 return ax
def save(n):
 pl.savefig(root/('sekil%d.pdf'%n),metadata={'CreationDate':None});pl.close()
a,b=pair('A   İç yüzeyin alanı','B   İç enerjinin değişimi')
for k,label,color,ls in [(0,'Sabit dış ölçek',red,'--'),(1,'Genişleyen dal',teal,'-')]:
 q=data(5,'h96_flow/plot_24_1_0.05_%d.csv'%k)
 t=xy(q,'time_over_T')
 for p,c in [(a,'area_ratio'),(b,'E_over_E0')]:
  p.plot(t,xy(q,c),ls,color=color,label=label);p.set_xlim(0,5);p.set_xlabel(r'$t/T_1$')
a.set_ylabel(r'$\mathcal{A}$');b.set_ylabel(r'$E/E_0$');a.legend(loc='upper left',borderaxespad=0)
b.set_ylim(0,1.13);b.axhline(3.02218/5.57468,c=grey,lw=.85,ls=':');b.text(2.65,.59,'Eyer enerjisi',color=grey,fontsize=8.2)
save(1)
a,b=pair('A   İki düşük frekans','B   Üstel büyüme hızı')
q=data(8,'h96d_static/branch.csv')
s=xy(q,'s');m=s<.75235
for c,f,lab,col,ls in [('omega_low',1,r'$\omega_0$',navy,'-'),('omega_low',2,r'$2\omega_0$',red,'--'),('omega_1',1,r'$\omega_1$',teal,'-')]:
 a.plot(s[m],f*xy(q,c)[m],ls,c=col,label=lab)
a.axvline(.509433,c=grey,ls=':',lw=1);a.legend(ncol=3,loc='lower left',columnspacing=.8,handlelength=1.5,borderaxespad=.05);a.set_ylim(0,.074);a.set_xlim(.2,.76);a.set_xticks([.2,.35,.5,.65,.75])
b.plot(s,xy(q,'sigma'),color=red);b.axvline(.752351,c=grey,ls=':',lw=1)
b.text(.7,.78*max(xy(q,'sigma')),'0,75235',ha='right',color=grey,fontsize=8.1);b.set_xlim(.2,1.25);b.set_ylabel(r'$\sigma$')
for p in (a,b):p.set_xlabel(r'$s$')
save(2)
a,b=pair('A   Aynı başlangıç normunda iki faz','B   Konum sınırından çıkış sayısı')
for name,lab,col,ls in [('k32',r'$\varphi=0$',red,'-'),('k32matched',r'$\varphi=\pi$',teal,'--')]:
 t,v=series(name);a.plot(t[1:].reshape(-1,96).mean(1),v[1:].reshape(-1,96).max(1),ls,c=col,label=lab,lw=1.3)
a.set(xlim=(0,1200),ylim=(0,9.5),xlabel=r'$t/T_+$',ylabel=r'$\max\, S$');a.set_xticks(np.arange(5)*300);a.legend(loc='upper left')
q=data(9,'h96f_32/threshold_curve.csv')
for n,col,ms in [('k32',red,'o-'),('alt12',navy,'s--')]:
 r=[v for v in q if v['name']==n];b.plot(xy(r,'R'),xy(r,'exits'),ms,c=col,label=n[-2:]+' iç kip',ms=3.4)
b.set_xlabel('Seçilen yarıçap');b.legend();save(3)
a,b=pair('A   Yavaş faz 0','B   Yavaş faz π')
for p,j,v1 in [(a,'0',390),(b,'1',422)]:
 for num,col,ls in zip(range(v1,v1+3),[navy,red,teal],[':','-','--']):
  t,v=series('z'+j+'_%05d'%(num*10))
  p.plot(t,np.maximum.accumulate(v),ls,color=col,label='ξ = 0,%05d'%num,lw=1.55)
 p.axhline(2,c=grey,ls=':',lw=.8);p.set(xlim=(0,1056),ylim=(.6,9.4),xlabel=r'$t/T_+$');p.set_xticks([0,264,528,792,1056]);p.legend(loc='upper left',borderaxespad=.2)
a.set_ylabel('O ana kadarki en büyük S')
save(4)
