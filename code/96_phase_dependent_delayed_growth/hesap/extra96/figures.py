"""Figures 5 and 6. Run python figures.py /path/to/IX from extra96 next to tr/ en/."""
import os,sys,numpy as np
os.environ['SOURCE_DATE_EPOCH']='1798005600'
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
root=Path(__file__).resolve().parent
ix=Path(sys.argv[1]).resolve()/'h96f_32/audit'
mpl.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'pdf.fonttype':42,'font.size':8,'axes.labelsize':8,'axes.labelcolor':'#284556','text.color':'#15344a','xtick.color':'#324f63','ytick.color':'#324f63','axes.titlecolor':'#15344a','axes.titleweight':'bold','axes.titlesize':9.5,'axes.axisbelow':True,'axes.grid':True,'grid.color':'#DEE8EB','grid.linewidth':.6,'xtick.major.size':0,'ytick.major.size':0})
c1,c2,c3='#007674','#BA5032','#3B5D77'
for lang in ('tr','en'):
 tr=lang=='tr';dest=root.parent/lang
 def loc(s):return s.replace('.',',') if tr else s
 def tick(x,pos):return loc('%g'%x).replace('-','−')
 def finish(fig,ax,n,handles):
    for a in ax:a.yaxis.set_major_formatter(FuncFormatter(tick))
    fig.legend(handles=handles,ncol=len(handles),frameon=False,loc='lower center',bbox_to_anchor=(.5,.012),handlelength=2.5,fontsize=8.2)
    fig.savefig(dest/('sekil%d.pdf'%n),bbox_inches='tight',pad_inches=.05)
    plt.close(fig)
 fig,axs=plt.subplots(1,2,figsize=(6.32,2.52),gridspec_kw={'left':.07,'right':.98,'wspace':.24,'bottom':.29,'top':.82})
 for a,t,e in zip(axs,[648,1176],['26.43','3.81']):
    z=np.load(root/'density'/('k32_648.npz' if t==648 else 'k32.npz'))
    x=z['chi']/np.pi
    a.set_title(r'$\tau = %d$     '%t+("Hata  %"+loc(e) if tr else 'Error  '+e+'%'),loc='left')
    h3=a.axhline(z['mean']*1e3,color=c3,ls=':',lw=1.15,label='Ortalama' if tr else 'Mean')
    h1,=a.plot(x,z['req']*1e3,lw=1.4,color=c1,label='Gerekli yoğunluk' if tr else 'Required density')
    h2,=a.plot(x,z['projected']*1e3,lw=1.1,color=c2,ls='--',label='En iyi uyum' if tr else 'Best fit')
    a.set_xticks([0,.25,.5,.75,1]);a.xaxis.set_major_formatter(FuncFormatter(tick));a.set_xlim(-.01,1.01); a.set_xlabel(r'$\chi/\pi$')
    if t==648:a.set_ylabel(r'$10^3Y$')
 finish(fig,axs,6,[h1,h2,h3])
 if '--density' in sys.argv:continue
 fig,axs=plt.subplots(1,2,figsize=(6.34,2.58),gridspec_kw={'left':.079,'right':.98,'wspace':.26,'bottom':.29,'top':.82})
 for a,tag,phase in zip(axs,['k32','k32matched'],['0',r'\pi']):
    r=np.load(ix/(tag+'.npz'))
    z=np.load(root/'long64'/('full64_'+tag+'.npz'))
    ext=np.load(root/'time'/(tag+'.npz'))
    assert z['t'][-1]==1200 or '--draft' in sys.argv
    x=np.r_[r['t'][:-1],ext['t']];y=np.maximum.accumulate(np.r_[r['S'][:-1],ext['S']])
    a.set_title(r'$\varphi='+phase+r'$    '+loc('  $M_{2112}=$ '+('9.122' if tag=='k32' else '1.234')),loc='left')
    h1,=a.plot(x,y,color=c1,lw=2.25,label='32 kip' if tr else '32 modes')
    h2,=a.plot(z['t'],np.maximum.accumulate(z['S']),color=c2,lw=1.3,dashes=[3,2],label='64 kipten izdüşüm' if tr else 'Projection from 64 modes')
    a.axvline(1200,color=c3,alpha=.5,lw=.7,ls=':');a.set_xticks([0,522,1200,1800,2112]);a.set_xlim(0,2140)
    if tag=='k32':
       a.set_ylabel(r'$M_{\tau}$');a.set_ylim(.55,9.65);a.set_yticks([1,2,4,6,8,9])
    else:a.set_ylim(.98,1.26);a.set_yticks([1,1.05,1.1,1.15,1.2,1.25])
    a.set_xlabel(r'$\tau=t/T_+$')
 finish(fig,axs,5,[h1,h2])

