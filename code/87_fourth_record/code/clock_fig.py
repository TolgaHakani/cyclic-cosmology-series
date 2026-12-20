"""Draw the two histories, with a left limit and an actual reading at t=4."""
from figures import panel,save,legend,plt,NAVY,JADE,RUST,INK,GRAY,RULE,SIZE,Line2D
from dials import root
from fractions import Fraction
import csv
with (root/'results'/'two_clocks.csv').open() as f:
    dat=[[float(Fraction(v)) for v in row.values()] for row in csv.DictReader(f)]
_,_,ref,A,B=zip(*dat)
for tr in [True,False]:
    fig,ax=plt.subplots(figsize=(15.7/2.54,7.7/2.54))
    fig.subplots_adjust(left=.125,right=.973,top=.829,bottom=.212)
    ax.set(xlim=(5.92,9.08),ylim=(5.82,9.18))
    ax.set_yticks([6,6.5,7,7.5,8,8.5,9],[f'{x:02}:{w:02}' for x in [6,7,8,9] for w in ([0,30] if x<9 else [0])])
    ax.set_xticks([6,7,8,9],['06:00','07:00','08:00','09:00'])
    ax.set_xlabel('Bağımsız referans saati' if tr else 'Independent reference clock')
    ax.set_ylabel('Kadrandaki saat' if tr else 'Displayed time')
    ax.grid(True, color=RULE,lw=.6);ax.set_axisbelow(True)
    for e in ax.spines.values():e.set_visible(False)
    ax.tick_params(length=0,pad=5)
    a,=ax.plot(ref[:2],A[:2],lw=2,color=JADE,label='A   Bir saat geri ayar' if tr else 'A   Set back by one hour')
    ax.plot(ref[2:],A[2:],lw=2,color=JADE)
    ax.annotate('',xy=(7,6.06),xytext=(7,6.94),arrowprops=dict(arrowstyle='->',lw=1.3,linestyle=':',color=JADE))
    ax.text(7.07,6.84,'−1 sa.' if tr else '−1 h',ha='left',color=JADE,fontsize=8.6)
    ax.scatter([7],[7],s=37,edgecolor=JADE,linewidth=1.3,facecolor='white',zorder=6)
    ax.scatter([7,9],[6,8],s=27,color=JADE,zorder=6)
    b,=ax.plot(ref,B,lw=2,ls='--',color=RUST,label='B   Yarı hız' if tr else 'B   Half rate')
    ax.scatter([7,9],[6.5,7.5],s=23,marker='s',color=RUST,zorder=6)
    p=ax.scatter([6,8],[6,7],s=34,color=INK,zorder=7,label='Ortak okuma' if tr else 'Same reading')
    ax.plot([7,9],[7,9],ls=':',lw=1.1,color=GRAY)
    ax.text(8.35,8.55,'Ayar yapılmasaydı' if tr else 'Without adjustment',ha='right',color=GRAY,fontsize=8.6)
    legend(fig,[a,b,p]);save(fig,'clock',tr)
