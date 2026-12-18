"""Draw Figure 1 using the four checked rows only. Python 3 and Matplotlib."""
import csv
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.titlelocation':'left','text.color':'#152E45','axes.labelcolor':'#152E45',
                     'axes.edgecolor':'#A8B9C5','xtick.color':'#37526A','ytick.color':'#37526A'})
with open('olcek77.csv') as f: rows=list(csv.DictReader(f))
v=lambda k:np.array([float(row[k]) for row in rows])
def draw(en):
    fig,(a,b)=plt.subplots(1,2,figsize=(7,2.55),width_ratios=[1,1.24])
    fig.subplots_adjust(left=.085,right=.976,bottom=.21,top=.82,wspace=.33)
    r=v('r')
    for ax in (a,b):
        ax.set_xscale('log')
        ax.set_xticks(r,labels=['1','2','5','10'])
        ax.minorticks_off()
        ax.grid(axis='y',color='#dce5e7',lw=.65)
        ax.set_axisbelow(True)
        ax.set_xlabel('Geometry parameter  r' if en else 'Geometri parametresi  r')
        ax.tick_params(length=2.5)
    a.set_title('A   Fixed H/k' if en else 'A   Sabit H/k',fontsize=10.5,weight='bold')
    a.set_yscale('log')
    a.set_yticks([.01,.03,.1,.3,1.],labels=['0.01','0.03','0.10','0.30','1.00'] if en else ['0,01','0,03','0,10','0,30','1,00'])
    a.minorticks_off()
    a.set_ylim(.009,1.25)
    a.plot(r,v('C'),'o-',color='#006C69',lw=1.7,ms=5)
    a.text(.13,.83,'C',transform=a.transAxes,color='#006C69',weight='bold')
    b.set_title('B   Change from r = 1 (%)' if en else 'B   r = 1’e göre değişim (%)',fontsize=10.5,weight='bold')
    b.set_ylim(-6,6)
    b.axhline(0,color='#71808E',lw=.75)
    b.set_yticks([-5,-2.5,0,2.5,5],labels=['−5','−2.5','0','2.5','5'] if en else ['−5','−2,5','0','2,5','5'])
    for key,label,marker,col in [('K','Fixed Hd' if en else 'Sabit Hd','o-','#006C69'),('QT','Fixed H/m$_{T,1}$' if en else 'Sabit H/m$_{T,1}$','s--','#A9421D')]:
        b.plot(r,(v(key)/v(key)[0]-1)*100,marker,color=col,ms=5,lw=1.7)
        b.text(4.5,2.25 if key=='K' else -2.45,label,ha='center',fontsize=8.4,color=col)
    fig.savefig('scale77.pdf' if en else 'olcek77.pdf',metadata={'CreationDate':None})
    plt.close(fig)

draw(False)
draw(True)
