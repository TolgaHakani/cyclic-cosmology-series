import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import FuncFormatter
from kararlilik import closure
o,_=closure()
q0,q1=np.arccos([o.u,o.l])
print(q0,q1,np.degrees([q0,q1]),np.sin([q0,q1]))
def fmt(x,p):return ('%g'%x)
ink='#113248';teal='#006e70';orange='#b44712';fog='#487088'
fig=plt.figure(figsize=(10.4,7.25),facecolor='#fafcfb')
def txt(x,y,s,size,col=ink,b=False):
    fig.text(x,y,s,color=col,fontsize=size,fontweight='bold' if b else 'normal',ha='center',va='center')
txt(.5,.94,'In which direction and how does the circle close?',20,ink,True)
txt(.5,.883,'Each ring shows the fifth direction; the path from one ring to the next shows the sixth.',11,fog)
for i in range(3):
    ax=fig.add_axes([.018+.324*i,.49,.31,.335]);ax.axis('off');ax.set_aspect('equal')
    def profile(t):
        if i==0:return .71+0*t, .96-1.92*t
        if i==1:return .24+.75*t,.96-1.92*t
        return np.sin(np.pi*t),np.cos(np.pi*t)
    def draw(t,p,c,lw,al=1,ls='-'):
        r,z=profile(t)
        ax.plot(r*np.cos(p),z*.959+r*.285*np.sin(p),color=c,linewidth=lw,alpha=al,ls=ls)
    for front in [False,True]:
        P=np.linspace(-np.pi,0,180) if front else np.linspace(0,np.pi,180)
        for t in np.linspace(0,1,13):
            draw(t,P,teal if front else fog,1.05 if front else .7,.85 if front else .27)
        for p in np.linspace(*[P[0],P[-1]],12):
            draw(np.linspace(0,1,160),p,teal if front else fog,1 if front else .6,.7 if front else .22)
    if i==2:
        for t in (q0/np.pi,q1/np.pi): draw(t,np.linspace(-np.pi,0,180),orange,2.3)
        draw(np.linspace(q0/np.pi,q1/np.pi,160),-np.pi/2,orange,2.6)
        ax.scatter([0,0],[.959,-.959],s=19,color=ink,zorder=8)
    ax.set_xlim(-1.28,1.28);ax.set_ylim(-1.34,1.34)
    txt(.173+.324*i,.485,['Cylinder','Single funnel','Inner sphere'][i],14,teal if i==2 else ink,True)
    txt(.173+.324*i,.445,['Constant radius.','Radius grows in one direction.','Closes smoothly at two poles.'][i],10.2)
ax=fig.add_axes([.11,.14,.80,.245])
q=np.linspace(0,np.pi,450)
ax.plot(np.degrees(q),np.sin(q),lw=2.4,color=teal)
ax.plot(np.degrees(q),1-.2*np.cos(q),lw=2.4,color=ink)
ax.set_facecolor('#fafcfb')
ax.axvspan(*np.degrees([q0,q1]),color='#ffdfc9',alpha=.58)
for x in np.degrees([q0,q1]):ax.axvline(x,ls='--',color=orange,lw=1.1)
ax.text(64,.20,'Latitudes crossed by the brane',ha='center',color=orange,weight='bold',fontsize=10)
ax.text(151,.935,'Scale  a',color=ink,weight='bold',fontsize=10)
ax.text(104,.40,'Dimensionless R',color=teal,weight='bold',fontsize=10,ha='center')
ax.set_xticks([0,30,60,90,120,150,180],['0°','30°','60°','90°','120°','150°','180°'])
ax.set_yticks([0,.5,1.,1.2]);ax.yaxis.set_major_formatter(FuncFormatter(fmt));ax.set(xlim=(0,180),ylim=(-.025,1.3))
ax.spines[['top','right']].set_visible(False)
for d in ('left','bottom'):ax.spines[d].set_color('#839ba2')
ax.tick_params(colors=fog)
txt(.5,.077,'Polar angle χ    •    90° marks the equator.',10.5)
txt(.5,.034,'Orange lines are the turning latitudes. The sketch does not show the azimuthal winding.',9.5,fog)
fig.savefig('H94_Inner_Geometry_EN.png',dpi=180)
fig.savefig('sekil_EN.pdf')
