try:import cairo as ca
except ImportError:import cairocffi as ca
import numpy as np, math, os,sys,ctypes as ct,subprocess,time
from math import pi,sin,cos,sqrt
from functools import lru_cache
from PIL import Image,ImageFilter
W,H=1920,1080
def tr(t,e):return t if os.environ.get('LANG92')=='TR' else e


T=2*pi
lib=ct.CDLL(os.path.abspath('sphere.so'))
lib.orb.argtypes=[ct.c_void_p]+[ct.c_float]*8;lib.orb.restype=None
lib.ribbon.argtypes=[ct.c_void_p]+[ct.c_float]*8+[ct.c_int];lib.ribbon.restype=None
def clamp(x):return max(0,min(1,x))
def ease(x):x=clamp(x);return x*x*(3-2*x)
def prog(t,d):return ease(t/d)
def easeout(x):return 1-(1-clamp(x))**3
def lerp(x,y,t):return x+(y-x)*t
def span(t,a,b,k=.4):return prog(t-a,k)*prog(b-t,k)
@lru_cache(None)
def col(h):return tuple(int(h[i:i+2],16)/255 for i in (0,2,4))
white='F3F7FF';sea='58E7E2'; sky='8CDCFB'; blue='479CFF'; faint='B8CEDE';gold='FFCA86';orange='F99657';dark='091624'
def ink(c,a=1):g.set_source_rgba(*col(c),clamp(a))
def line(x,y,u,v,c,a=1,l=2):
 if a<=.001:return
 ink(c,a);g.set_line_width(l);g.move_to(x,y);g.line_to(u,v);g.stroke()
def dot(x,y,r,c,a=1):
 if a<=.001 or r<=0:return
 ink(c,a);g.arc(x,y,r,0,T);g.fill()
def rnd(x,y,w,h,r,c,a=1,l=None):
 if a<.002:return
 ink(c,a);g.new_sub_path()
 for cx,cy,ang in [(x+w-r,y+r,-.25),(x+w-r,y+h-r,0),(x+r,y+h-r,.25),(x+r,y+r,.5)]:g.arc(cx,cy,r,T*ang,T*(ang+.25))
 g.close_path()
 if l:g.set_line_width(l);g.stroke()
 else:g.fill()
def ring(x,y,r,c,a=.4,l=1.5,start=0,end=T):
 if a<=.001 or r<1 or start>=end:return
 ink(c,a);g.set_line_width(l);g.arc(x,y,r,start,end);g.stroke()
def oval(x,y,r,f,phi,c,a=.4,l=1.8,arc=(0,T)):
 g.save();g.translate(x,y);g.rotate(phi);g.scale(1,f);g.arc(0,0,r,*arc);g.restore();ink(c,a);g.set_line_width(l);g.stroke()
def glow(x,y,r,c,a):
 if a<.001:return
 gr=ca.RadialGradient(x,y,0,x,y,r);cc=col(c)
 for i,v in [(0,1),(.1,.91),(.22,.65),(.4,.37),(.65,.135),(.84,.037),(1,0)]:gr.add_color_stop_rgba(i,*cc,a*v)
 g.set_source(gr);g.rectangle(x-r,y-r,2*r,2*r);g.fill()
def star(x,y,r,c,a=1):
 glow(x,y,8*r,c,a*.37);glow(x,y,3*r,c,a*.65);dot(x,y,r,c,a);dot(x,y,.59*r,white,a)
def label(s,x,y,sz,c=white,a=1,align='l',font='DM Sans',bold=False,sp=0,ital=False,maxw=0):
 if a<=.002:return
 g.save()
 g.select_font_face(font,ca.FONT_SLANT_ITALIC if ital else ca.FONT_SLANT_NORMAL,ca.FONT_WEIGHT_BOLD if bold else ca.FONT_WEIGHT_NORMAL)
 g.set_font_size(sz)
 ext=g.text_extents(s)
 if sp:
  tw=sum(g.text_extents(ch).x_advance for ch in s)+sp*(len(s)-1)
 else:tw=ext.x_advance
 if maxw and tw>maxw:
  ratio=maxw/tw;g.set_font_size(sz*ratio);tw=maxw
 x0=x-({'l':0,'c':.5,'r':1}[align])*tw
 if x0<-1 or x0+tw>1921:print('overflow',s,x0,tw,file=sys.stderr)
 ink(c,a)
 if sp:
  for ch in s:
   g.move_to(x0,y);g.show_text(ch);x0+=g.text_extents(ch).x_advance+sp
 else:
  g.move_to(x0,y);g.show_text(s)
 g.restore();g.new_path()
def mono(s,x,y,sz=26,c=sea,a=1,align='l',sp=2.5):label(s,x,y,sz,c,a,align,'DM Mono',sp=sp)
def arrow(x,y,phi,r,c,a=1,l=3):
 for th in (phi-.57,phi+.57):line(x,y,x-r*cos(th),y-r*sin(th),c,a,l)
def orbit(x,y,r,t,a=1,warm=0,seed=0):
 if a<.001:return
 glow(x,y,1.82*r,sea if not warm else orange,.16*a)
 glow(x-.22*r,y+.25*r,1.25*r,blue if not warm else gold,.26*a)
 surf.flush();lib.orb(pix.ctypes.data,t,x,y,r,1,warm,a,seed);surf.mark_dirty()
def ribbon(t,x,y,xx,yy,w,a=1,seed=0,warm=0):
 if a<.001:return
 surf.flush();lib.ribbon(pix.ctypes.data,t,x,y,xx,yy,w,a,seed,warm);surf.mark_dirty()
def mark(x,y,r,t,a):
 for p in [-.78,.78]:oval(x,y,r,.38,p,sea,a*.84,2)
 dot(x,y,3.6,white,a)
 star(x+r*cos(t*.48)*.72,y+r*cos(t*.48)*.72,2.4,gold,a)
def furniture(t,a):
 mark(125,87,29,t,a)
 mono(tr("DÖNGÜSEL KOZMOLOJİ SERİSİ","CYCLIC COSMOLOGY SERIES"),179,96,24,white,.86*a,sp=3.6)
 mono(tr("MAKALE","PAPER"),1710,96,25,faint,.94*a,'r',3)
 line(1738,73,1738,101,sky,.48*a,1.6)
 label("92",1812,99,38,sea,a,'r','Space Grotesk',True)
 line(110,146,1810,146,faint,.2*a,1.5)
def tick(x,y,r,c,a,t=0,n=60,l=.084):
 for j in range(n):
  th=T*j/n+t
  m=r*(1-(l if j%5==0 else l*.39))
  line(x+m*cos(th),y+m*sin(th),x+r*cos(th),y+r*sin(th),c,a*(1 if j%5==0 else .65),2.4 if j%5==0 else 1.35)
def header(title,sub,local,a):
 u=easeout(local/.55)
 label(title,960,280+24*(1-u),79,white,u*a,'c','DM Sans',True,maxw=1660)
 b=easeout((local-.15)/.55)
 label(sub,960,355+15*(1-b),45,faint,b*a,'c',maxw=1680)
def disc(x,y,r,c,a,t):
    glow(x,y,r*2.1,c,.105*a)
    ring(x,y,r*.82,c,.30*a,2.2)
    for i in range(3):
        u=2*pi*i/3+.28*t
        ring(x,y,r,c,.70*a,3,u,u+1.52)
    tick(x,y,r*1.18,c,.57*a,.04*t,36,.09)
    star(x,y,r*.19,c,a)
    glow(x,y,.57*r,c,.19*a)

def world(x,y,r,t,a):
    if a<.01: return
    glow(x,y,r*1.6,blue,.19*a)
    orbit(x,y,.83*r,t*.93,a,0,2)
    for i in range(3):
        th=.56+.52*i+.24*sin(t*.54+i)
        p=-.38*t+i*1.4
        R=1.14*r
        h=.39+.1*i
        oval(x,y,R,h,th,[sky,sea,gold][i],a*[.42,.55,.69][i],2.0)
        xx=x+R*(cos(p)*cos(th)-h*sin(p)*sin(th))
        yy=y+R*(cos(p)*sin(th)+h*sin(p)*cos(th))
        star(xx,yy,[6,7,11][i],[sky,sea,gold][i],a)
    ring(x,y,1.06*r,sky,a*.19,1.8)
    tick(x,y,1.06*r,sky,.52*a,t*.05,96,.039)
    q=t*.43+1.
    for i in range(2):
        ring(x,y,1.1*r,[gold,sky][i],a*.79,2.6,q+i*pi,q+i*pi+.51)

def story(t):
    a=prog(5-t,.36)
    if a>.001:
        world(1438,580,302,t,a)
        mono(tr('İLK FİZİK YASASI, SEÇİM VE AMAÇ','THE FIRST PHYSICAL LAW, CHOICE AND PURPOSE'),117,300,27,gold,a,sp=1.9)
        for j,s in enumerate(tr(['Bir seçim','kaynağı hakkında','ne söyler?'],['What does a','choice reveal','about its source?'])):
            u=easeout((t+.22-.11*j)/.62)
            label(s,112,442+118*j+26*(1-u),110,sea if j==2 else white,a*u,bold=True,maxw=948)
        line(120,782,238,782,gold,a,4)
        label('Tolga Hakani',118,876,48,faint,a,bold=True)
    if 4.88<=t<10.06:
        a=span(t,4.88,10.06,.36);q=t-4.88
        mono(tr('MAKALE 91   /   ÖNCEKİ DURUM','PAPER 91   /   THE EARLIER CASE'),120,290,27,gold,a)
        for j,s in enumerate(tr(['Simetri iki durumun','yerini değiştiriyor.'],['Symmetry swaps','the two states.'])):
            label(s,116,440+105*j,88,white if not j else sea,a,bold=True,maxw=890)
        for j,s in enumerate(tr(['Simetrik ölçümde aynı çıkışın','olasılığı iki durumda da eşit.'],['With an invariant measurement,','the same outcome is equally likely.'])):
            label(s,119,701+63*j,47,faint,a,maxw=882)
        x,y=1430,544
        ring(x,y,244,sea,.4*a,1.8)
        tick(x,y,264,sky,.5*a,t*.06)
        oval(x,y,247,.26,pi/2,sky,.45*a,2)
        line(x-315,y,x+315,y,faint,.67*a,2)
        label("X",x+342,y+12,38,white,a,'c',bold=True)
        wave=pi*(ease((q-.6)/1.32)+ease((q-2.88)/1.38))
        for i,co in enumerate([sea,gold]):
            th=wave+pi*i
            X=x+64*sin(th);Y=y-244*cos(th)
            star(X,Y,14+3*sin(th),co,a)
            line(X,Y,x,y,co,.95*a,4)
        label(tr('Olasılık farkı  0','Probability gap  0'),1430,924,46,sea,a,'c',bold=True)
    if 9.92<t<15.33:
        a=span(t,9.92,15.33,.38);q=t-9.92
        mono(tr('MAKALE 92   /   YENİ DURUM','PAPER 92   /   NEW CASE'),120,288,28,gold,a)
        for j,s in enumerate(tr(['Hazırlamada fark','varsa ne olur?'],['What if the states','already differ on X?'])):
            label(s,114,429+105*j,89,white if not j else sea,a,bold=True,maxw=914)
        for j,s in enumerate(tr(['Simetrik bir ölçüm bile','bu farkı okuyabilir.'],['Even an invariant measurement','can pick up that difference.'])):
            label(s,119,678+62*j,49,faint,a,maxw=885)
        label(tr('Kübit modeli  ·  X bileşeni farkı 0,06','Qubit model  ·  X components differ by 0.06'),119,912,39,gold,a,maxw=900)
        u=ease((q-.28)/1.06)
        label(tr('X ölçümünde + çıkışı','Chance of + in an X measurement'),1430,373,43,white,a,'c',bold=True,maxw=725)
        for j,c in enumerate([sea,gold]):
            y=497+144*j; v=.5+(.03 if j==0 else 0)*u
            rnd(1117,y,455,25,12,'41516B',a*.66)
            rnd(1117,y,v*455,25,12,c,a)
            star(1117+v*455,y+12,7,c,a)
            label(tr('%','')+str(round(100*v))+tr('','%'),1764,y+31,58,c,a,'r',bold=True)
        line(1344.5,448,1344.5,720,white,.51*a,1.6)
        label(tr('3 yüzde puan','3 percentage points'),1439,827,51,white,a*u,'c',bold=True,maxw=700)
    if 15.2<t<20.4:
        a=span(t,15.20,20.4,.36);q=t-15.2
        header(tr('İki amaç, tek seçim.','Two goals, one choice.'),tr('Bir mektup hem değerli hem de tek aile hatırası.','A letter is both valuable and the family’s only keepsake.'),q,a)
        for j,c in enumerate([gold,sea]):
            x=[370,1550][j];dest=[822,1098][j]
            label(tr(['Maddi değer','Aile belleği'][j],['Market value','Family memory'][j]),x,575,48,c,a,'c',bold=True)
            ribbon(t,x,672,dest,672,42,a*.7,1.35+j,1-j)
            disc(x,672,36,c,a,t)
            p=(q*.58)%1
            star(x+(dest-x)*p,672+6*sin(2*pi*p),6,c,a)
        g.save();g.translate(960,661+8*sin(t*1.7));g.rotate(-.075)
        glow(0,0,290,gold,.2*a)
        rnd(-147,-100,294,200,12,'FDEDD3',a)
        for sign in (-1,1):
            line(0,22,sign*143,-92,'856349',a*.9,4)
            line(sign*143,94,sign*32,0,'856349',a*.7,3)
        dot(0,20,25,'AC4D2D',a);ring(0,20,18,gold,a*.82,2)
        g.restore()
        label(tr('Her iki amaçla da aynı mektup korunur.','Both priorities lead to saving the letter.'),960,927,51,white,a,'c',bold=True)
    if 20.28<t<25.3:
        q=t-20.28;a=span(t,20.28,25.3,.36)
        header(tr('Peki ya iki ayrı mektup varsa?','What if there are two letters?'),tr('Bu kez değer ve aile bağı farklı mektuplarda.','Now one letter is valuable and the other belongs to the family.'),q,a)
        u=easeout((q-.12)/1.18)
        for j,c in enumerate([gold,sea]):
            x=960+[-1,1][j]*397*u;y=603
            glow(x,y,289,c,.21*a)
            g.save();g.translate(x,y);g.rotate((j-.5)*.17*u)
            rnd(-158,-105,316,210,10,'FFEEDC' if not j else 'C5F4F1',a)
            for s in [-1,1]:
                line(0,22,155*s,-98,dark,a*.52,3);line(155*s,99,37*s,0,dark,a*.46,3)
            dot(0,26,24,'A64622' if not j else '047D83',a)
            g.restore()
            label(tr(['Maddi değer','Aile bağı'][j],['Market value','Family ties'][j]),x,815,47,c,a*u,'c',bold=True)
        label(tr('Şimdi iki amaç farklı seçimler öngörüyor.','The two goals now predict different choices.'),960,946,48,white,a*u,'c',bold=True)
    if t>25.18:
        a=prog(t-25.18,.4)
        world(1450,579,271,t+6,a)
        for j,s in enumerate(tr(['Seçim, amaca','ışık tutabilir.'],['A choice can','reveal a goal.'])):
            label(s,115,397+114*j,97,white if j==0 else sea,a,bold=True,maxw=940)
        u=easeout((t-25.63)/.50)
        for j,s in enumerate(tr(['İlk yasayı bir iradenin seçtiğini','tek başına kanıtlamaz.'],['That alone cannot establish that','a creator chose the first law.'])):
            label(s,120,683+72*j,56,gold,a*u,bold=True,maxw=969)
        label('Tolga Hakani',120,942,42,faint,a*u,bold=True)

def setup():
 global bg,stars
 rng=np.random.default_rng(9292)
 iy,ix=np.mgrid[0:H,0:W].astype('float32')
 bg=np.zeros((H,W,4),np.uint8)
 # Atmospheric scattered light and fine grain.
 diffuse=np.zeros((H,W,3),np.float32)
 diffuse[:]=[4,10,22]
 for x,y,r,rr,c in [(1650,318,680,680,(7,24,39)),(280,1124,850,620,(11,20,33)),(1057,343,900,400,(2,6,11)),(130,420,430,380,(3,4,8)),(1580,1170,480,434,(15,8,6))]:
  v=np.exp(-((ix-x)/r)**2-((iy-y)/rr)**2)
  for j in range(3):diffuse[:,:,j]+=v*c[j]
 noise=np.zeros_like(ix)
 for k,wt in [(12,1.7),(30,.86),(120,.76),(380,.35),(1920,.75)]:
  noise+=wt*np.asarray(Image.fromarray(rng.standard_normal((k*9//16,k)).astype(np.float32)).resize((W,H),Image.Resampling.BICUBIC))
 for j in range(3):bg[:,:,2-j]=np.clip(diffuse[:,:,j]+noise*(.67+.31*j),0,255)
 bg[:,:,3]=255
 stars=rng.random((620,6))
 bg.flags.writeable=False
def draw(f):
 global pix,surf,g
 t=f/30
 pix=bg.copy();surf=ca.ImageSurface.create_for_data(pix,ca.FORMAT_RGB24,W,H,W*4);g=ca.Context(surf)
 op=ca.FontOptions();op.set_hint_style(ca.HINT_STYLE_NONE);op.set_hint_metrics(ca.HINT_METRICS_OFF);g.set_font_options(op)
 g.set_line_cap(ca.LINE_CAP_ROUND);g.set_line_join(ca.LINE_JOIN_ROUND)
 for x,y,k,b,c,d in stars:
  x=(x*W+t*(2+k*3))%W;y=(y*H-t*b*1.6)%H
  amp=(.5+.24*sin(c*7+t*(1+2*d)))*(.5+.5*b)
  color='D7F2FF' if c>.26 else 'FFE5B9'
  dot(x,y,.42+1.1*k*k,color,amp*.86)
  if k>.956:glow(x,y,8*k,color,amp*.21)
 glow(1440+110*sin(.41*t),613+90*sin(.73*t),608,blue,.095)
 # Moving field along the lower horizon
 ribbon(t*.3,-10,1062,1930,1029,77,.135,2.37)
 ribbon(t*.25,-30,1009,1930,1072,81,.071,1.92,1)
 furniture(t,prog(t+.32,.6))
 story(t)
 surf.flush()
 return pix
def save(f):
 frame=draw(f)
 Image.frombuffer("RGBA",(W,H),frame,'raw','BGRA',0,1).convert('RGB').resize((1008,567),Image.Resampling.LANCZOS).save(f'v{f}.jpg',quality=94)
def encode(args):
 idx,begin,end=args
 out=f'part{idx}.mp4'
 proc=subprocess.Popen(['ffmpeg','-loglevel','error','-y','-f','rawvideo','-pix_fmt','bgr0','-s','1920x1080','-r','30','-i','-','-an','-threads','2','-vf','scale=in_range=full:out_range=tv:out_color_matrix=bt709,format=yuv420p','-c:v','libx264','-crf','21','-preset','fast','-g','60','-colorspace','bt709','-color_trc','bt709','-color_primaries','bt709',out],stdin=subprocess.PIPE)
 for f in range(begin,end):proc.stdin.write(memoryview(draw(f)))
 proc.stdin.close()
 if proc.wait()!=0:raise RuntimeError(out)
 return out
if __name__=='__main__':
 import multiprocessing as mp
 setup()
 if sys.argv[1]=='render':
  start=time.time()
  opts=[(i,75*i,75*(i+1)) for i in range(12)]
  with mp.get_context('fork').Pool(3) as pool:
   for name in pool.imap_unordered(encode,opts):print(name,'time',time.time()-start,flush=True)
 else:
  for z in sys.argv[1:]:save(int(z))
