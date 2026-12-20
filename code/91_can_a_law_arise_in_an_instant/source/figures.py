"""Vector artwork for Paper 91. Python 3, ReportLab. Supply a TTF with Turkish glyphs if needed."""
import math, os
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
D=Path(__file__).resolve().parent
fonts=Path('/usr/share/fonts/truetype/artifacts/lato')
for k,fn,alt in [('R','Lato_400Regular.ttf','DejaVuSans.ttf'),('B','Lato_700Bold.ttf','DejaVuSans-Bold.ttf')]:
    path=Path('/usr/share/fonts/truetype/dejavu')/alt
    if not path.exists():path=fonts/fn
    pdfmetrics.registerFont(TTFont(k,os.environ.get('FONT_'+k,str(path))))
ink='#172F43'; teal='#006B70'; amber='#9C4509'; grey='#486170'; faint='#CFD9DB'
def start(name,height):
    global p
    p=Canvas(str(D/(name+'_'+lang+'.pdf')),pagesize=(460,height),invariant=1)
    p.setAuthor('Tolga Hakani');p.setTitle(name+' / '+lang)
def tx(x,y,s,col=ink,size=9,align=0,wt='R'):
    p.setFont(wt,size)
    p.setFillColor(HexColor(col))
    [p.drawString,p.drawCentredString,p.drawRightString][align](x,y,s)
def ln(x,y,a,b,col=faint,w=.55,d=()):
    p.setLineWidth(w);p.setStrokeColor(HexColor(col));p.setDash(d);p.line(x,y,a,b);p.setDash([])
def rct(x,y,w,h,col):
    p.setFillColor(HexColor(col));p.rect(x,y,w,h,stroke=0,fill=1)
def num(x,n=2):
    s=f'{x:.{n}f}'
    return s.replace('.',',') if tr else s
def xx(t):return 40+(t-2)*398/6
def yy(f):return 26+(f-.55)*290
def score(g,t):
    z=math.exp(-g*t);return 4*z*(1-z)
root=5.623991486459237
for lang in ('TR','EN'):
    tr=lang=='TR'
    start('scores',190)
    for i in range(6,11):
        y=yy(i/10)
        ln(40,y,438,y);tx(32,y-3,num(i/10,1),grey,8.5,2)
    for t in range(2,9):
        x=xx(t);tx(x,12,str(t),grey,8.5,1)
    ln(40,26,438,26,grey);ln(40,26,40,164,grey)
    for t,st in [(14/3,'M'),(root,'J*'),(7.5,'I' if tr else 'R')]:
        x=xx(t);ln(x,26,x,166,grey,.65,[2,2]);tx(x,171,st,ink,9,1,'B')
    for g,col,dash in [(.10,teal,[]),(.15,amber,[5,2])]:
        a=p.beginPath()
        for i in range(601):
            t=2+i/100
            (a.moveTo if not i else a.lineTo)(xx(t),yy(score(g,t)))
        p.setDash(dash);p.setStrokeColor(HexColor(col));p.setLineWidth(1.85);p.drawPath(a)
        p.setDash([])
        for t in (14/3,7.5):
            p.setFillColor(HexColor(col));p.circle(xx(t),yy(score(g,t)),2.45,fill=1,stroke=0)
    tx(40,171,'Puan F' if tr else 'Score F',ink,9,0,'B')
    tx(44,yy(score(.15,2))+7,'B',amber,10,0,'B');tx(73,yy(score(.1,2.5))-15,'A',teal,10,0,'B')
    tx(453,12,'J',ink,9,1,'B')
    p.save()
    start('paths',148)
    def X(t):return 99+57.5*(t-2)
    for t in range(2,9):
        x=X(t);ln(x,18,x,134);tx(x,5,str(t),grey,8,1)
    tx(455,5,'J',ink,8.5,1,'B')
    for j,(lab,c,rule) in enumerate([('Yalnız F' if tr else 'Score alone',0,'f'),('c = '+num(.55),.55,'q'),('c = '+num(.40),.4,'q'),(('B öncelikli' if tr else 'B first')+'  '+num(.4),.4,'b')]):
        top=134-j*29
        tx(91,top-13,lab,ink,9,2,'B')
        tb=-math.log(c)/.15 if c else 9
        ta=-math.log(c)/.1 if c else 9
        end=tb if rule=='b' else min(root,tb)
        for l,h,ch,clr in [(2,end,'B',amber),(end,min(ta,8),'A',teal),(min(ta,8),8,'N',grey)]:
            if h>l:
                rct(X(l),top-20,X(h)-X(l),20,clr);tx((X(h)+X(l))/2,top-13.5,ch,'#FFFFFF',9,1,'B')
    p.save()
    start('memory',116)
    x=[7,132,283,389]
    for a,b in [(4,90),(132,241),(283,350),(389,457)]:
        ln(a,55,b,55,ink,1.2)
    for a,b in [(90,132),(241,283),(350,389)]:
        ln(a+4,55,b-5,55,grey,.9);ln(b-10,58,b-5,55,grey,.9);ln(b-10,52,b-5,55,grey,.9)
    for cx,top,formula,bot in [(47,'Girdi' if tr else 'Input','(b, v)','iki bit' if tr else 'two bits'),(186,'Bellek' if tr else 'Memory','1 bit / 1 '+('kübit' if tr else 'qubit'),'erişim kesilir' if tr else 'input removed'),(316,'Soru' if tr else 'Query','(j, g)','sonradan' if tr else 'revealed later'),(423,'Karar' if tr else 'Decision','A / B','tek yanıt' if tr else 'one answer')]:
        tx(cx,91,top,grey,9.5,1,'B');tx(cx,66,formula,teal,12,1,'B');tx(cx,36,bot,ink,9.5,1)
    tx(229,7,('j = 0  için  b  okunur.       j = 1  için  v  okunur.' if tr else 'Query j = 0 asks for b.       Query j = 1 asks for v.'),amber,10,1,'B')
    p.save()
from pathlib import Path
import csv,math
data=list(csv.DictReader((D.parent/'code'/'cosmos'/'bins.csv').open()))
for lang in ['TR','EN']:
    tr=lang=='TR'
    start('cmb',190)
    X=lambda z:39+403*z
    Y=lambda t:33+30*(t-2.5)
    for t in range(3,7):
        y=Y(t)
        ln(39,y,442,y);tx(31,y-3,str(t),grey,9,2)
    for z in (0,.25,.5,.75,1):
        x=X(z)
        ln(x,33,x,169);tx(x,19,num(z),grey,9,1)
    ln(X(0),Y(2.726),X(1),Y(5.452),teal,1.5)
    for row in data:
        x=X(float(row['z_eff']));y=Y(float(row['T_K']));e=float(row['stat_K'])*30
        ln(x,y-e,x,y+e,amber,.9);ln(x-2,y-e,x+2,y-e,amber,.9);ln(x-2,y+e,x+2,y+e,amber,.9)
        p.setFillColor(HexColor(amber));p.circle(x,y,2,fill=1,stroke=0)
    tx(38,177,'T (K)',ink,10,0,'B')
    ln(105,179,122,179,teal,1.5);tx(127,176,'T = '+num(2.726,3)+' (1 + z)',teal,9,0,'B')
    tx(440,176,'Hurier et al. (2014)',amber,9,2,'B')
    tx(243,3,'Kırmızıya kayma z' if tr else 'Redshift z',ink,9,1,'B')
    p.save()
    start('onset',162)
    def xo(u):return 33+393*(u+.035)/.07
    def yo(t):return 31+2900*t
    h=.015
    r=lambda u: 0 if u<-h else (u if u>h else (u+h)**2/(4*h))
    tx(36,148,'Geçişin yakınında' if tr else 'Near the transition',ink,10,0,'B')
    ln(170,151,188,151,teal,1.7)
    tx(193,148,'Ani' if tr else 'Instant',teal,9,0,'B')
    ln(254,151,272,151,amber,1.4,(3,2))
    tx(277,148,'Sonlu süre' if tr else 'Finite duration',amber,9,0,'B')
    rct(xo(-h),yo(0),xo(h)-xo(-h),102,'#F2F6F9')
    for a1 in (-.03,-.015,0,.015,.03):
        x=xo(a1);ln(x,yo(0),x,yo(.035));tx(x,16,num(a1,3),grey,8,1)
    for t in (0,.01,.02,.03):
        ln(33,yo(t),426,yo(t));tx(27,yo(t)-3,num(t),grey,8,2)
    for k,c,d in [(lambda t:max(0,t),teal,()),(r,amber,(3,2))]:
        p.setStrokeColor(HexColor(c));p.setLineWidth(1.65);p.setDash(d);path=p.beginPath()
        for i in range(301):
            t=-.035+i*.07/300
            (path.lineTo if i else path.moveTo)(xo(t),yo(k(t)))
        p.drawPath(path);p.setDash([])
    for z in (.377,.428):
        u=math.log1p(z)-math.log1p(.4)
        p.setFillColor(HexColor(ink));p.circle(xo(u),yo(r(u)),2.7,fill=1,stroke=0)
        tx(xo(u),yo(r(u))+10,'z = '+num(z,3),ink,8.5,1)
    tx(230,3,'u = ln[(1 + z) / 1,4]' if tr else 'u = ln[(1 + z) / 1.4]',ink,9,1,'B')
    p.save()
for lang in ['TR','EN']:
    tr=lang=='TR'
    start('qubit',178)
    X=lambda x:39+399*x
    Y=lambda y:30+145*y
    for y in [0,.2,.4,.6,.8]:
        ln(39,Y(y),438,Y(y))
        tx(31,Y(y)-3,num(y,1),grey,9,2)
    for x in (0,1/3,2/3,1):
        ln(X(x),30,X(x),146)
        tx(X(x),15,('0' if x==0 else '1/3' if x<.4 else '2/3' if x<.9 else '1'),grey,9,1)
    for f,c,d in [(lambda u:math.sin(math.pi*u*(1-u)**2/2),teal,()),(lambda u:math.sin(math.pi*u*(1-u/2)/2),amber,(4,2))]:
        p.setStrokeColor(HexColor(c));p.setLineWidth(1.65);p.setDash(d);path=p.beginPath()
        for i in range(301):
            u=i/300
            (path.lineTo if i else path.moveTo)(X(u),Y(f(u)))
        p.drawPath(path);p.setDash([])
    tx(38,164,'D',ink,10,0,'B')
    tx(241,3,'u = t / τ',ink,9,1,'B')
    dotx=X(1/3);doty=Y(math.sin(2*math.pi/27))
    for x,y in [(dotx,doty),(438,30)]:
        p.setFillColor(HexColor(teal));p.circle(x,y,2.9,fill=1,stroke=0)
    tx(dotx,doty+10,num(math.sin(2*math.pi/27),4),teal,9,1,'B')
    tx(358,Y(.675)+14,'A / C',amber,10,1,'B')
    tx(296,Y(.18)+3,'A / B',teal,10,1,'B')
    p.save()
for lang in ('TR','EN'):
    tr=lang=='TR'
    start('thkubit',183)
    xx=lambda t:38+381*t
    yy=lambda v:31+113*v
    tx(38,165,'TH-kubit',ink,10,0,'B')
    for i,(k,c,ds) in enumerate([(1,teal,()),(.5,amber,(5,2)),(0,grey,(2,2))]):
        xi=150+i*96
        ln(xi,169,xi+19,169,c,1.8,ds)
        tx(xi+25,165,'r = '+num(k,1),c,9,0,'B')
    for v in [0,.25,.5,.75,1.]:
        ln(xx(0),yy(v),xx(1),yy(v))
        ln(xx(v),yy(0),xx(v),yy(1))
        tx(32,yy(v)-2.8,num(v),grey,8,2)
        tx(xx(v),17,num(v),grey,8,1)
    for k,c,ds in [(1,teal,()),(.5,amber,(5,2)),(0,grey,(2,2))]:
        p.setStrokeColor(HexColor(c));p.setLineWidth(1.75);p.setDash(ds)
        tpath=p.beginPath();tpath.moveTo(xx(0),yy(0))
        for z in range(1,301):tpath.lineTo(xx(z/300),yy(k*math.sin(math.pi*z/300)))
        p.drawPath(tpath);p.setDash([])
        p.setFillColor(HexColor(c));p.circle(xx(.5),yy(k),2.9,fill=1,stroke=0)
    tx(228,4,'u = t / τ',ink,9,1,'B')
    tx(428,yy(1)-3,'K',ink,9,0,'B')
    p.save()
