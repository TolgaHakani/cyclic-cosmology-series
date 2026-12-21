"""Veri tablolarından vektörel Şekil 6 ve 7."""
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pathlib import Path
from matplotlib.font_manager import findfont,FontProperties
import csv
for s in ('normal','bold'):
    pdfmetrics.registerFont(TTFont(s,findfont(FontProperties(family='DejaVu Sans',weight=s))))
def lab(x,y,st,sz=10,color='#193950',how='l',weight='normal'):
    c.setFillColor(HexColor(color));c.setFont(weight,sz)
    {'r':c.drawRightString,'l':c.drawString,'c':c.drawCentredString}[how](x,y,str(st))
def seg(x,y,x1,y1,sty='#ccdce2',th=0.65):
    c.setStrokeColor(HexColor(sty));c.setLineWidth(th);c.line(x,y,x1,y1)
def dot(x,y,r,sty):
    c.setFillColor(HexColor(sty));c.circle(x,y,r,fill=1,stroke=0)
def data(n):
    with open(n+'.csv',encoding='utf8') as f:return list(csv.DictReader(f))
teal='#007771'; ochre='#b45124'
c=canvas.Canvas("buyume.pdf",pagesize=(532,188))
L=data('hizlitara')[:4999]
for x0,x1,a,b,ymax,title in [(34,305,2,23,5,'A   Uzun dalga boylarında büyüme'),(356,520,528,534,1.2,'B   Dar ses rezonansı')]:
    lab(x0-25,167,title,11,weight='bold')
    X=lambda l:x0+(x1-x0)*(l-a)/(b-a)
    Y=lambda u:30+109*u/ymax
    for j in [0,.2,.4,.6,.8,1]:
        v=ymax*j
        seg(x0-3,Y(v),x1+2,Y(v))
        lab(x0-6,Y(v)-3,('{:.2f}'.format(v) if a>2 else str(round(v))).replace('.',','),8.5,how='r')
    for l in range(a,b+1):
        q=1000*(float(L[l-2]['max_abs_lambda'])-1);clr=teal if a==2 else ochre
        seg(X(l),Y(0),X(l),Y(q),clr,1.6); dot(X(l),Y(q),2.7,clr)
        if a>2 or l in [2,5,8,11,14,17,20,23]:lab(X(l),14,l,9,how='c')
    lab(x0,149,'Binde genlik artışı',8.5)
    lab(x1,149,'Kip derecesi ℓ',8.5,how='r')
c.showPage();c.save()
c=canvas.Canvas("esikler.pdf",pagesize=(532,183))
x=lambda k:43+(k-690)*3.48
lab(10,164,'Dış eğriliğin değiştiği üç kesit',12,weight='bold')
lab(517,165,'K₃ / μ',10,how='r')
for i in range(700,821,20):
    seg(x(i),27,x(i),143)
    lab(x(i),10,i,9,how='c')
bands=data('yakinbant')
for ell,y,p,q in [(2,121,700,float(data('esik')[-1]['crossing'])),(59,82,float(bands[1]['lower']),float(bands[1]['upper'])),(58,43,float(bands[0]['lower']),float(bands[0]['upper']))]:
    lab(8,y-3,'ℓ = '+str(ell),10,weight='bold')
    seg(x(700),y,x(820),y,'#b1cdd2',1.5)
    seg(x(p),y,x(q),y,ochre,9)
    msg=('700 – 731,60' if ell==2 else ('%.2f – %.2f'%(p,q)).replace('.',','))
    if ell==58:
        lab(x(800)-11,y+10,msg,9.5,ochre,'r','bold')
        seg(x(800)-7,y+12,x(p)-2,y+4,ochre,.6)
    else:
        lab(x(q)+8 if ell==2 else x(p)-8,y+8,msg,9.5,ochre,'l' if ell==2 else 'r','bold')
seg(x(800),26,x(800),144,teal,1.6);lab(x(800),147,'800',9,teal,'c','bold')
c.showPage();c.save()

