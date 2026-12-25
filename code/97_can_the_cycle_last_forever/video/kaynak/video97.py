# Makale 97 ozet videosu: 40 s, 1920x1080, 30 fps. kullanim: video97.py tr|en [kare listesi]
import numpy as np,cairocffi as ca,sys,subprocess,math,cv2
from PIL import Image,ImageDraw,ImageFont
D=sys.argv[1];FPS=30;DUR=40;Wd,Ht=1920,1080;V=np.load('../../hesap/veri/sekil_veri.npz');kz=np.load('../../hesap/veri/nfuzun_top7.npz')
FN=lambda w,s:ImageFont.truetype({'b':'fonts/Manrope-600.ttf','B':'fonts/Manrope-700.ttf','m':'fonts/DMMono.ttf','t':'/usr/share/fonts/opentype/inter/Inter-Regular.otf'}[w],s)
WH=(243,245,255);TE=(99,238,221);OR=(255,190,112);LG=(182,202,218);BT=(232,240,248)
c_=lambda c,a=1:(c[0]/255,c[1]/255,c[2]/255,a)
tr=D=='tr'
L=dict(
 seri='DÖNGÜSEL KOZMOLOJİ SERİSİ' if tr else 'CYCLIC COSMOLOGY SERIES',mk='MAKALE' if tr else 'PAPER',
 alt='6. Boyut Geometrisi İçinde Düzen, Kaos ve Evrenin Ölçeği' if tr else 'Order, Chaos and the Scale of the Universe Within the Geometry of the Sixth Dimension',
 say='Tolga Hakani',th='TH-6th Dimension Oscillation')
S=[dict(t=(0,6.6),k='TH-6th Dimension Oscillation',b=[('Döngü',0),('sonsuza dek',0),('sürebilir mi?',1)] if tr else [('Can the',0),('cycle last',0),('forever?',1)],
        g=['Evrenin ölçeği ile 6. boyut geometrisi','birlikte salınıyor.'] if tr else ['The scale of the universe and the geometry','of the sixth dimension oscillate together.']),
   dict(t=(6.6,13.2),k='32 KİP   /   ENERJİNİN İŞARETİ' if tr else '32 MODES   /   SIGN OF THE ENERGY',b=[('Zayıf nokta',0),('tek bir kipte.',1)] if tr else [('The weak point',0),('is a single mode.',1)],
        g=['31 kipin enerjisi pozitif.','Evrenin ölçeğini taşıyan kipin','enerjisi ise negatif.'] if tr else ['31 modes have positive energy.','The mode that carries the scale of','the universe has negative energy.']),
   dict(t=(13.2,20.2),k='192 BAŞLANGIÇ   /   1 MİLYON DÖNÜŞ' if tr else '192 STARTS   /   1 MILLION RETURNS',b=[('Küçük genlikte',0),('düzen sürüyor.',1)] if tr else [('At small amplitude',0),('order persists.',1)],
        g=['%5 ve %10 enerji düzeyindeki','başlangıçların tümü düzenli kaldı.'] if tr else ['All starts at energy levels of','5% and 10% stayed regular.']),
   dict(t=(20.2,27.4),k='KAOTİK BÖLGE   /   20 MİLYON DÖNÜŞ' if tr else 'CHAOTIC REGION   /   20 MILLION RETURNS',b=[('Büyük genlikte',0),('ölçek geziniyor.',2)] if tr else [('At large amplitude',0),('the scale wanders.',2)],
        g=['Kaçış görmedik. Sonsuza dek sınırlı','kalacağını da göstermedik.'] if tr else ['We saw no escape. We have not shown','that it stays bounded forever.']),
   dict(t=(27.4,33.6),k='KOŞULLU SONUÇ   /   KAM KURAMI' if tr else 'CONDITIONAL RESULT   /   KAM THEORY',b=[('Yörüngeye çok yakın',0),('çoğu başlangıç için',0),('döngü sonsuz olabilir.',1)] if tr else [('Very near the orbit,',0),('most starts may',0),('cycle forever.',1)],
        g=['Koşul: sayıların aralık aritmetiğiyle','kesin olarak doğrulanması.'] if tr else ['Condition: interval arithmetic must','confirm the numbers rigorously.']),
   dict(t=(33.6,40),k='ANA BULGU   /   32 KİPLİ MODEL' if tr else 'MAIN FINDING   /   32-MODE MODEL',b=[('Döngü sürebilir,',0),('her başlangıç için',0),('gösterilmedi.',1)] if tr else [('The cycle can last,',0),('but this is not shown',0),('for every start.',1)],
        g=['Sonsuz sayıda kip ve tam altı boyutlu','denklemler için soru açık.'] if tr else ['The question is open for infinitely many modes','and the full six-dimensional equations.'])]
def surf(im):
    a=np.array(im.convert('RGBA')).astype(np.uint16);al=a[...,3:4];rgb=(a[...,:3]*al+127)//255;b=np.dstack([rgb[...,2],rgb[...,1],rgb[...,0],al[...,0]]).astype(np.uint8).copy();return ca.ImageSurface.create_for_data(bytearray(b.tobytes()),ca.FORMAT_ARGB32,Wd,Ht,Wd*4)
def yaz(d,x,y,s,f,c,a='ls'):d.text((x,y),s,font=f,fill=c+(255,),anchor=a)
def zemin():
    y,x=np.mgrid[0:Ht,0:Wd].astype(np.float32);g=np.zeros((Ht,Wd,3),np.float32);g[:]=(5,17,38)
    r=np.exp(-(((x-1340)/760)**2+((y-470)/520)**2));g+=r[...,None]*np.array((8,32,48),np.float32);r=np.exp(-(((x-520)/620)**2+((y-900)/420)**2));g+=r[...,None]*np.array((8,18,34),np.float32)
    v=np.clip(1.08-.42*(((x-960)/1100)**2+((y-540)/760)**2),.45,1);g*=v[...,None];rg=np.random.default_rng(97);st=np.zeros((Ht,Wd),np.float32)
    for _ in range(520):st[rg.integers(Ht),rg.integers(Wd)]+=rg.uniform(20,110)
    for _ in range(60):
        cv2.circle(st,(int(rg.integers(Wd)),int(rg.integers(Ht))),1,float(rg.uniform(120,255)),-1)
    st=st+3*cv2.GaussianBlur(st,(0,0),3);g+=st[...,None]*np.array((.55,.8,.95),np.float32);g+=rg.uniform(-.8,.8,g.shape).astype(np.float32);return Image.fromarray(np.clip(g,0,255).astype(np.uint8))
def baslik(im):
    d=ImageDraw.Draw(im);yaz(d,187,91,L['seri'],FN('m',29),LG);yaz(d,1718,91,L['mk'],FN('m',27),LG,'rs');yaz(d,1820,95,'97',FN('B',45),TE,'rs');d.line((1747,61,1747,95),fill=(90,120,140),width=2);return im
bg=surf(baslik(zemin()))
def sahne(i):
    s=S[i];im=Image.new('RGBA',(Wd,Ht),(0,0,0,0));d=ImageDraw.Draw(im);uc=len(s['b'])==3;fs=(74 if i==4 else 82) if uc else 72;lh=(90 if i==4 else 98) if uc else 88
    yaz(d,106,250,s['k'],FN('m',31),OR);y=386 if uc else 380
    for t,c in s['b']:yaz(d,102,y,t,FN('b',fs),(WH,TE,OR)[c]);y+=lh
    y=y-lh+60 if uc else y-lh+66
    d.rounded_rectangle((104,y-2,218,y+2),2,fill=OR+(255,));y+=82
    for g in s['g']:yaz(d,106,y,g,FN('t',37),BT);y+=54
    if i in(0,5):
        yaz(d,106,886,L['say'],FN('b',36),WH);d.line((104,930,1819,930),fill=(120,140,160,150),width=2);yaz(d,106,1002,L['alt'],FN('b',37 if tr else 35),OR)
    else:yaz(d,106,998,L['say'],FN('b',36),WH);yaz(d,1819,997,L['th'],FN('t',29),LG,'rs')
    cx=1392
    if i in(0,5):yaz(d,cx,740,('8:1   ·   Şematik yüzey' if tr else '8:1   ·   Surface schematic'),FN('m',28),LG,'ms')
    if i==1:
        yaz(d,cx,262,'Dönüş haritasındaki 32 kip' if tr else 'The 32 modes of the return map',FN('b',34),WH,'ms');d.ellipse((1150,822,1166,838),outline=TE+(255,),width=3);yaz(d,1182,840,'pozitif enerji' if tr else 'positive energy',FN('t',29),TE);d.ellipse((1450,820,1470,840),fill=OR+(255,));yaz(d,1486,840,'ölçek kipi, negatif' if tr else 'scale mode, negative',FN('t',29),OR)
    if i==2:
        yaz(d,982,262,'Düzeyine göre 32 başlangıcın durumu' if tr else 'What became of 32 starts at each level',FN('b',34),WH)
        for q,l in enumerate(('%5','%10','%15','%20','%30','%40') if tr else('5%','10%','15%','20%','30%','40%')):yaz(d,1050+138*q,778,l,FN('m',28),LG,'ms')
        yaz(d,1395,836,'İç kip enerjisi / yörünge kipi enerjisi' if tr else 'Internal-mode energy / orbit-mode energy',FN('t',29),LG,'ms')
        for x,c,l in((1000,TE,'düzenli' if tr else 'regular'),(1290,(150,170,185),'belirsiz' if tr else 'unclear'),(1560,OR,'kaotik' if tr else 'chaotic')):d.rounded_rectangle((x,878,x+26,904),5,fill=c+(255,));yaz(d,x+42,902,l,FN('t',29),c)
        yaz(d,106,y+76,'64 / 64',FN('B',76),TE)
    if i==3:
        yaz(d,982,262,'Ölçek kipinin eylemi / başlangıç değeri' if tr else 'Action of the scale mode / initial value',FN('b',34),WH)
        for q in(.5,1,1.5):yaz(d,964,int(Y3(q))+9,('%g'%q).replace('.',',' if tr else '.')+'×',FN('m',26),LG,'rs')
        for q in(0,5,10,15,20):yaz(d,int(X3(q)),776,str(q),FN('m',26),LG,'ms')
        yaz(d,1390,836,'Milyon dönüş' if tr else 'Million returns',FN('t',29),LG,'ms');yaz(d,1390,892,'Birbirine çok yakın sekiz başlangıç' if tr else 'Eight starts very close to each other',FN('t',29),OR,'ms')
    if i==4:
        yaz(d,1395,262,'Üç sayısal koşul' if tr else 'Three numerical conditions',FN('b',34),WH,'ms')
        R=[('Doğrusal kararlılık' if tr else 'Linear stability','| |λ|−1 | ≤ 1,4·10⁻¹⁴' if tr else '| |λ|−1 | ≤ 1.4·10⁻¹⁴'),('En yakın rezonans' if tr else 'Nearest resonance','9,1·10⁻⁶ > 0' if tr else '9.1·10⁻⁶ > 0'),('Burulma' if tr else 'Twist','σ_min = 1,30 > 0' if tr else 'σ_min = 1.30 > 0')]
        for q,(a,b) in enumerate(R):
            yy=400+140*q;yaz(d,1080,yy,a,FN('t',33),WH);ax=1810
            if 'σ_min' in b:b=b.replace('σ_min','σₘᵢₙ')
            yaz(d,ax,yy,b,FN('t',33),TE,'rs');d.line((985,yy+52,1810,yy+52),fill=(110,140,160,110),width=2)
        yaz(d,1395,838,'Çift duyarlıklı hesap; henüz kanıt değil.' if tr else 'Double-precision results, not yet a proof.',FN('t',30),OR,'ms')
    return im
X3=lambda q:982+783*q/20;Y3=lambda q:722-388*(q-.4)/1.5
TX=[surf(sahne(i)) for i in range(6)]
ez=lambda x:(lambda x:x*x*(3-2*x))(min(max(x,0),1))
def isik(c,x,y,r,col,a):
    g=ca.RadialGradient(x,y,0,x,y,r);g.add_color_stop_rgba(0,*c_(col,a));g.add_color_stop_rgba(1,*c_(col,0));c.set_source(g);c.arc(x,y,r,0,7);c.fill()
def elipsoid(c,t,al,cy=495):
    cx=1392;ro=-.10+.05*math.sin(.5*t);sc=1+.045*math.sin(2*math.pi*t/3.2);A=396;B=A/8*1.28*(1+.10*math.sin(2*math.pi*t/3.2));isik(c,cx,cy,430,(20,120,150),.30*al);co,si=math.cos(ro),math.sin(ro)
    P=lambda x,y:(cx+co*x-si*y,cy+si*x+co*y)
    for k,(r1,r2,an,col) in enumerate(((410*sc,120,.10,(80,150,190)),(410*sc,130,-.28,(170,150,130)))):
        c.save();c.translate(cx,cy);c.rotate(an+.02*math.sin(t));c.scale(r1,r2);c.arc(0,0,1,0,7);c.restore();c.set_source_rgba(*c_(col,.42*al));c.set_line_width(1.4);c.stroke()
    u=np.linspace(0,math.pi,70);c.set_line_width(1.1);ph=.55*t
    for k in range(28):
        f=2*math.pi*k/28+ph;z=math.sin(f);c.set_source_rgba(*c_(TE,al*(.62 if z>0 else .17)))
        for j,q in enumerate(u):
            p=P(-A*math.cos(q),B*math.sin(q)*(math.cos(f)*.97+.18*z));(c.line_to if j else c.move_to)(*p)
        c.stroke()
    for q in np.linspace(.12,math.pi-.12,44):
        w=B*math.sin(q);x=-A*math.cos(q);c.set_source_rgba(*c_(TE,.40*al))
        for j,f in enumerate(np.linspace(0,2*math.pi,26)):
            p=P(x+.13*w*math.sin(f),w*math.cos(f));(c.line_to if j else c.move_to)(*p)
        c.stroke()
    for s in(1,-1):
        q=math.pi/2+s*(.35+.55*(.5+.5*math.sin(2*math.pi*t/3.2)));w=B*math.sin(q);x=-A*math.cos(q);c.set_source_rgba(*c_(OR,.95*al));c.set_line_width(2.6)
        for j,f in enumerate(np.linspace(0,2*math.pi,40)):
            p=P(x+.2*w*math.sin(f),w*1.03*math.cos(f));(c.line_to if j else c.move_to)(*p)
        c.stroke();f=2.1*t;p=P(x+.2*w*math.sin(f),w*1.03*math.cos(f));isik(c,*p,20,OR,.8*al);c.set_source_rgba(1,.95,.85,al);c.arc(*p,4.5,0,7);c.fill()
    for s in(1,-1):p=P(s*A,0);isik(c,*p,26,TE,.6*al);c.set_source_rgba(.9,1,1,al);c.arc(*p,4,0,7);c.fill()
def daire(c,t,al):
    cx,cy,R=1392,535,232;isik(c,cx,cy,380,(20,110,140),.28*al);c.set_line_width(1.6);c.set_source_rgba(*c_((150,190,205),.55*al));c.arc(cx,cy,R,0,7);c.stroke();c.set_source_rgba(*c_((120,150,170),.25*al));c.move_to(cx-R,cy);c.line_to(cx+R,cy);c.move_to(cx,cy-R);c.line_to(cx,cy+R);c.stroke()
    n=1+32*ez(t/2.6);wf=V['wf']
    for j in list(range(7))+list(range(8,32))+[7]:
        if j!=7 and j>n:continue
        a=V['th'][j]+.5*wf[j]/abs(wf).max()*t*1.0;x,y=cx+R*math.cos(a),cy-R*math.sin(a)
        if j==7:
            q=ez((t-1.6)/.8);p=1+.18*math.sin(4*t);isik(c,x,y,46*p,OR,.75*al*q);c.set_source_rgba(*c_(OR,al*q));c.arc(x,y,12.5,0,7);c.fill();c.set_line_width(2);c.set_source_rgba(*c_(OR,.7*al*q));c.move_to(cx,cy);c.line_to(x,y);c.stroke()
        else:c.set_source_rgba(*c_((7,28,48),al));c.arc(x,y,8,0,7);c.fill_preserve();c.set_source_rgba(*c_(TE,al));c.set_line_width(3);c.stroke()
    c.set_source_rgba(1,1,1,al);c.arc(cx,cy,4,0,7);c.fill()
def cubuk(c,t,al):
    a,b,k=[32,32,27,30,22,15],[0,0,3,1,6,6],[0,0,2,1,4,11];y0,h=738,412/32;isik(c,1392,540,420,(20,110,140),.22*al)
    for q in range(6):
        e=ez((t-.35-.18*q)/1.3);x=1050+138*q-41;y=y0
        for v,col,o in((a[q],TE,.92),(b[q],(150,170,185),.75),(k[q],OR,.95)):
            for i in range(v):
                m=(y0-y)/h
                if m<32*e:c.set_source_rgba(*c_(col,o*al));c.rectangle(x,y-h+2.4,82,h-3.4);c.fill()
                y-=h
def gez(c,t,al):
    isik(c,1392,540,420,(20,110,140),.22*al);c.set_line_width(1.3)
    for q in(.5,1,1.5):c.set_source_rgba(*c_((120,150,170),(.55 if q==1 else .25)*al));c.move_to(982,Y3(q));c.line_to(1765,Y3(q));c.stroke()
    for q in(0,5,10,15,20):c.set_source_rgba(*c_((120,150,170),.18*al));c.move_to(X3(q),334);c.line_to(X3(q),722);c.stroke()
    o=kz['ort'][:,7]/kz['I0'][7];n=len(o);o=np.vstack([np.ones(8),o]);x=np.r_[0,(np.arange(n)+.5)*.5];m=20*ez((t-.4)/4.6)
    for e in range(8):
        xx=np.r_[x[x<m],m];yy=np.interp(xx,x,o[:,e]);co=OR if e%2 else (255,214,160)
        for w,aa in((9,.10),(3,.95)):
            c.set_line_width(w);c.set_source_rgba(*c_(co,aa*al));c.set_line_join(ca.LINE_JOIN_ROUND)
            for j in range(len(xx)):(c.line_to if j else c.move_to)(X3(xx[j]),Y3(yy[j]))
            c.stroke()
        isik(c,X3(m),Y3(yy[-1]),16,co,.7*al);c.set_source_rgba(1,.97,.9,al);c.arc(X3(m),Y3(yy[-1]),4,0,7);c.fill()
def kosul(c,t,al):
    isik(c,1392,520,420,(20,110,140),.24*al)
    for q in range(3):
        e=ez((t-.6-.55*q)/.6);x,y=1020,388+140*q;c.set_line_width(3);c.set_source_rgba(*c_(TE,.85*al*e));c.arc(x,y,23,0,7);c.stroke();c.set_line_width(4.5);c.set_line_cap(ca.LINE_CAP_ROUND);c.move_to(x-10,y+1);c.line_to(x-2,y+9);c.line_to(x+12,y-8);c.stroke();isik(c,x,y,46,TE,.25*al*e)
GR=[elipsoid,daire,cubuk,gez,kosul,elipsoid]
def kare(fr):
    t=fr/FPS;s=ca.ImageSurface(ca.FORMAT_RGB24,Wd,Ht);c=ca.Context(s);c.set_source_surface(bg);c.paint()
    # amblem
    for k in range(3):c.save();c.translate(126,81);c.rotate(math.pi/3*k+.0);c.scale(31,11.5);c.arc(0,0,1,0,7);c.restore();c.set_source_rgba(*c_(TE,.85));c.set_line_width(1.8);c.stroke()
    c.set_source_rgba(*c_(OR));c.arc(126,81,4,0,7);c.fill()
    px=97+1725*t/DUR;c.set_line_width(2);c.set_source_rgba(*c_((110,140,160),.45));c.move_to(97,140);c.line_to(1822,140);c.stroke();c.set_source_rgba(*c_(TE,.95));c.move_to(97,140);c.line_to(px,140);c.stroke()
    for x in S[1:]:
        q=97+1725*x['t'][0]/DUR;c.set_source_rgba(*(c_(TE,.95) if q<px else c_((110,140,160),.8)));c.arc(q,140,3.6,0,7);c.fill()
    isik(c,px,140,20,TE,.8);c.set_source_rgba(.85,1,1,1);c.arc(px,140,4,0,7);c.fill()
    for i,x in enumerate(S):
        a,b=x['t']
        if a<=t<b or (i==5 and t>=a):
            al=min(ez((t-a)/.55),1 if i==5 else ez((b-t)/.4));al=1 if i==0 and t<.0 else al;GR[i](c,t if i in(0,5) else t-a,al);c.set_source_surface(TX[i],0,10*(1-ez((t-a)/.7)));c.paint_with_alpha(al)
    if t>DUR-.7:c.set_source_rgba(.02,.05,.1,ez((t-DUR+.7)/.7)*.0);c.paint()
    return bytes(s.get_data())
if __name__=='__main__':
    if len(sys.argv)>2:
        for f in map(float,sys.argv[2].split(',')):
            a=np.frombuffer(kare(int(f*FPS)),np.uint8).reshape(Ht,Wd,4)[...,:3];cv2.imwrite('k_%s_%04.1f.jpg'%(D,f),a,[1,92])
    else:
        ad={'tr':'Makale_97_Ozet_TR.mp4','en':'Paper_97_Summary_EN.mp4'}[D]
        p=subprocess.Popen(['ffmpeg','-v','error','-y','-f','rawvideo','-pix_fmt','bgr0','-s','1920x1080','-r','30','-i','-','-i','ses.wav','-c:v','libx264','-preset','medium','-crf','17','-pix_fmt','yuv420p','-c:a','aac','-b:a','256k','-movflags','+faststart','-t','40',ad],stdin=subprocess.PIPE)
        for f in range(DUR*FPS):p.stdin.write(kare(f))
        p.stdin.close();p.wait();print('bitti',ad)
