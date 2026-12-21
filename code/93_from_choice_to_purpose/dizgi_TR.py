from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from xml.sax.saxutils import escape
import csv, sys
from pathlib import Path
import os
import reportlab.rl_config
reportlab.rl_config.warnOnMissingFontGlyphs=1
os.chdir(Path(__file__).resolve().parent)
W,H=A4
L=43;R=W-L;W0=R-L
c=Canvas('H93_TR.pdf',pagesize=A4,pageCompression=1)
c.setTitle('Seçimden amaca, amaçtan kaynağa | Makale 93 • Sürüm 1.0')
c.setAuthor('Tolga Hakani')
c.setSubject('TH-000 • Altıncı basamak | Literatür incelemesi, tam sayım ve deney önerisi • DOI 10.5281/zenodo.25483030')
for name,font in [('N','noto/NotoSans-Regular'),('NB','noto/NotoSans-Bold'),('T','liberation/LiberationSerif-Regular'),('TB','liberation/LiberationSerif-Bold'),('M','dejavu/DejaVuSans')]:
 fm.registerFont(TTFont(name,'/usr/share/fonts/truetype/'+font+'.ttf'))
fm.registerFontFamily('N',normal='N',bold='NB')
fm.registerFontFamily('T',normal='T',bold='TB')
ink='#152D42';fg='#20374A';teal='#006B64';mute='#4D6576';line='#CBD9DF';green='#EAF6F3';rust='#A54727';yellow='#FFF1E9';white='#FFFFFF'; pale='#F3F6F8'
def panel(x,y,w,h,color):
 c.setFillColor(HexColor(color));c.rect(x,H-y-h,w,h,fill=1,stroke=0)
def label(x,y,s,font='N',fs=10,col=ink,align='l'):
 c.setFont(font,fs);c.setFillColor(HexColor(col))
 if align=='c' and (x-fm.stringWidth(s,font,fs)/2<L-1 or x+fm.stringWidth(s,font,fs)/2>R+1): print('Centered label',s)
 if align=='r': c.drawRightString(x,H-y,s)
 elif align=='c':c.drawCentredString(x,H-y,s)
 else:c.drawString(x,H-y,s)
 if align=='l' and x+fm.stringWidth(s,font,fs)>R+1: print('Wide text',s)
def rule(x,y,x1,y1,color=line,w=.7):
 c.setStrokeColor(HexColor(color));c.setLineWidth(w);c.line(x,H-y,x1,H-y1)
def para(t,x,left,width,fs=10.4,lh=15.4,col=fg,font='N',dry=False):
 s=ParagraphStyle('p',fontName=font,fontSize=fs,leading=lh,textColor=HexColor(col),spaceBefore=0,spaceAfter=0,splitLongWords=False,allowWidows=1)
 for ch in '−≤≥θτΔβδ²→λ∈≠×≈∫√∑αργε±ₙ₊₀₁₂ₐₛₘ₋ℤμηℓᵣ': t=t.replace(ch,'<font name="M">'+ch+'</font>')
 obj=Paragraph(t,s);_,h=obj.wrap(width,1000)
 if not dry:obj.drawOn(c,x,H-left-h)
 return h
def body(t,fs=10.7,lh=16.25,after=11,col=fg):
 global y
 y+=para(t,L,y,W0,fs,lh,col)+after
def head(t):
 global y
 y+=17;label(L,y,t,'NB',12,teal);y+=8
def math(t):
 global y
 panel(L,y,W0,32,pale);label(W/2,y+21,t,'M',11.6,ink,'c');y+=41
def note(title,t,kind=0):
 global y
 color=teal if not kind else rust
 h=para(t,L+14,y+25,W0-28,10.1,14.8,fg,'N',True)+39
 panel(L,y,W0,h,green if not kind else yellow);panel(L,y,2.8,h,color)
 label(L+14,y+17,title,'NB',10.5,color)
 para(t,L+14,y+24,W0-28,10.1,14.8,fg);y+=h+10
def table(widths,rows,fs=9.6,gap=6):
 global y
 fs+=0.23;gap+=0.75
 assert abs(sum(widths)-W0)<.01
 for j,row in enumerate(rows):
  hh=max(para(a,0,0,w-14,fs,fs*1.4,font='NB' if not j else 'N',dry=True) for a,w in zip(row,widths))+gap*2
  panel(L,y,W0,hh,ink if j==0 else (pale if j%2 else white))
  x=L
  for k,(a,w) in enumerate(zip(row,widths)):
   para(a,x+7,y+gap-1,w-14,fs,fs*1.4,white if not j else teal if k==0 else fg,'NB' if not j or k==0 else 'N')
   x+=w
  y+=hh
  if j:rule(L,y,R,y)
 y+=10
def start(n,sub,title):
 global y,pn
 pn=n;c.bookmarkPage('p'+str(n));c.addOutlineEntry(title,'p'+str(n))
 label(L,34,'DÖNGÜSEL KOZMOLOJİ SERİSİ    /    MAKALE 93','NB',8.3,teal)
 label(R,34,'TH-000     •     ALTINCI BASAMAK','NB',8.3,mute,'r');rule(L,46,R,46)
 label(L,72,sub.upper().replace('İ','İ'),'NB',9,rust)
 label(L,106,title,'TB',23.3,ink)
 y=121
def done():
 print('page',pn,round(y))
 rule(L,H-45,R,H-45);label(L,H-26,'Tolga Hakani     /     21 Aralık 2026     /     Sürüm 1.0     /     DOI 10.5281/zenodo.25483030','N',8.6,mute)
 label(R,H-26,str(pn)+'   /   31','NB',9,teal,'r')
 c.showPage()
def lead(t):
 body(t,13.5,18.7,14,ink)
def small(t):
 body(t,9.6,14,10,mute)
def title(t):
 global y
 label(L,y+9,t,'NB',9.2,mute);y+=26
def proof(t):
 body(t,10.8,16.2,10)
start(1,'ARAŞTIRMA MAKALESİ    /    SÜRÜM 1.0','Seçimden amaca, amaçtan kaynağa')
title('Tolga Hakani    •    Kısmi belleğin kaynağı ve bir kaydın denetlenebilirliği')
lead('Bir arşiv düşünelim. Verdiği yanıtı artık değiştiremiyoruz. Yanıtın hangi durumda güvenilir olduğunu bilmek için yine de bir bedel öder miyiz?')
body('Bu soru iki ayrı çıkarımı sınamaya yarar. Bir kişi geçmişteki bir hatayı denetlemeye değer veriyor olabilir. Aynı tercihi, hataya ilişkin bilgiyi en yüksek düzeye çıkaran sabit bir kural da üretebilir. Kıymaz’ın kişisel olmayan tasarımcı itirazından [51] hareketle, bu iki çıkarımı ayrı ayrı inceleyeceğiz.')
head('Öz')
proof('Eşit sıklıkta sorulan iki soru, ikili bir uyarı ve yanıtın hata göstergesi için bir karşılaştırma kuruyoruz. İlk modelde 256 kodun 24’ü aynı başarı ve uyarı sıklığını verir. Bu grubun iki alt sınıfı, karesel kayıpta farklı uyarı değeri taşır. Karar eşiğini değiştirmek bu sıralamayı tersine çevirebilir.')
proof('İkinci modelde üç değişkenin ikili dağılımlarını da sabit tutuyoruz. Soru ile uyarıyı birlikte görmenin ek değerini tek bir bağıntıyla hesaplıyoruz. Bu değer bir düzende 9/4100, ötekinde sıfırdır. Böylece yalnız toplamları kullanan bir kural ile bağlama göre bilgiye değer veren bir kural farklı öngörüler üretir.')
note('Ana sav','Bir amaç önerisi, hangi koşullarda farklı bir seçime yol açacağını önceden belirlediği ölçüde sınanabilir. Her koşulda aynı seçim dağılımını üreten kişisel ve kişisel olmayan açıklamaları ayırmak için başka bir gözlem gerekir.')
proof('İki kayıtta aynı izi veren aktarım ve ortak neden modellerini bir işaret müdahalesiyle ayırıyoruz. Müdahaleyi bilmenin eski kayda kattığı değer, ideal koşullarda aktarım etkisinin karesiyle orantılıdır. Bir etiket hatası veya her iki kolda 1/32 oranında seçici kayıp, örneğimizde aktarım izlenimi verebilir.')
head('TH-000 ile bağlantı')
proof('Makale 92 [75] bir tercihten amaca ve kaynağa giden çıkarımları ayırdı. Burada altıncı basamağın “Neden bu amaç?” sorusunu hata denetimi üzerinden inceliyoruz. Altı önerme (s. 12–21), Kural Önceliği Hipotezi [76] ile kısmi belleğin kaynağı [77] arasındaki açıklama koşullarını yeniden değerlendirmemizi sağlıyor.')
small('<b>Kanıt düzeyi.</b> Kuramsal model, cebirsel türetim ve sonlu sayım. İnsan deneyi, kübit ölçümü veya kozmolojik veri analizi yapılmadı. Yaratıcının varlığına ya da yokluğuna olasılık atanmadı.')
small('<b>Anahtar kelimeler</b> &nbsp; Kısmi bellek, doğrulanabilirlik, amaç çıkarımı, bilgi değeri, kuantum kayıtları, tasarım argümanı.')
done()
start(2,'01    /    FELSEFİ ÇERÇEVE','Tasarım kabul edilirse ne değişir?')
lead('Kişisel bir yaratıcı görüşünü savunmanın en zor sınamalarından biri, tasarım varsayımını karşı tarafa da tanımaktır.')
head('Görüş')
proof('Geçmişin izi kadar, o izin yanlış olabileceğini anlama olanağı da değerlidir. Yanılabilir bir gözlemci için hata denetimi, gerekçeli inanç kurmanın araçlarından biridir [16, 46]. Bir yaratıcı, sınırlı gözlemcilerin doğruyu araştırabilmesini amaçlıyorsa, aynı doğruluk ve kaynak maliyetinde, hatalarını denetleyebildikleri bir düzeni tercih etmesi beklenebilir. Bu beklentiyi ek bir öncül olarak öneriyoruz.')
proof('Bu savı güçlendirmek için doğrulanabilirliğin niçin değerli olduğunu sonucu görmeden açıklamak gerekir. İlahi eyleme ilişkin öncüller [52–54] bu stratejiyi örnekler. Donahue [54] yaşamın nesnel değerine başvurur. Yaşamın değerinden bütün kayıtların doğrulanabilir olması gerektiği çıkmaz. Gizlilik, kaynak sınırı ve başka amaçlar bu beklentiyi değiştirebilir.')
head('Karşı görüş')
proof('<a color="#006B64" href="https://dergipark.org.tr/tr/download/article-file/1491122"><b>Tufan Kıymaz [51, s. 4, 6]</b></a> bilinci kişi olmanın gerekli koşulu olarak alır. Yapay zekâ benzetmesiyle geliştirdiği kişisel olmayan üstün tasarımcı, bir evrenin tasarlanması ile tasarımcının kişi olması arasında mantıksal bir boşluk bırakır. Bu, günümüzdeki bir yazılımın evreni kurduğu iddiasını gerektirmez.')
proof('Kıymaz [51, s. 9–10] kişisel olmayan bir kaynağın niçin bir şey yaratacağı sorusunu da ele alır. Bu soru tartışmayı hassas ayardan varlığın kökenine taşır. Kişisel kaynağın nedenlerini açıklamadan bırakırken kişisel olmayan kaynağın bütün gerekçelerini istemek iki tarafa farklı yük bindirir. Yazarın töz ikiciliği ve basit ruhlara ilişkin koşullu yanıtı [51, s. 12] burada varsayılmıyor.')
note('Bu makalenin eklediği soru','İki taraf aynı düzeni açıklayabiliyorsa, önceden belirlenmiş koşulların hangisinde farklı bir seçim öngörürler? Kıymaz’ın düşünce deneyini bu soruya uyarlıyoruz. Aşağıdaki denklemler bu makalenin modeline aittir.')
small('Tasarım lehindeki Türkçe tartışma için [50], alternatifler için [47, 48, 55] incelenebilir. Kıymaz’ın itirazı, kişisel bir yaratıcının bulunmadığı sonucunu da vermez.')
done()
start(3,'02    /    AMAÇ ÇIKARIMI','Bir tercihin açıklama gücü')
lead('Aynı seçimi yapan iki sistemin farklı gerekçeleri olabilir. İkinci bir koşul tasarlamak, ancak rakiplerin cevaplarını önceden sınırlarsak işe yarar.')
proof('Ters planlama ve ödül öğrenmesi, gözlenmiş davranıştan bir hedef çıkarırken kullanılan varsayımları görünür kılar [10, 12, 13, 40, 41, 45]. Özellikle yanlış inanç, farklı yarar ve farklı karar yordamı aynı eylemi üretebilir. Yardımcı gözlemler ve eylem sonuçlarına müdahale bu belirsizliği bazı modellerde azaltır [42–44].')
head('İki model için ayırma ölçütü')
proof('Bir sınama koşulunu e ile gösterelim. Birbirinden bağımsız gerekçelerle sınırlandırılmış iki model, uyarıyı satın alma olasılıkları için p₁(e) ve p₂(e) değerlerini versin. Sonlu bir koşul kümesinde en elverişli tek sınamanın ayrım gücü şöyledir.')
math('L = maxₑ |p₁(e) − p₂(e)|       •       En iyi sınıflama başarısı = (1 + L) / 2')
proof('Sınıflama hesabında iki yapay modelden biri eşit olasılıkla seçilir. Bir koşulda p₁ daha büyükse alımı birinciye, almamayı ikinciye atamak ortalama [p₁ + (1 − p₂)]/2 başarı verir. Ters sıralamada etiketler değişir. Bu, iki Bernoulli dağılımının toplam değişim uzaklığıdır. Model etiketlerinin deneydeki sıklığı metafizik bir önsel değildir.')
table([137,W0-137],[['Model farkı','Hangi sonuca izin verir?'],['L = 0','Seçim dağılımları aynıysa bu deneyde en iyi tek gözlem başarısı %50’dir. Aynı yasadan bağımsız tekrarlar da eşitliği korur.'],['L &gt; 0','En az bir koşul iki modeli ayırır. Örneklem büyüklüğü, etki ve ölçüm hatası yine önem taşır.'],['Serbest rakip','Rakip her koşul için aynı p değerini kopyalayabiliyorsa ayrım kapanır. Modellerin kapsamı ve ayarlanabilir parametreleri önce yazılmalı.']],9.4,5)
proof('Bir uyarıdan ne kadar bilgi edinildiğini ölçmek ile o bilgi için bedel ödeme kararını öngörmek farklı görevlerdir. İlki için hata olasılıkları yeterlidir. İkincisi için ayrıca insanın ya da programın bu kazanca nasıl karşılık vereceği belirtilmelidir.')
note('Kıymaz’ın itirazının sınanabilir karşılığı','Bir kişi ile bir program aynı bilgi kazancını aynı fiyat kuralıyla değerlendirirse L = 0 olur. Bu eşitlik kurduğumuz iki model içindir. Bütün olası kaynakların her bakımdan eşdeğer olduğunu göstermez.',1)
done()
start(4,'03    /    KISMİ BELLEK','Eşit başarı neden yeterli olmaz?')
proof('X ile Y bağımsız, eş olasılıklı iki bittir. İki hücrenin her biri bağımsız olarak %10 olasılıkla ters döner. Hangi bitin sorulacağı, kayıt tamamlandıktan sonra eşit olasılıkla seçilir. Okuyucu alınan sözcük ve soru için en olası yanıtı verir. Eşitlikte adil kura kullanılabilir. Denetçi kodu ve hata modelini bilir. Hücreleri ve verilen yanıtı görmez.')
proof('Hata saptama ve kodlama literatüründen [1, 2] hareketle iki kod seçelim. B, X’i iki kez yazar. C, yalnız iki bit de 1 iken 1 olan mantıksal VE sonucunu iki kez yazar. Uyarı F, kopyalar uyuşmadığında 1’dir. Yanlış yanıtı W = 1 ile gösterelim. Her iki düzende de doğru yanıt olasılığı %70, uyarı %18, hem uyarı hem hata %9’dur.')
table([104,111,111,W0-326],[['Kod ve soru','İlk hata riski','Uyarı varsa','Uyarı yoksa'],['B, X','%10','%50','1/82  ≈  %1,22'],['B, Y','%50','%50','1/2  =  %50'],['C, X veya Y','%30','%50','21/82  ≈  %25,61']],9.65,5)
proof('Karesel kayıp, hata tahmini q için (W − q)²’dir. Gerçek koşullu olasılıklarla uyarı öncesi ve sonrası tahminler q ve q′ ise beklenen kayıp azalması G = E[(q′ − q)²] olur. Çapraz terim, son gözlemler verildiğinde W − q′ ortalama sıfır olduğu için kaybolur [3, 4, 20, 21, 24].')
proof('Örneğin B’de X sorulmuşsa, uyarı yokken iki kopya da doğru veya ikisi de yanlıştır. İkinci durumun koşullu olasılığı 0,01 / (0,81 + 0,01) = 1/82 olur. Kopyalar Y hakkında hiçbir bilgi vermez.')
head('256 kodun tamamında ne gördük?')
proof('Dört girdinin her biri dört sözcükten birine yazılabilir. Tüm 4⁴ kod için uyarı, alınan sözcüğün hatasız kodda hiç üretilememesidir. Aynı %70 başarı ve %18 uyarı oranına sahip 24 kodun 8’i, X ile Y’nin yer değiştirmesine izin verirsek B ile aynı riskleri verir. Kalan 16 kod C ile aynı riskleri verir. Soru gizliyken iki grupta G = 9/1025’tir. Soru biliniyorken sırasıyla 18/1025 ve 9/1025 bulunur.')
note('İlk örneğin sınırı','Bu 24 kodda soru başına başlangıç riskleri de eşlenince iki katlık ayrım kaybolur. Yalnız bu risklerin eşitsizliğine duyarlı basit bir kural da B’yi seçebilir. Sayfa 6’daki ikinci düzen bu açıklamayı denetler.')
small('İkili kayıp tek bileşen için yazılmıştır. G, doğru yanıtlardaki yüzde artış değildir. Hata alarmını tek başına ödüllendirmek, sürekli 00 yazan ve %19 uyarı veren boş arşivi de ödüllendirebilir [11].')
done()
start(5,'04    /    KARARIN MALİYETİ','Uyarının değeri hangi noktada tersine döner?')
proof('Karar kuramı, bir sinyalin değerini hangi kararı değiştirdiğiyle ilişkilendirir [18, 19, 22, 25–28, 72]. Geçmişteki yanıt sabit kalsın. Ayrı bir değerlendirme görevinde hatayı gözden kaçırmak bir birim, kaydı incelemeye ayırmak τ birim kayıp getirsin. En düşük beklenen kayıp m(q) = min(q, τ) olur. Uyarının ek değeri bu kaybın beklenen azalmasıdır.')
math('V(τ) = E[min(q, τ) − min(q′, τ)]       •       G = 2 ∫₀¹ V(τ) dτ')
proof('İntegral eşitliği, iki kat integralin tek q için 2q − q² vermesinden ve önceki ile sonraki ortalama risklerin eşitliğinden çıkar. Soru kimliği zaten bilindiğinde tam eşleşmiş uyarı için aşağıdaki eğriler elde edilir.')
import sina as sim
from fractions import Fraction as Q
zb,zc=map(sim.joint,(sim.B,sim.C))
def gplot():
 global y
 x0=L+48;x1=R-13;bot=y+157;ht=134
 def cx(u):return x0+(x1-x0)*float(u)*2
 def cy(u):return bot-ht*float(u)/.04
 for i in range(5):
  yy=cy(i*.01);rule(x0,yy,x1,yy);label(x0-7,yy+3,('%.2f'%(i*.01)).replace('.',','),'N',8.2,mute,'r')
 for i in range(6):label(cx(i/10),bot+15,str(i*10)+'%','N',8.7,mute,'c')
 pts=list(map(Q,['0','1/82','1/10','1/5','21/82','51/182','3/10','2/5','1/2']))
 u=Q(51,182);c.setDash(2,2);rule(cx(u),cy(.04),cx(u),bot,mute,1);c.setDash()
 for z,color in [(zb,teal),(zc,rust)]:
  def val(t):return sim.values(z,t)[1]
  for a,b in zip(pts,pts[1:]):rule(cx(a),cy(val(a)),cx(b),cy(val(b)),color,2)
  for k in pts[1:-1]:c.setFillColor(HexColor(color));c.circle(cx(k),H-cy(val(k)),2.35,fill=1,stroke=0)
 label(x0,y+9,'Uyarının ek değeri','NB',9,ink)
 label(x1,y+9,'B   /   X iki kez','NB',9.1,teal,'r');label(x1-101,y+9,'C   /   VE iki kez','NB',9.1,rust,'r')
 label(cx(u)-6,cy(.0365),'%28,02','NB',8.8,mute,'r')
 label((x0+x1)/2,bot+32,'İnceleme maliyetinin hatayı kaçırma maliyetine oranı','NB',8.5,mute,'c')
 y=bot+43
gplot()
small('<b>Şekil 1.</b> Eşik %20 ise B’nin ek değeri 0,027, C’ninki sıfırdır. %40’ta B için 0,009, C için 0,018 bulunur. En büyük risk %50 olduğu için bu eşikten sonra iki eğri de sıfırda kalır.')
proof('21/82 ile 0,30 arasında B için 0,045 − 0,09τ, C için 0,82τ − 0,21 elde edilir. Eşitlik τ = 51/182 verir. 1/82 ile bu kesişim arasında B öndedir. Kesişimden 1/2’ye kadar C öndedir. Bildirilen risk r eşikten yüksekse inceleme yapılsın. Bu kararın kaybına 0,1 × (W − r)² eklersek dürüst olasılık bildirimi tek en iyi seçenek olur ve iki örnekteki sıralamalar korunur.')
note('Toplam bilgi ile ek değer neden ayrılıyor?','Soru ile uyarının birlikte değeri, başlangıç riski %30 alınarak ölçülür. B’de soru etiketini silip bağımsız bir etiket eklemek C’nin gözlemini W ile birlikte taklit eder [23]. Dolayısıyla B’nin toplam değeri daha düşük olamaz. %40 eşiğinde toplamlar 0,059 ve 0,018’dir. Tersine dönen, soru öğrenildikten sonra uyarının ek değeridir.')
done()
start(6,'05    /    EŞİT RİSKLİ SINAMA','İkili karşılaştırmaların göremediği fark')
lead('İki arşivde de her soru için ilk hata riski %30 olsun. İkisinde de uyarı %18 sıklıkla gelsin ve geldiğinde ortalama hata riski %40 olsun. Hâlâ ölçülebilir bir fark kalır mı?')
proof('D ve E için dışarıdan bir durum göstergesi ekleyelim. Bu ikinci model, önceki iki hücrenin verdiği uyuşmazlık uyarısından farklı bir fiziksel düzen gerektirir. F önce üretilir. X ve Y kendi hücrelerinde saklanır. Hücreler F verildiğinde bağımsız olarak tablodaki olasılıklarla ters çevrilir. Okuyucu sorulan hücreyi döndürür. Uyarıyı yalnız denetçi sonradan görür.')
table([101,95,99,115,W0-410],[['Düzen','Soru','İlk risk','F = 1','F = 0'],['D','X','%30','%50','%25,61'],['D','Y','%30','%30','%30'],['E','X','%30','%40','%27,80'],['E','Y','%30','%40','%27,80']],9.6,5.4)
proof('Uyarı yokken riskler tam olarak 21/82, 3/10 ve E’nin iki satırında 57/205’tir. Örneğin D’de X için 0,18 × 0,50 + 0,82 × (21/82) = 0,30. Her iki düzende uyarı ve hata birlikteliği 0,072’dir. Soru S, X için +1 ve Y için −1 değerini alsın.')
head('Üç eşitlik ve bir fark')
proof('D ve E’de (S, W), (S, F) ve (W, F) çiftlerinin her birinin dağılımı aynıdır. Soru tek başına hata hakkında bilgi vermez. Uyarı tek başına iki arşivde de aynı bilgiyi verir. D’de denetçi, uyarı geldiğinde hangi soruda riskin yükseldiğini ayırabilir. E’de soruyu bilmek ek fayda sağlamaz.')
proof('10.000 deneme için beklenen sayılara bakalım. Her düzende 1.800 uyarı ve bu uyarılara eşlik eden 720 yanlış yanıt vardır. D’de bunların 450’si X, 270’i Y sorusundadır. E’de iki soruya 360’ar hata düşer. Soru etiketini kaldırdığımızda yalnız 720’yi görürüz.')
note('Ölçü değiştiğinde korunan sonuç','D’de S etiketini silip adil ve bağımsız başka bir etiket ekleyince E’nin gözlemi tam olarak üretilir. Başlangıç riskleri de aynıdır. Bu nedenle kaybı yalnızca W ve aldığı karara bağlı bir denetçi, D ile her zaman en az E’deki kadar iyi karar verebilir. Bazı eşiklerde beraberlik mümkündür.')
small('Birlikte edinilen bilgi literatürü [70, 71] bu yapının genel çerçevesini sağlar. Sayısal örnekte I(W, S | F) D’de yaklaşık 0,006876 bit, E’de sıfırdır. Aşağıdaki karesel kazanç ayrı bir ölçüdür.')
done()
start(7,'06    /    AYIRICI DENKLEM','Soru ile uyarı birlikte ne söylüyor?')
proof('S eşit olasılıkla +1 veya −1 olsun. F ikili uyarı, W ikili hata, d = P(F = 1) ve q = P(W = 1) olsun. 0 &lt; d &lt; 1 alalım. S ile F bağımsız olsun. Önce genel durumu ele alalım. qₛ, S = s verildiğinde ilk risk, aₛ aynı soru için uyarı anındaki risk, δₛ = aₛ − qₛ olsun.')
math('K = E[S(F − d)(W − q)] = d (δ₊ − δ₋) / 2')
proof('Bir soruda F = 1 gelince risk δₛ kadar değişir. F = 0 gelince riskin ortalamayı koruması için değişim −dδₛ/(1 − d) olmalıdır. İki değişimin karelerinin ağırlıklı toplamı dδₛ²/(1 − d) olur. Soru gizliyken aynı hesabı ortalama değişimle yaparız. İki kazancı çıkarınca varyans kalır.')
panel(L,y,W0,63,green);label(L+12,y+17,'Soru bilinince uyarının kazancındaki değişim','NB',10.3,teal)
label(W/2,y+43,'ΔG = G(F | S) − G(F) = d Var(δₛ)/(1 − d) = K² / [d(1 − d)]','M',12,ink,'c');y+=74
proof('Dolayısıyla ΔG = 0 ancak ve ancak iki soruda uyarının yol açtığı değişim aynıysa gerçekleşir. İlk riskler de eşitse bu, uyarının ardından sorunun hata hakkında ek bilgi vermemesiyle eşdeğerdir. K’nın işareti hangi sorunun riskinin uyarıya daha çok tepki verdiğini gösterir. Kare alınca yön bilgisi kaybolur.')
head('Yön ve kısmi eşleşme')
proof('Gerçek uyarı geldiğinde X ve Y risklerini 0,40 + 0,10θ ve 0,40 − 0,10θ seçelim. θ, −1 ile +1 arasındadır. Uyarısız riskleri başlangıcı %30 tutacak şekilde ayarlarız. D için θ = 1, E için θ = 0’dır. t olasılıkla gerçek uyarı, kalan durumda aynı sıklıkta bağımsız uyarı verilsin. Denetçi t’yi bilir, tekil eşleşmeyi görmez.')
math('K(θ,t) = 0,018 θ t                 ΔG(θ,t) = (9/4100) θ² t²')
proof('Bağımsız uyarının K’ya katkısı sıfırdır. Bu yüzden yarım eşleşme K’yı yarıya, ΔG’yi dörtte bire indirir. Tam eşleşmede D için ΔG = 0,00219512, E için sıfırdır. D’de uyarının toplam karesel kazancı soru gizliyken 9/4100, soru bilinirken 9/2050’dir.')
note('Geçerlilik alanı','Bu, tek bileşenli karesel kayıp ve belirtilen ikili deney için kesin bir özdeşliktir. Soru dağılımı dengesizse veya uyarı sıklığı soruya bağlıysa formül aynı biçimde kullanılamaz. Logaritmik kayıp için de aynı katsayı ileri sürülmez.',1)
done()
start(8,'07    /    TEK KAYITLA AYRIM','Hangi bilgi eksikse ayrım kaybolur?')
lead('Bir arşivi tanımak için üç işaretimiz var. Hangi soru soruldu, uyarı yandı mı ve yanıt yanlış mıydı? Bunlardan herhangi ikisiyle D ile E’yi ayıramayız.')
proof('Bu bölümde, önerilen davranış deneyindeki denetçiden farklı olarak, sonucu sonradan doğrulayabilen bir araştırmacı düşünelim. Araştırmacı S, F ve W’yi aynı deneme için eşleştirebilir. Eşit ön riskli modelde P, seçilen θ ve t altında (S, F, W) üçlüsünün dağılımı, P₀ ise aynı t için θ = 0 dağılımı olsun. F artık gösterilen uyarıyı ifade etsin.')
math('Z = S(2F − 1)(2W − 1)       •       P(s,f,w) − P₀(s,f,w) = Z(s,f,w) K / 2')
proof('Kanıt için X sorusunu, uyarı ve hata birlikteliğini ele alalım. Bu hücredeki olasılık farkı 0,5 × 0,18 × 0,10θt = 0,009θt, yani K/2’dir. Herhangi bir ikili dağılım sabit olduğundan tek bir etiketi değiştirmek farkın işaretini tersine çevirir. Böylece sekiz hücrenin tamamı belirlenir. Bu yapı üçlü etkileşim literatürüyle bağlantılıdır [70, 71, 73, 74].')
head('Tek gözlemde erişilebilen sınır')
proof('Toplam değişim uzaklığı TV, sekiz mutlak farkın toplamının yarısıdır. Eşit olasılıkla seçilen iki arşivi ayırmak için daha büyük olasılığı veren arşivi seçmek en iyisidir. Hücre hücre maksimumu toplamak aşağıdaki sonucu verir.')
math('TV(P,P₀) = 2|K|       •       Pₘₐₓ = 1/2 + |K| = 1/2 + √[d(1 − d) ΔG]')
table([196,91,85,W0-372],[['Gözlenen kayıt','TV','En iyi başarı','Koşul'],['Herhangi iki değişken','0','%50','D ve E'],['Üçü birlikte','0,036','%51,8','D ve E'],['Üçü birlikte, t = 0,50','0,018','%50,9','D ve E'],['Üçü birlikte, ters iki yön','0,072','%53,6','θ = +1 ve −1']],9.15,4.4)
small('Satırların her birinde kaynaklar eşit olasılıklıdır. Aksi belirtilmedikçe t = 1 alınır. Ters iki yönde ΔG eşittir. Bu iki yönün birbirinden ayrımını işaretli K farkı belirler. Yukarıdaki kareköklü eşitlik, referansın θ = 0 olduğu aile içindir.')
small('<b>İkinci denetim.</b> Sekiz hücrede olası 256 ayrı ikili karar kuralını saydık. İki arşivin toplam 20.000 birimlik olasılık tablosunda en yüksek doğru sınıflama 10.360 birimdir.')
note('Ne ölçüldü?','%51,8 iki kayıt düzenini ayırt etme başarısıdır. Yanıtlardaki %70 doğrulukla ve bir yaratıcının varlığına ilişkin herhangi bir olasılıkla karıştırılmamalıdır.',1)
done()
start(9,'08    /    KISMİ BELLEĞİN SINANMASI','Yön unutulursa ne kalır?')
lead('Uyarı kimi zaman X, kimi zaman Y için daha öğretici olsun. Bu yönü kimse görmesin. İki kayıtta yönün korunması, tek bir kaydın veremediği bir bilgi bırakabilir.')
head('Her denemede yeni yön')
proof('İki yönü θ = +1 ve θ = −1 seçelim. Tek kayıtta iki yön eşit ağırlıkla karıştığında sayfa 8’deki işaretli farklar birbirini götürür. Yön her denemede bağımsız seçiliyorsa ortak yasa her örneklem büyüklüğünde E’nin bağımsız kayıt yasasıyla aynıdır. Bu gözlemlerle en iyi ayrım %50’de kalır.')
head('İki denemede ortak yön')
proof('Şimdi aynı yönü iki deneme boyunca tutalım. Yön verildiğinde denemeler bağımsız olsun. k = 0,018t alalım. Her yönde Z’nin koşullu ortalaması sırasıyla +4k ve −4k olur. Bu nedenle ortak yön altında E[Z₁Z₂] = 16k², her seferinde yeni yön seçildiğinde ise sıfırdır.')
math('Pₒᵣₜₐₖ(a,b) − P₀(a)P₀(b) = (k²/4) Z(a) Z(b)')
proof('Burada a ve b iki ayrı üçlü kayıttır. İki çarpımı açıp eşit ağırlıkla topladığımızda doğrusal terimler gider. 64 hücrenin mutlak farklarının yarı toplamı 8k², en iyi iki kayıt başarısı 1/2 + 4k² olur. t = 1 için bu değer %50,1296’dır. Ortak yönle biriken iz son derece küçüktür.')
head('Yön önceden biliniyorsa bir kontrol hesabı')
proof('Bağımsız denemelerde θ = +1 seçeneğini θ = 0’a karşı sınayalım. Tek yönlü sınamanın yönünü önceden belirleyelim. Deneme başına Z = +1 olasılıkları 0,50 ve 0,50 + 0,036t’dir. Aşağıdaki sabit tasarımlarda binom üst kuyruklarını tam sayı aritmetiğiyle topladık.')
table([56,86,142,107,W0-391],[['t','Deneme','Ret için en az +1','Yanlış pozitif','Güç'],['1','1.196','627','%4,964','%80,071'],['0,50','4.783','2.449','%4,963','%80,009']],9.15,4.8)
small('Bunlar belirtilen işaret sayacı için yeterli örneklerdir. En küçük örneklem iddiası yoktur. Sayılar, gizli ortak yön deneyine ya da insan davranışı araştırmasına aktarılmaz. Yön aynı veriye bakılarak sonradan seçilirse tek yönlü testin hata garantisi kalmaz.')
done()
start(10,'09    /    DAVRANIŞ DENEYİ ÖNERİSİ','İnsanlar bu ayrım için bedel öder mi?')
proof('Sonucu değiştirmeyen bilgi için bedel ödendiğini gösteren çalışmalar vardır [5–9, 30, 37]. Erken öğrenme, güven, merak ve kötü haberden kaçınma aynı davranışı etkileyebilir [31–36, 39]. Hayvan deneylerindeki bilgi arayışı da [29, 38] insanın gerekçesini doğrudan belirlemez. Burada önerilen deneyi henüz yürütmedik.')
head('Hangi karar ne zaman verilir?')
proof('<b>1.</b> Bağımsız bir katılımcıya, yanıtı ve temel ödülü kesinleşmiş bir arşiv kaydı ata. Yanıt ve gerçek durum görünmesin. Olasılıkları örneklerle öğret. Arşivi, eşleşme oranını ve sorunun sonradan açıklanıp açıklanmayacağını rastgele belirle. Kişi bu üç koşulu bilsin. Soru kimliği henüz bilinmesin.')
proof('<b>2.</b> Katılımcı yalnız uyarı için en yüksek bedelini bildirsin. Bağımsız çekilen fiyat bu tutarı aşmıyorsa uyarıyı o fiyata alsın. Açık kolda soru kimliği, satın alma kararından bağımsız biçimde açıklansın. Uyarı sonraki bir ödülü veya kararı değiştirmesin. Tek bağlayıcı seçim kullanılsın.')
proof('<b>3.</b> Ana grupta arşivi dışarıdan ata, ayrı bir grupta seçim hakkı ver. Birincil karşılaştırmayı atama grubuyla sınırla. Beklemeyi ve mesajların duygusal tonunu dengele. Ayrı bir grupta anlama, risk tahmini ve başlangıç güvenini ölç. Uyarı ile yanlış yanıtı kesin olarak bilme arasındaki farkı öğret.')
head('Önceden kayda geçirilecek karşılaştırma')
proof('A(θ,t), soru açıklanacak kol ile gizli kalacak kol arasındaki ortalama ödeme isteği farkı olsun. Her eşleşme düzeyinde θ = 0 değerini çıkaralım. Sonra, uyarının bağımsız olduğu t = 0 düzeyindeki aynı farkı düşelim.')
math('T(θ,t) = A(θ,t) − A(0,t) − A(θ,0) + A(0,0)')
proof('Ortak bir pozitif β katsayısıyla karesel kazanca doğrusal değer veriliyor ve kalan etkiler bu karşılaştırmada birbirini götürüyorsa T = β × (9/4100) θ²t² beklenir. β’yı tam eşleşmede belirleyip t = 0,50 kolunu sınama için saklarız. Hangi sorunun daha yararlı olduğu ters çevrilince aynı değer beklenir.')
proof('Öngörü yalnızca tercih verisine ilişkindir. Örneğin bir program aynı ΔG değerini hesaplayıp aynı bedeli bildirirse, bu karşılaştırmanın sonucunu da yeniden üretir. Öte yandan yalnız ilk riskleri veya uyarı sayısını kullanan bir kural, diğer etkiler dengeliyken T = 0 verir.')
note('Davranışsal öngörünün sınırı','Ödeme modeli ancak bu ek varsayımlarla dörtte bir oranını verir. Fiyat tavanını, anlamlı en küçük etkiyi, çoklu karşılaştırmaları ve hassasiyet hedefini veri toplamadan belirlemek gerekir. Bir farkı saptayamamak eşdeğerlik kanıtı sağlamaz.')
done()
start(11,'10    /    FİZİKSEL SINIRLAR','Kozmolojik kayıt ne zaman kanıt sayılır?')
lead('İki gözlemcinin aynı izi okuması, geçmişi iki bağımsız yoldan doğruladıkları anlamına gelir mi? İkisi de aynı bozuk kaynaktan gelen bilgiyi okuyor olabilir.')
proof('Çevrenin farklı bölümlerinde aynı fiziksel özelliğin kaydedilmesi kuantum Darwinizminin konularındandır [14, 17, 60, 61, 69]. Fotonik benzetici ve elmas deneyleri belirli düzeneklerde bilgi yayılımını inceler [59, 62]. Buradaki iki klasik hücre o deneyleri temsil etmez.')
proof('Bağımsızlık koşuluna ilişkin bir düzeltme önemlidir. Le ve Olaya-Castro’nun çalışmasına [56] yöneltilen itiraz [57], ikişerli denetimin çok parçalı yapıyı belirlemeye yetmeyebileceğini gösterir. Yazarlar yazdıkları koşulun gerekli ama yetersiz olduğunu kabul edip nitel tanım ve kanıtlarını savunur [58]. Bizim ikili tablolarımız bu tartışmanın klasik düzeydeki bir benzeridir.')
head('Ortak hata neyi değiştirir?')
proof('Her hücrenin bozulma olasılığı %10 kalsın. İkisinin birlikte bozulma olasılığı b olsun. İlk modelde kopyaların uyuşmama olasılığı d = 2(0,10 − b) olur. Aygıttaki ortak hata ile çevredeki ayrı hatayı ele alan bir ön baskı da bu ayrımın fiziksel önemine işaret eder [68].')
table([138,99,125,W0-362],[['Birlikte bozulma','Uyarı','B’de G(F | S)','C’de G(F | S)'],['%1, bağımsız','%18','0,017561','0,008780'],['%5','%10','0,008889','0,004444'],['%10, tam ortak','%0','0','0']],9.35,4.8)
proof('Son satırda uyarı sabittir. Hata riski sürer, gösterge hiçbir şey öğretmez. Bu uç durumda doğrudan tanım kullanılır. Sayfa 7’deki kesrin paydası sıfırdır.')
head('Döngüler arasında bir sınama için')
proof('Kozmolojik eşevresizlik [15, 63, 64], bir döngüden sonrakine taşınan dalgalanmalar [65] ve fiziksel bellek [66, 67] farklı sorulara karşılık gelir. Gözlem seçilimini de açıklayan bir model [49] hangi niceliğin S, F ve özellikle W yerine geçeceğini belirtmelidir. Geçmişin hatasını bağımsızca etiketleyemiyorsak iki gözlenebilir değişkenle yetiniriz. D ve E tam bu durumda eşdeğerdir.')
small('Bir sonraki fiziksel adım, ortak sistematik hataları önceden sınırlandırılmış bağımsız bir doğrulama kanalını tanımlamak olacaktır. Bu makalede önceki bir döngüden geldiği gösterilmiş bir iz yoktur.')
done()
start(12,'11    /    DESTEKLEYİCİ ÖNERMELER     •     Ö1','Kısmi belleğin kaynağını nerede aramalıyız?')
lead('Bir arşiv eski bir ayrımı koruyor. Ayrım arşivde mi kaldı, çevreden mi geldi, yoksa iki kayıt baştan aynı bilgiye göre mi düzenlendi?')
note('Ö1   •   Sabit bir kural, belirli bir kaydın saklanmasını gerektirmez.','Aynı geçiş her seferinde bağımsız bir değer çekebilir. Tersine, bazı bileşenleri her adımda koruyan bir sistemde çevre önceki seçimini bütünüyle unutabilir.')
head('Bir kübitte iki ayrı bellek sorusu')
proof('Makale 83’teki örneği [77, §2] yeniden ele alalım. Çevre X ve Y Pauli işlemlerini sırasıyla (1 + p)/2 ve (1 − p)/2 olasılıkla uygulasın. Burada X ve Y, önceki sayfalardaki soru adlarından bağımsız olarak iki ayrı Pauli işlemini gösterir. Bloch vektörünün ilk adımdaki ortalama dönüşümü şöyledir.')
math('(x, y, z)  →  (px, −py, −z)                  0 ≤ p ≤ 1')
proof('İki işlem de z’yi ters çevirdiği için z iki adımda geri gelir. Çevre ikinci adımda h olasılıkla önceki seçimi yeniden kullansın, kalan durumda bağımsız çeksin. x için işaretlerin çarpımı yeniden kullanımda 1, bağımsız seçimde ortalama p² olur. +X durumunu hazırlayıp yalnız sonda X ölçersek')
math('P(+X | iki adım) = [1 + p² + h(1 − p²)] / 2.')
table([105,107,103,W0-315],[['p = 1/2','h','P(+X)','Ne korundu?'],['Yeni çekiliş','0','5/8','z geri gelir, x kısmen kalır.'],['Kısmi kullanım','1/2','13/16','İlk seçimin ikinciye etkisi artar.'],['Tam kullanım','1','1','İki eş işlem birbirini götürür.']],9.1,4)
proof('İlk adımı bilmek h’yi belirlemez. p biliniyor ve 1’den küçükse ikinci ölçüm bu modelde h’yi belirler. p = 1 durumunda tüm h değerleri aynı sonucu verir. Üstelik işlem çiftini önceden aynı ortak dağılımdan çeken bir kaynak da son ölçümleri aynen üretir.')
small('Süreç belleğini müdahalelerle tanımlama ve belleğin kuantum niteliğini ayrıca sınama gereği için [78, 80]. Burada klasik seçimler yeterlidir. Kübit üzerinde işlem yapılması, çevrenin bir kübit sakladığını göstermez.')
done()
start(13,'12    /    DESTEKLEYİCİ ÖNERMELER     •     Ö2','Aynı izi veren iki ayrı geçmiş')
lead('İki saatin hep aynı miktarda geri kalması, birinin ötekini ayarladığını gösterir mi? İkisi de aynı hatalı saate göre ayarlanmış olabilir.')
head('Aynı gözlemleri üreten iki düzenek')
proof('Sayfa 9’daki arşive dönelim. Her yeni çift için C adil bir işaret, N bağımsız bir işaret ve E[N] = ρ olsun. Böylece P(N = +1) = (1 + ρ)/2. Hangi sorunun uyarıya daha duyarlı olduğunu belirleyen gizli yönlere H₁ ve H₂ diyelim. İlk yön H₁ = C’dir. 0 ≤ ρ ≤ 1 ve t = 1 alıyoruz.')
table([113,100,W0-213],[['Düzenek','İkinci yön','Fiziksel varsayım'],['Aktarım','H₂ = N H₁','İlk aşamanın işareti ikinciye gider. Bu kopyaya erişilebilir.'],['Ortak neden','H₂ = N C','Kaynak ikinci işareti ayrı bir kola yollar. İlk aşamadan çıkan kopya bu kola girmez.']],9.3,5)
proof('H₁ ve C’nin değerleri eşit olsa da bağlandıkları yollar farklıdır [79]. Her çift bağımsız üretilir. Çift içinde her kayıt yalnız kendi yönüne bağlıdır ve iki yön verildiğinde kayıtlar bağımsızdır. Bir kayıt a = (s,f,w), onun işareti Z(a) = s(2f − 1)(2w − 1) ve k = 0,018 olsun. P₀ sayfa 6’daki E arşivinin dağılımıdır.')
math('P(a | H = h) = P₀(a) + hk Z(a)/2           h ∈ {−1, +1}')
note('Ö2   •   Müdahale yoksa iki açıklama tam olarak eşdeğerdir.','Her iki modelde E[H₁] = E[H₂] = 0 ve E[H₁H₂] = ρ. Koşullu olasılıkları çarpıp ortalama alınca yalnız sabit terim ile iki işaretin çarpımı kalır.')
math('P(a,b) = P₀(a)P₀(b) + (ρk²/4) Z(a)Z(b)')
proof('ρ = 1 iken bağımsız çiftlere karşı başarı %50,1296’dır. Oysa aktarım ile ortak neden arasında, eşit başlangıç ağırlıklarında, başarı %50’dir. Aynı çift deneyinin bağımsız tekrarları eşitliği bozmaz. Hatta her sonlu işaret dizisi baştan aynı ortak yasaya göre çekilebiliyorsa daha uzun bir gözlem dizisi de tek başına çözüm sağlamaz.')
small('Bu karşı örnek, bütün kaynak modellerinin ayırt edilemez olduğu iddiasını içermez. Etkinin geçtiği yol hakkında bilgi taşıyan yeni bir işlem gerekir.')
done()
start(14,'13    /    DESTEKLEYİCİ ÖNERMELER     •     Ö3','İkinci kayda giden yolu çevirmek')
lead('İlk kayıt kapandıktan sonra bir yazı tura atalım. Bir sonuçta giden kopyayı koruyalım, ötekinde ters çevirelim. İkinci kayıt bu değişikliği izliyor mu?')
proof('R = +1 koruma, R = −1 çevirme olsun. R adildir. C, N, yol seçimi ve R birbirinden bağımsızdır. Deneyci R’yi her çift için kaydeder. Alıcıya açıklanması ayrı bir karardır. Yalnız çıkan kopyaya etki eder. Ortak nedenin kolu, ölçüm ve soru etiketleri etkilenmez. Aktarımda H₂ = N R H₁, ortak nedende H₂ = N C olur. R’yi bir aygıtta hangi fiziksel işlemin gerçekleştireceği ayrıca tanımlanmalıdır.')
math('B = E[Z₁Z₂]           M = E[R Z₁Z₂]           D₀ = 16k² = 0,005184')
proof('B burada iki kaydın işaret çarpımının ortalamasıdır. Yön verildiğinde E[Z | H] = 4kH olduğundan R = r kolunda E[Z₁Z₂ | r] = D₀ E[H₁H₂ | r]. B iki kolun ortalaması, M ise koruma ile çevirme kolları arasındaki farkın yarısıdır.')
table([157,95,95,81,W0-428],[['Kaynak','Koruma','Çevirme','B','M'],['Aktarım','D₀ρ','−D₀ρ','0','D₀ρ'],['Ortak neden','D₀ρ','D₀ρ','D₀ρ','0'],['Bağımsız yönler','0','0','0','0']],9.3,4.3)
note('Ö3   •   Duyarlılık, izin hangi yoldan geldiğini sınar.','Her çiftte α olasılıkla aktarım, aksi durumda ortak neden kullanılsın. Aynı ρ altında B = D₀ρ(1 − α) ve M = D₀ρα. Toplam pozitifse ρ = (B + M)/D₀ ve α = M/(B + M) elde edilir.')
proof('ρ = 0 ise α bulunamaz. İki yolun ρ değerleri farklıysa oran yalnızca toplam izdeki ağırlığı verir. Ayrıca ideal modeller B ≥ 0, M ≥ 0 ve B + M ≤ D₀ gerektirir. Ölçüm belirsizliğini aşan bir ihlal, modelin varsayımlarından en az birine aykırıdır.')
small('ρ = 1 için iki saf modeli tek çiftte ayırma başarısı korumada %50, çevirmede %50,2592 ve R’nin kayıtlı olduğu dengeli düzende %50,1296’dır. Son değer sayfa 9’daki sayıyla aynı olsa da karşılaştırılan modeller farklıdır. Buradaki işlem bir işaret çevirmedir. [78]’deki ölçüp yeniden hazırlama işlemiyle özdeş değildir.')
done()
start(15,'14    /    NEDENSEL DENETİM','Bir ölçüm hatası aktarımı taklit edebilir mi?')
lead('Evet. Ortak nedenden gelen iki kayıtta bile, ikinci soru etiketini yanlış okuyan bir aygıt aktarımın 128 olasılığını da üretebilir.')
head('Karşı örnek')
proof('İki işaret ortak kaynaktan gelsin. R = −1 kolunda cihaz X ile Y etiketlerini değiştirsin. Böylece gözlemci S₂ yerine R S₂’yi görür. P₀ her iki soruda aynı olduğu için bu değişiklik P₀’ı korur. Z₂ ise R ile çarpılır. Sayfa 13’teki ortak olasılığın ikinci terimi de R ile çarpılmış olur.')
math('P(a,b | r, ortak neden ve etiket hatası) = P(a,b | r, aktarım)')
proof('Bu eşitlik her a, b ve r için geçerlidir. Örneklem büyütmek çözüm sağlamaz. Bir aygıtın içinde işlemin yalnızca çıkış yoluna uygulandığını ayrıca sınamak gerekir.')
head('Hangi kontroller işe yarar?')
table([132,W0-132],[['Denetim','Önceden belirlenmiş kontrol'],['Etiket değişimi','S₂’yi aygıttan ayrı, değiştirilemez bir çizelgeye kaydet. Bilinen X ve Y girdileriyle iki R kolunun okumasını karşılaştır.'],['Yan yol','Aktarım kopyasını fiziksel olarak ayır. Aynı R komutunu uygula. İlişki sürüyorsa komut başka bir kanala ulaşıyor olabilir.'],['Hata etiketi','W₁ ve W₂’yi R’yi bilmeyen bağımsız bir ölçümle doğrula. R kolları arasında seçici kayıt kaybını ayrıca denetle.']],9.15,4.3)
proof('Gerçek ortak neden yasası idealden en çok ε toplam değişim uzaklığındaysa |M| ≤ 2ε olur. Çünkü RZ₁Z₂ yalnız ±1 alır. Bu sınır, örneklem hatasına eklenir. ε bağımsız bir kalibrasyondan gelmelidir.')
note('Kalibrasyon neden örneklemden önce gelir?','İki mekanizma aynı olasılıkları veriyorsa örneklem büyüdükçe yanlış etiketle üretilen dağılımı daha hassas ölçeriz. Önce müdahalenin nereye ulaştığını, sonra hangi çiftlerin değerlendirmeye girdiğini belirlemek gerekir.',1)
small('İzleyen üç bölüm, tam kayıt varsayımında örneklem hesabını, eksik kayıtlarla korunabilen bilgiyi ve seçici kaybın oluşturabileceği eşdeğerliği ayrı ayrı inceliyor.')
done()
start(16,'15    /    TEKNİK DENEYİN DUYARLILIĞI','Etki yarıya inerse kaç çift gerekir?')
lead('Tam aktarım için bulduğumuz örneklem büyüklüğüyle daha zayıf bir etkiyi saptayacağımızı bu hesap güvenceye almaz. Etki yarıya inince yeterli çift sayısı yaklaşık dört katına çıkar.')
head('Hangi deneyi sayıyoruz?')
proof('Deneyci her çift için bağımsız, adil bir R işareti çeker ve sonucu ne olursa olsun çifti kaydeder. Çiftler aynı yasadan bağımsız üretilir. Her çift tek bir X = RZ₁Z₂ değeri verir. Buradaki X, soru adından bağımsız olarak ±1 değerli bir ölçümdür. Örneklem ortalaması M’yi tahmin eder.')
proof('Sıfır varsayımında M = 0 olsun. Önceden belirlenen en küçük hedef etki δ = D₀|ρα| &gt; 0 olsun. Modelde ρ ≥ 0 olduğu için yalnız pozitif sapmayı sınarız. İşaretin de bilinmediği bir genişletmede ortalamanın mutlak değerini kullanırız. Sırasıyla m = 1 ve m = 2 yazalım.')
math('a = √ln(20m)          b = √ln(5)          eşik = δa/(a + b)')
proof('Hoeffding eşitsizliği [82], ortalamadan u kadar tek yönlü sapmayı exp(−nu²/2) ile sınırlar. Eşiğe h dersek yanlış alarm olasılığı en çok m exp(−nh²/2), hedef etkiyi kaçırma olasılığı en çok exp[−n(δ − h)²/2] olur. Sırasıyla %5 ve %20 sınırları için yeterli koşul')
math('n ≥ 2(a + b)² / δ²')
table([101,119,145,W0-365],[['|ρα|','Hedef etki δ','Tek yönlü çift sayısı','Çift yönlü çift sayısı'],['1','0,005184','669.553','756.983'],['1/2','0,002592','2.678.210','3.027.930'],['1/4','0,001296','10.712.840','12.111.720'],['1/10','0,0005184','66.955.245','75.698.245']],9.35,4.3)
note('Sayıların kapsamı','Bunlar yeterli sayılardır. Daha keskin bir olasılık hesabı daha küçük bir tasarıma izin verebilir. Bu tablo, insan katılımcı sayısını veya kayıplı bir örneklemde kol ortalamaları farkının belirsizliğini vermez.',1)
small('Hesapta tek yönlü eşik, tam etkide yaklaşık 0,00299140’tır. Yuvarlanmamış eşiklerle sınanan sekiz koşul orneklem.csv dosyasındadır.')
done()
start(17,'16    /    KAYIP KAYITLAR','Kayıp oranlarını bilmek yeter mi?')
lead('Kayıp yalnızca işaret koluna bağlıysa iki kolu ayrı ayrı değerlendirmek işe yarar. Hangi sonuçların kaybolduğu da önemliyse her iki kolun kayıp oranını bilmek bile yetersiz kalabilir.')
head('Kolların ağırlığı değişirse')
proof('Y = Z₁Z₂ olsun. Kayıpsız deneyde μ₊ ve μ₋, Y’nin koruma ve çevirme kolundaki ortalamalarıdır. Adil atamada M = (μ₊ − μ₋)/2 ve B = (μ₊ + μ₋)/2 olur. Her kolun içinde kayıt tutma kararı Y’den bağımsız kalsın. Koruma kolunun tutulanlar içindeki payına p diyelim.')
math('E[RY | tutuldu] = pμ₊ − (1 − p)μ₋ = M + (2p − 1)B')
proof('Saf ortak nedende ρ = 1 alalım. Koruma kolunda çiftlerin 11/12’sini, çevirme kolunda 9/12’sini sonuçlara bakmadan tutalım. Kalan çiftlerin uzun dönemde %55’i koruma kolundadır. Ham ortalamanın beklenen değeri, gerçek M sıfırken 0,0005184 olur. Her iki kolda gözlem varsa kol ortalamalarının farkını ikiye bölmek bu ağırlık hatasını giderir.')
head('Kayıp sonuca da bağlıysa')
proof('Bir kolda kayıp payı ℓ, tutulanların Y ortalaması y olsun. Kayıpların bilinmeyen ortalaması −1 ile +1 arasındadır. Bu yüzden tam ortalama (1 − ℓ)y − ℓ ile (1 − ℓ)y + ℓ arasındadır. İki kola uygulayıp çıkaralım.')
math('C = [(1 − ℓ₊)y₊ − (1 − ℓ₋)y₋]/2          L = (ℓ₊ + ℓ₋)/2')
math('C − L ≤ M ≤ C + L')
proof('Buradaki C aralığın merkezi, L yarı genişliğidir. Bu sınırlar, bilinen kayıp payları ve tutulanların dağılımları için geçerlidir. Sonlu örneklemden çıkarım yaparken bu büyüklüklerin tahmin hatası ayrıca hesaba katılır.')
note('Nasıl denetlenir?','Her çiftin kimliğini ve R atamasını sonuçtan önce kaydet. İki kolda kaybı ve nedenlerini ayrı raporla. Olanak varsa kayıp çiftlerden rastgele seçilen bir bölümünü, R’yi görmeyen bağımsız bir yöntemle geri kazan. Aralık sıfırı içeriyorsa yalnız bu sınırlara dayanarak aktarım sonucuna varılamaz.')
done()
start(18,'17    /    TAM SAYIMLA KARŞI ÖRNEK','İki kolda eşit kayıp, görünürde aktarım')
lead('Kayıt çiftlerinin her iki kolda ortalama 1/32’sini seçerek dışarıda bırakalım. Hiç aktarım olmadan, çiftlerin yarısında aktarım bulunan bir modelin bütün gözlem olasılıklarını elde edebiliriz.')
head('İki dağılımın kuruluşu')
proof('R = r verildiğinde bir (a,b) kayıt çifti için P = P₀(a)P₀(b) ve u = k²Z(a)Z(b)/8 yazalım. Q saf ortak neden (ρ = 1/2, α = 0), T ise hedef karışım (ρ = 1, α = 1/2) olsun. Sayfa 13–14’teki bağıntılarla')
math('Qᵣ = P + u               Tᵣ = P + (1 + r)u')
proof('Kayıtlar üretildikten sonra her çifti R ve iki kaydın içeriğine göre aşağıdaki olasılıkla tutalım. P₀’ın en küçük değeri 0,036 olduğundan |u|/P ≤ 1/32. Dolayısıyla Tᵣ/Qᵣ = 1 + ru/(P + u) ≤ 32/31 ve tutma olasılığı sıfırla bir arasındadır.')
math('wᵣ(a,b) = (31/32) Tᵣ / Qᵣ          Qᵣ wᵣ = (31/32) Tᵣ')
proof('Her kolda 64 hücre üzerinden toplam 31/32’dir. Her hücrenin tutulan olasılık kütlesini bu sayıya böldüğümüzde Tᵣ elde edilir. İki kol aynı ağırlıkta kaldığı için R dahil 128 hücre de eşleşir. Kontrol olarak her çifti içeriğinden bağımsız biçimde 31/32 olasılıkla tutarsak Q değişmez.')
table([220,102,89,W0-411],[['Gözlenen dağılım','Kolda kayıp','B','M'],['Ortak neden, tam kayıt','0','0,002592','0'],['İçerikten bağımsız kayıp','1/32','0,002592','0'],['Seçici kayıp','1/32','0,002592','0,002592'],['Hedef karışım, tam kayıt','0','0,002592','0,002592']],9.2,3.1)
note('Bu örnekte neyi ayıramıyoruz?','Kalan kayıtlardan hesaplanan ΔV de hedefle aynı, V₀/4’tür (s. 19–20). Tam verideki M için sınırlar −0,028739 ve 0,033761 olur. Sıfır bu aralıktadır. İki dağılımı ayırmak için kayıp sürecine ilişkin ek bilgi gerekir.',1)
proof('Hedef karışımda da her çifti içeriğinden bağımsız olarak 1/32 olasılıkla silersek iki senaryoda hem R’ye göre kayıp göstergesi hem de kalan hücrelerin ortak dağılımı aynıdır. Bu sonuç, kayıplarda çiftin tamamının erişilemez olduğunu varsayar.')
small('1/32 bu iki modele ve bu seçme yöntemine özgüdür. Evrensel bir eşik veya ölçülmüş kayıp oranı değildir. kayip_128.csv her hücrenin tutma olasılığını ve koşullu kütlesini verir.')
done()
start(19,'18    /    DESTEKLEYİCİ ÖNERMELER     •     Ö4','Geçmişi doğrulamak bugün ne kazandırır?')
lead('İkinci yanıt çoktan verilmiş olsun. Birinci yanıtın gerçekten hatalı olup olmadığını öğrenmek, ikinci yanıt hakkındaki kanaatimizi ne zaman düzeltir?')
proof('Kayıpsız modele dönelim. Alıcı S₂ ve F₂’yi görür, ikinci hata W₂’nin olasılığını tahmin eder. İlk kayıt a = (S₁,F₁,W₁) sunulunca karesel kayıptaki düşüşü arıyoruz. İlk kaydın herhangi bir ikilisi yön hakkında bilgi vermez. Tam kayıtta Bayes kuralı şunu verir.')
math('m(a) = E[H₁ | a] = k Z(a) / [2P₀(a)]        J = E[m(a)²] = 213/22496')
proof('Yönü bilmeyen gözlemci için p(1) = d, p(0) = 1 − d uyarı olasılıkları, q(1) = 2/5 ve q(0) = 57/205 uyarıya bağlı hata riskleridir. m’nin karesini sekiz hücrede toplayınca J = k² ∑ 1/[p(f) q(f)(1 − q(f))] (f = 0, 1) bulunur. J ilk kaydın saklı yön hakkında ne kadar bilgi taşıdığını bu karesel ölçüde gösterir.')
head('İlk kaydın ikinci risk üzerindeki etkisi')
proof('γ = E[H₁H₂ | R] olsun. Çift içindeki koşullu bağımsızlıktan E[H₂ | a,R] = γm(a) çıkar. W₂ üzerinden toplayınca işaret terimi yok olur. Böylece (S₂,F₂) = (s,f) olasılığı, H₂, a ve R verilse bile p(f)/2’dir. Bu ikili yön tahminini değiştirmez.')
math('P(W₂ = 1 | a,s,f,R) − q(f) = γ m(a) k s(2f − 1) / p(f)')
proof('Karesel kayıptaki düşüş, bu risk değişiminin ortalama karesidir. s’nin karesi 1’dir ve f üzerinden toplam 1/d + 1/(1 − d) verir. Sonuç, herhangi bir tek kayıtta gerçekleşmesi gereken bir fayda miktarı belirtmez.')
math('V(γ) = V₀ γ²         V₀ = J k²/[d(1 − d)] = 1917/92233600 ≈ 0,0000207842')
note('Ö4   •   Eski bir kaydın değeri hangi bilgiyle açığa çıkar?','ρ = α = 1 iken R biliniyorsa çevirme ilişkinin yönünü değiştirir, bilgi değerini korur. R gizlenirse iki yön birbirini götürür. Ortak nedende R’yi gizlemek değeri değiştirmez. R tek başına ikinci hatayı haber vermez.')
proof('<b>Örnek.</b> İki kayıtta da X sorulsun ve uyarı gelsin. İlk yanıtta hata doğrulanırsa m = 1/4 olur. ρ = 1 ve saf aktarımda ikinci hata riski, işaret korununca %42,5, çevrilince %37,5, R gizliyse %40’tır. Ortak nedende üç durumda da %42,5 çıkar.')
small('V₀, sayfa 7’deki ΔG(1,1) değerinin yaklaşık %0,947’sidir. Bu oran ölçülmüş bir ödeme isteği değildir.')
done()
start(20,'19    /    DESTEKLEYİCİ ÖNERMELER     •     Ö5','İzin gücü ile denetimin değeri')
lead('Bir aktarım yolu belirlediğimizi düşünelim. Bu yolun taşıdığı iz, eski kayda ulaşmanın değerini de öngörebilir mi?')
proof('R açıklanıyorsa γ, iki kolda sırasıyla ρ ve ρ(1 − 2α) olur. Karesel değer iki kol üzerinden ortalanır. R gizliyse önce ortak olasılıklar ortalanır ve γ = ρ(1 − α) kalır. İlkinde karelerin ortalaması, ikincisinde ortalamanın karesi vardır.')
math('V(açık) = V₀ ρ² [(1 − α)² + α²]         V(gizli) = V₀ ρ²(1 − α)²')
panel(L,y,W0,63,green);label(L+12,y+17,'Ö5   •   Çevirme bilgisinin eski kayda kattığı değer','NB',10.3,teal)
label(W/2,y+43,'ΔV = V(açık) − V(gizli) = V₀ (ρα)² = V₀ [M / (16k²)]²','M',12.2,ink,'c');y+=75
proof('Örneğin ρ = 1 iken aktarım payı sıfırdan bire yükselsin. Müdahale öncesi iki kayıt arasındaki iz sabittir. R’yi bilmenin eski kayda kattığı değer ise sıfırdan V₀’a çıkar.')
def memory_plot():
 global y
 x0=L+47; x1=R-13; bot=y+149; ht=121
 cx=lambda f:x0+(x1-x0)*f
 cy=lambda f:bot-ht*f
 label(x0,y+9,'Ek değer / V₀','NB',9.2,ink)
 label(x1,y+9,'Aynı ρ = 1 ile değişen aktarım payı','N',9,mute,'r')
 for j in range(5):
  u=j/4;v=u*u
  rule(x0,cy(u),x1,cy(u))
  label(x0-7,cy(u)+3,('%.2f'%u).replace('.',','),'N',8.3,mute,'r')
  label(cx(u),bot+14,('%.2f'%u).replace('.',','),'N',8.3,mute,'c')
 for j in range(120):
  u=j/120;v=(j+1)/120
  rule(cx(u),cy(u*u),cx(v),cy(v*v),teal,1.9)
 for j in range(5):
  u=j/4;v=u*u
  c.setFillColor(HexColor(teal));c.circle(cx(u),H-cy(v),2.7,fill=1,stroke=0)
 c.setDash(3,2);rule(cx(.5),bot,cx(.5),cy(.25),rust,1);c.setDash()
 label(cx(.5)-6,cy(.25)-10,'yarım aktarım, dörtte bir değer','NB',8.8,rust,'r')
 label((x0+x1)/2,bot+31,'Aktarım payı (α)','NB',8.8,mute,'c')
 y=bot+42
memory_plot()
small('<b>Şekil 2.</b> Eğri modelden çizildi. Noktalar tam sayımla karşılaştırılan beş koşuldur. α = 1/2 iken V(gizli) = V₀/4 ve V(açık) = V₀/2. Fark 0,000005196 dolayındadır. Yatay eksendeki pay, iradenin varlığına atanan bir olasılık değildir.')
proof('M ayrı bir aygıt grubunda ölçülüp ikinci gruptaki ΔV için kullanılabilir. Örneklem ortalamasının karesinde yukarı yönlü sapma oluşur. İki bağımsız gruptaki M tahminlerinin çarpımı aynı ortalamayı hedefliyorsa M² için yansızdır.')
note('Özdeşliğin sınırı','Etiket değişimi ve seçici kayıp örnekleri hem M’yi hem ΔV’yi üretir. Aynı kayıtlardan ikisini de hesaplamak, nedensel yol için ikinci bir bağımsız kanıt sağlamaz.',1)
done()
start(21,'20    /    DESTEKLEYİCİ ÖNERMELER     •     Ö6','Neden bu amaç için bir bedel ödensin?')
lead('Bir gözlemci kendi kararını artık değiştiremiyorsa eski kaydı niçin istesin? Belki yanılmış olabileceği yeri öğrenmeyi değerli buluyordur. Belki de sadece merak ediyordur.')
head('Görüş')
proof('Yanlışın nerede olabileceğini öğrenmek, bir inancı gerekçesiyle birlikte gözden geçirme imkânı verir. Bu gerekçe, her eski kaydı korumayı gerektirmez. Beklenti daha dardır. İlk kaydın ikinci yargının güvenilirliğine ışık tuttuğu koşulda, benzer görünen fakat bu bağı taşımayan bir kayda göre daha çok değer görmesini bekleriz.')
head('Bilgi değerini davranıştan ayıran teklif')
proof('<b>1.</b> Önce aygıtı doğrula. Katılımcıya tek, bağlayıcı bir satın alma olanağı ver. İkinci yanıt ve temel ödül değişmesin. α, ρ ve R’nin açıklanma politikası bilinsin. R’nin değeri ve iki kaydın içeriği teklif sırasında gizli kalsın.')
proof('<b>2.</b> Bir gruba doğrulanmış ilk kaydı, kontrol grubuna aynı ilk soru ile uyarıyı ve yalnız F₁’e göre bağımsız çekilmiş bir hata etiketini sun. Etiketin nasıl üretildiğini açıkla. Bu yapay kayıt gerçek kaydın tekil dağılımına sahiptir. İkinci hatayla ek bir bağı yoktur.')
proof('<b>3.</b> Tekliften sonra S₂ ile F₂’yi herkese, R’yi açıklama kolunda satın almadan bağımsız olarak göster. Ücret ve zamanlamayı sayfa 10’daki gibi eşleştir. Başka ödül veya geri bildirim verme. Ayrı bir örneklemde kişinin olasılıkları anladığını ve riski doğru güncellediğini sına.')
proof('Her R politikası için gerçek kayda verilen ortalama tekliften kontrol teklifini çıkaralım. Açık politika ile gizli politika arasındaki bu farkların farkına T₂ diyelim. Alakasız etkiler birbirini götürüyor ve sayfa 10’da belirlenen β aynı kalıyorsa')
math('T₂ = β ΔV           T₂ / T(1,1) = J (ρα)²        [T(1,1) > 0]')
note('Ö6   •   Davranışa ilişkin koşullu öngörü','Tam aktarımda bile beklenen oran yaklaşık %0,947. Küçük bir farkta önce ölçüm çözünürlüğünü denemek gerekir. β koşullara göre serbestçe değiştirilirse oran sınaması kalmaz. Belirgin bir sapma, ortak katsayı ve karesel değer varsayımlarını birlikte sorgulatır.')
small('ΔV alıcının kazancıdır. R’yi otomatik olarak açıklayan bir protokol de aynı kazancı sağlar. Alıcının verdiği fiyat tek başına bilgiyi sağlayanın amacını belirlemez.')
done()
start(22,'21    /    TH-000     •     AÇIKLAMA ÖNCELİĞİ','Bellek kuralı da saklayabilir mi?')
lead('Sonsuz bir geçmiş düşünelim. Her döngü bir sonrakine bir durumu ve uygulayacağı yöntemin tarifini bırakıyor olsun. Bu, kuralın kaynağını açıklamaya yeter mi?')
head('Komut ile komutu uygulayan düzenek')
proof('Bir aygıtın belleğinde “işareti çevir” komutu yazılı olabilir. Başka bir aygıt aynı diziyi “işareti koru” diye okuyabilir. Dizinin fiziksel etkisini hem taşıyıcının durumu hem de onu yorumlayan düzenek belirler. Önceki kaydın bir sonraki işlemi seçtiğini göstermek mümkündür.')
math('xₙ₊₁ = F(cₙ, xₙ)                 cₙ₊₁ = U(cₙ, xₙ)               n ∈ ℤ')
proof('Burada x fiziksel durumun izlenen parçası, c ise taşınan komuttur. F komutu uygular, U günceller. Örneğin x ve c birer işaret, F(c,x) = cx ve U(c,x) = c olsun. Aynı F ve U ile c = +1 her adımda koruma, c = −1 ise çevirme verir. İki geçmiş de başlangıçsız kurulabilir.')
proof('Komutu değiştirerek çıktıyı değiştirebilmemiz c’nin etkisini gösterir. Bu örnek, etkili bir kuralın önceki bir kayıttan gelebileceğini kabul eder. F ve U’nun niçin bu şekilde işlediği ise örnekte verilidir. Onların da bir kaydı varsa aynı soru o kaydı işleyen bağıntıya yönelir.')
note('TH-000’ın burada kullandığımız koşulu','Bir geçişi hesaplarken geçerli saydığımız kural, o hesap sayesinde kendi geçerliliğine bağımsız bir gerekçe kazanmaz. Bu koşul, zaman bakımından daha eski bir olay bulunmasını gerektirmez [76, §§11–12].')
head('Karşı görüş')
proof('Humecu görüşte yasalar, geçmişi de içeren bütün olayları basit ve güçlü biçimde özetleyen en iyi sistemin genellemeleridir [84]. O zaman olayların üstünde ayrıca yürürlüğe girecek bir kural aranmaz. Bu yaklaşım, açıklama talebinin yönünü değiştirir. Kayıt deneyi tek başına yasaların olayları yönettiği veya olayları özetlediği görüşlerinden birini seçmez.')
head('Sonsuz veri hangi durumda yetmez?')
proof('Bütün geçmişte c = x = +1 olsun. Dört olası (c,x) girdisine ±1 atayan 16 kural vardır. Geçmiş, tek bir girdinin çıktısını belirler. Diğer üçü için ikişer sonuç mümkündür. Böylece 2 × 2 × 2 = 8 kural kalır. Bunlardan F(c,x) = cx ve G(c,x) = x kurallarını ele alalım. c’yi −1 yapıp x’i +1 bırakırsak F için −1, G için +1 buluruz. Bu müdahale ikisini ayırır. Sekiz kural arasından tek birini belirlemez. Bir kuralın neden geçerli olduğunu da tek başına açıklamaz.')
done()
start(23,'22    /    TH-000     •     KOŞULLU ÇIKARIM','Bir iz, köken hakkında ne söyleyebilir?')
lead('Bir izin nasıl taşındığını bilmek, hangi koşullarda iki köken görüşünden birini destekler? Makale 83’teki ayrımı [77, §6] burada ölçülebilir bir örneğe uyguluyoruz.')
proof('İki üst görüş U ve V aynı iki alt mekanizmayı kabul etsin. Bir E olayı için mekanizma verildiğinde üst görüşün ek etkisi bulunmasın. Aktarım ağırlıkları u ve v ise toplam olasılıktan')
math('P(E | U) − P(E | V) = (u − v) [P(E | aktarım) − P(E | ortak neden)].')
proof('Örneğin E, RZ₁Z₂ = +1 olayı olsun. Alt modellerin farkı D₀ρ/2’dir. Dolayısıyla üst düzeydeki fark (u − v)D₀ρ/2 olur. Yalnız koruma kolunu gözlersek sağdaki köşeli ayraç sıfırdır. Müdahale olsa bile iki görüş aynı mekanizma ağırlıklarını veriyorsa yine sıfır çıkar.')
note('İki ayrı gerekçe gerekir','Önce fiziksel mekanizmalar gözlemde ayrılmalıdır. Sonra, üst görüşlerin o mekanizmaları neden farklı ölçüde beklediği, veriye bakılmadan savunulmalıdır. Bu ikinci gerekçeyi kısmi bellek hesabı sağlamaz. Burada u ve v için sayı seçilmedi.')
head('Kural önceliğinden iradeye giden öncüller')
table([116,195,W0-311],[['Ek öncül [76]','Neyi üstlenir?','Karşı görüş'],['Olumsallık','Somut fiziksel düzen başka türlü olabilirdi.','Daha derin bir zorunluluk vardır.'],['Yeter sebep','Açıklama talebi düzenin bütününe uzanır [81].','Bütün, açıklamasız bir temel olgu olabilir.'],['Bağımsızlık','İç ilişkilerin toplamı tek başına bütünü temellendirmez.','Parçaların açıklanması yeterlidir.'],['Sonlanma','Salt olumsal bir gerekçeler zinciri nihai açıklama vermez [83].','Sonsuz temellenme mümkün olabilir.'],['İrade','Özgür bir tercih, bu düzenin neden gerçekleştiğini daha iyi açıklar.','Kişisel olmayan bir belirleme ilkesi yeterli olabilir.']],8.95,3.3)
small('İlk dört öncül birlikte olumsal olmayan bir temel lehine koşullu bir sav sunar. Beşinci satır ayrı bir açıklama önerisidir. Zamanın ilk anını veya yasaların bir anda oluştuğunu bu çıkarım belirlemez.')
done()
start(24,'23    /    GÖRÜŞ VE KARŞI GÖRÜŞ','Kıymaz’ın itirazı karşısında ne kazandık?')
lead('Belirli bir amacı destekleyen bulgu ile o amacın kime ait olduğunu belirleyen bulgu arasında bir fark vardır. Bu farkı iki ayrı deneyle gösterebiliriz.')
head('Görüşün en güçlü biçimi')
proof('Yanlış bir yargıyı daha sonra sınayabilmek, başlangıçtan itibaren daha sık doğru yanıtlamaktan ayrı bir yarardır. D ile E bu iki yararı birbirinden ayırır. Gözlemcilerin kendi yanılgılarını fark edebilmesini değerli gören bir yaratıcı tasavvuru, başka her şey eşitken bu olanağın korunmasını beklemek için bir gerekçe sunar. Bu savın felsefi dayanağı, gerekçelerini gözden geçirebilen bir öznenin epistemik değeridir [16, 46].')
proof('Bu öncülün sınanabilir bir karşılığı olması için maliyeti, alternatifleri ve beklenen tercihi baştan sınırlamak gerekir. Hangi sonuç çıkarsa çıksın yeni bir amaç seçmek, önerinin bir gözlemi dışlama gücünü ortadan kaldırır. Aynı kural kişisel olmayan açıklamalar için de geçerlidir.')
table([150,W0-150],[['Rakip görüş','Eşit riskli düzenlerde ne bekleriz?'],['Yalnız başarı, uyarı veya ikili oranlar','D ve E’de görülen ikili oranlar aynı olduğundan yalnız bu oranları kullanan bir kural iki düzeni aynı değerlendirir.'],['Hata denetimine değer veren özne','Karesel değer modeli geçerliyse fark θ²t² ile değişir. Seçim kuralının bu değere duyarlı olması gerekir.'],['Aynı değeri hesaplayan otomatik kural','Aynı bilgiye, aynı β’ya ve aynı fiyat tepkisine erişen bir program ikinci satırın bütün seçim öngörülerini üretebilir.']],9.45,5.15)
proof('<b>Önceden konabilecek bir sınır.</b> Denetim olanağını korumanın ek maliyeti c olsun. Bu olanağın tek ek yararı ΔV ve yarara verilen ağırlık β ise 0 &lt; c &lt; βΔV aralığında denetimi önemseyen model bedeli öder. Yalnızca başlangıç başarısını önemseyen model ödemez. Bu karşılaştırma amaçları ayırabilir. Aynı yararı ve ağırlığı kullanan kişisel olmayan bir ilkeyi elemez.')
head('Karşı görüşün koruduğu alan')
proof('Kıymaz’ın [51] kişisel olmayan üstün tasarımcısı hem üçlü bağıntıyı hem aktarım işlemini hesaba katabilir. ΔV’yi hesaplayan bir program Ö6’daki davranışı aynen üretir. Donahue [55] alternatifleri karşılaştırırken teizm lehine bir sonuca ulaşır. Bu sonucun gerekçeleri kendi varsayımlarına dayanır. Buradaki olasılık tabloları o felsefi yargıyı doğrulamaz.')
note('Belirleyici ayrım','Arşiv deneyinde TV = 0,036 iken aynı değeri kullanan iki karar verici için seçim deneyinde L = 0 olabilir. İlk sayı kayıttaki farkı, ikincisi gözlenen tercihin kaynağı ayırt etme gücünü ölçer.')
done()
start(25,'24    /    SONUÇ VE YÖNTEM','Bir amacın neyi dışladığını göstermek')
proof('İki arşivde de doğru yanıt oranı %70 ve uyarı sıklığı %18 olabilir. Üstelik D ve E’de ikili dağılımlar da aynıdır. Yine de soruyu, uyarıyı ve doğrulanmış hatayı birlikte gören bir denetçi bu iki düzeni tek kayıtta %51,8 başarıyla ayırabilir. Bu karşılaştırma için hangi bilginin gerekli olduğunu böylece belirledik.')
proof('Kontrollü modelde işaret etkisi yarıya indiğinde ΔV dörtte bire iner. Ancak iki kolda eşit oranda seçici kayıp, aktarım olmadan da aynı etkiyi üretebilir. Örneğimizde 1/32 kayıp ile hedef dağılımın 128 hücresi de eşleşti. Hangi çiftlerin kaybolduğunu sınamadan aktarım payını yorumlayamayız.')
head('Yaratıcı irade tezi açısından')
proof('Bir gözlemcinin kendi hatasını sonradan fark edebilmesi, yaratıcı irade görüşünün savunabileceği belirli bir amaçtır. Bu amaca değer vermek için gerekçeler sunabiliriz. Doğadaki bir düzenin o amaçla kurulduğunu göstermek için ise gerçek taşıyıcılar, doğrulanabilir hatalar ve rakiplerden farklı bir öngörü gerekir.')
note('TH-000 için sonuç','Bellek bir kuralın tarifini taşıyabilir. O tarifi etkili kılan bağıntının neden geçerli olduğu sorusu açık kalır. İzin aktarımını bulmak, o yolu yaratıcı iradeye bağlayacak bağımsız gerekçeyi kendiliğinden sağlamaz. Sınama tek başına ne iradeyi ne de iradesizliği kanıtlar.')
proof('Bir döngüden diğerine bilgi taşındığını gösterdiğimizi varsayalım. Kıymaz’ın [51] ele aldığı kişisel olmayan kaynak da aynı bilgiyi aynı yolla koruyabiliyorsa bu iz iki görüşü ayırmaz. Yaratıcı irade savını güçlendirecek adım, hangi koşulda iki görüşün farklı bir kayıt beklediğini gözlemden önce gerekçelendirmektir.')
head('Tarama ve yeniden üretim')
proof('21 Aralık 2026 tarihli hedefli taramada 17 önceki kayıt, 64 ek dış kaynak ve serinin üç çalışması yer alıyor. Kıymaz’ın tam metni incelendi. Bazı yayınlarda özet veya dizinle yetinildi. Tarama, modelin literatürde bir ilk olduğunu göstermez.')
small('Ek pakette 91 sorgu ve 84 açıklamalı kaynak bulunur. <b>python3 kontrol.py</b> komutu 256 kodu, tek ve çift kayıtları, 25 aktarım düzenini, 25 Pauli koşulunu ve 18 hesap tablosunu denetler.')
small('Makalenin hazırlanmasında yapay zeka araçları da kullanılmıştır.')
done()
refs=list(csv.reader(open('kaynaklar.csv',encoding='utf-8-sig'),delimiter=';'))[1:]
for i,sec in enumerate(['Kodlama, davranış ve kısmi bellek','Bilginin değeri ve ölçüm','Bilgi talebi ve amaç çıkarımı','Felsefe ve kuantum kayıtları','Bellek, bilgi kuramı ve kozmoloji','Kural, aktarım ve temellendirme']):
 start(26+i,'KAYNAKÇA    /    '+str(15*i+1).zfill(2)+'–'+str(min(15*i+15,len(refs))),sec)
 small('Başlıklar kaynak sayfasına bağlanır. arXiv kayıtlarında ilk gönderim yılı kullanıldı.' if i==0 else 'Başlığa tıklayarak ilgili yayına veya kaydına ulaşabilirsiniz.')
 for num,who,what,url,scope,use,section,area,q in refs[i*15:(i+1)*15]:
  starty=y;label(L,y+10,'['+num+']','NB',9,teal)
  y+=para(escape(who),L+30,y,W0-30,9.2,12,ink,'NB')
  y+=para(escape(what),L+30,y+1,W0-30,9.55,12.6,teal)+3
  c.linkURL(url,(L,H-y,R,H-starty),relative=0,thickness=0)
  if num=='51':
   label(L+30,y+9,'Tam metin   /   Özellikle s. 4, 6, 9–10 ve 12','NB',8.4,rust)
   c.linkURL('https://dergipark.org.tr/tr/download/article-file/1491122',(L+30,H-y-14,R,H-y),relative=0,thickness=0)
   y+=14
  if i==5:
   y+=para(escape(use),L+30,y+1,W0-30,9.35,12.7,mute)+8
  y+=3;rule(L+30,y,R,y,line,.38);y+=5.7
 if i==5:
  small('Serinin 82 ve 83. makalelerinde bölüm numaraları özel arşivde incelenen Türkçe ikinci taslaklara aittir. Bağlantılar seri dizinindeki yayın numaralarını izler.')
 done()
c.save()
