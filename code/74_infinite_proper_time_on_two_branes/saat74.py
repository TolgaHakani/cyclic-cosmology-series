"""Makale 74. Python 3.9+ ile sayısal ve cebirsel kontroller.
Temel sınamalar standart kitaplıkla çalışır. --sekil için reportlab gerekir.
Uzunluk ve zaman birimi ell. Zaman penceresi -2 <= T < 0, v=0.4, Z_-=1.
"""
from math import sqrt, log, asinh, exp, isclose
from fractions import Fraction as F
from random import Random
import sys

def check():
    # Doğrudan null ışın eşlemesi. Hareket eden iki düz zar için yerel test.
    rng = Random(7401)
    for _ in range(10000):
        ve, vr = rng.uniform(-.999,.999), rng.uniform(-.999,.999)
        ze = rng.uniform(.01,5)
        zr = ze + rng.uniform(.001, 9)
        he, hr = (-v/sqrt(1-v*v) for v in (ve,vr))
        direct = (ze/zr)*sqrt((1-vr*vr)/(1-ve*ve))*(1-ve)/(1-vr)
        rapidity = (ze/zr)*exp(asinh(he)-asinh(hr))
        assert isclose(direct,rapidity,rel_tol=2.e-13)
        assert direct <= exp(asinh(abs(he))+asinh(abs(hr)))
        simultaneous = (ze/zr)*sqrt((1-vr*vr)/(1-ve*ve))
        assert simultaneous < sqrt(1+he*he)
    print('10 000 yerel hız ve konum çifti denetlendi.')
    # Düz uzaysal kesitte vakum işareti yeni bir sonuç olarak yorumlanmamalı.
    # İki zarın sabit gerilimleri için |sigma_i|/(6/(kappa5^2 ell))=sqrt(1+H_i^2).
    v=.4
    C=sqrt(1-v*v)/v
    print('H+ ell, gerilim oranı, son doğrudan gönderim T_e =',
          1/C,1/sqrt(1-v*v),-1/(1+v))
    print('delta     tau+        tau-      nu+/nu- (eksi zardan artı zara)')
    for delta in (.5,.1,.01,.0001):
        tr=-delta
        te=(1-v)*tr-1
        assert isclose(tr-te,1+v*tr)
        print(delta,C*log(2/delta),2-delta,(1-v)*delta/C)
    for d in [F(1,200),F(1,2),F(4),F(100000)]:
        omega=-3*d/(2*(1+d))
        tensor=1/d
        cav=tensor*(4+2*omega)/(3+2*omega)
        gamma=(1+omega)/(2+omega)
        assert cav==(4+d)/(3*d) and gamma==(2-d)/(4+d)
        assert (1+gamma)/(3*(1-gamma))==1/(1+d)
        assert (1+gamma)*cav==2*tensor
        assert F(-1)<gamma<F(1,2)
    print('Radyon ve PPN eşitlikleri doğrulandı.')

def figure():
    from reportlab.pdfgen.canvas import Canvas
    from reportlab.lib.colors import HexColor
    c=Canvas('saat74.pdf',pagesize=(480,177),invariant=1)
    c.setTitle("Makale 74 | Saatler")
    navy,teal,rust,grey='#142F46','#00736E','#B54E2C','#D7E4E8'
    def line(a,b,d,e,color=navy,w=1):
        c.setLineWidth(w);c.setStrokeColor(HexColor(color));c.line(a,b,d,e)
    def label(x,y,s,col=navy,size=9):
        c.setFont('Helvetica',size);c.setFillColor(HexColor(col));c.drawString(x,y,s)
    label(10,162,'A    Poincaré (T, Z)',navy,10)
    label(250,162,'B    Biriken öz zaman',navy,10)
    X=lambda z:34+164*z
    Y=lambda t:28+60*(2+t)
    for t in [-2,-1,0]:
        line(X(0),Y(t),X(1),Y(t),grey,.6);label(18,Y(t)-3,str(t))
    line(X(0),28,X(0),148);line(34,28,208,28)
    line(X(.8),28,X(0),148,teal,2)
    line(X(1),28,X(1),148,rust,2)
    c.setDash(3,2)
    for t in [-1.8,-1.3,-1.05]:
        tr=(t+1)/.6
        line(X(1),Y(t),X(-.4*tr),Y(tr),navy,.7)
    c.setDash()
    label(6,146,'T');label(33,13,'0');label(195,13,'1');label(211,23,'Z')
    label(48,83,'( + )',teal);label(203,96,'( - )',rust)
    U=lambda x:275+42*x
    V=lambda t:27+12.6*t
    for y in [0,3,6,9]:
        line(U(0),V(y),U(4.3),V(y),grey,.6);label(262,V(y)-3,str(y))
    for x in [0,1,2,3,4]:
        label(U(x)-2,13,str(x))
    line(275,27,275,148);line(275,27,458,27)
    for f,col in [(lambda x:sqrt(.84)*x/.4,teal),(lambda x:2*(1-exp(-x)),rust)]:
        for i in range(84):
            x=i/20
            line(U(x),V(f(x)),U(x+.05),V(f(x+.05)),col,1.8)
    label(380,122,'( + )',teal);label(417,58,'( - )',rust)
    label(463,22,'s')
    c.save()
if __name__=='__main__':
    check()
    if '--sekil' in sys.argv: figure()
