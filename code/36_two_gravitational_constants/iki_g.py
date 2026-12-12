"""Makale 36 / Paper 36 — Iki kutlecekim sabiti / two gravitational constants: the mirror as a weak-gravity world.
Garriga-Tanaka (2000): iki zit gerilimli branede dogrusal Brans-Dicke, w = e^{-d/l}:
   omega_+ = 1.5 (w^-2 - 1),  omega_- = 1.5 (w^2 - 1),  G(+) = G/(1-w^2),  G(-) = w^2 G(+)
   Newton (Cavendish) sabiti: G_N = G(+-) (2 omega + 4)/(2 omega + 3)
   -> radyon hafif (H35):   G_N+ = G(+)(1 + w^2/3),   G_N- = G(+)(1 + 3 w^2)/3
   -> radyon kararli (agir): G_N+ = G(+),             G_N- = w^2 G(+)
Ayna isil tarihi ayna yerel birimlerinde (kinematik, radyondan bagimsiz):
   T_yerel = x T / w,   H_yerel = H+/w,   yerel zaman t_yerel = w t
   zayif donma:  T'_f,yerel = T_f x^{-2/3} w^{1/3};  doteryum darbogazi yerel zamani t_D / w
   yeniden birlesme: 1 + z'_rek = (1 + z_rek) w / x
Yapi olcekleri: Jeans/Chandrasekhar parcacik sayisi ~ G_N^{-3/2};  Salpeter (Eddington buyume) zamani ~ 1/G_N.
Cikti: iki_g.json"""
import json, numpy as np
Tf, Q, tau = 0.75, 1.293, 879.4          # MeV, MeV, s  (Makale 29 ile ayni: Y_p = 0.24)
OUT = {}
def GN(w, hafif=True):
    Gp = 1/(1 - w**2)
    if hafif: return Gp*(1 + w**2/3), Gp*(1 + 3*w**2)/3
    return Gp, w**2*Gp
def Yp(x, w):
    Tfp = Tf*x**(-2/3)*w**(1/3); n0 = np.exp(-Q/Tfp); tD = 1.32/(0.075/x)**2/w
    nD = n0*np.exp(-tD/tau); return 2*nD/(1 + nD), Tfp, tD
print('our Y_p =', round(Yp(1, 1)[0], 3))
W = [1.0, 0.47, 0.33, 0.18, 0.05, 0.0061]
# 1) iki G
print('\n1) Newton sabitleri (bizim G_N+ = 1 normalize):')
g = []
for w in W[1:]:
    a = GN(w, True); b = GN(w, False)
    g.append(dict(w=w, hafif_oran=a[1]/a[0], kararli_oran=b[1]/b[0], omega_p=1.5*(w**-2 - 1), omega_m=1.5*(w**2 - 1)))
    print(f'   w={w}: omega+={1.5*(w**-2-1):.3g}, omega-={1.5*(w**2-1):.3f};  G_N-/G_N+: hafif radyon {a[1]/a[0]:.3f}, kararli radyon {b[1]/b[0]:.3g}')
OUT['G'] = g
# 2) ayna BBN
print('\n2) ayna helyum kesri Y\'(x, w)  (w=1: Makale 29)')
bbn = []
for x in (0.2, 0.3, 0.4):
    row = {str(w): Yp(x, w)[0] for w in W}; bbn.append(dict(x=x, **row))
    print(f'   x={x}: ' + '  '.join(f'w={w}: {Yp(x, w)[0]:.3f}' for w in W))
OUT['bbn'] = bbn
wY = {}
for x in (0.2, 0.3, 0.4):
    ws = np.geomspace(1e-3, 1, 4000); Y = np.array([Yp(x, w)[0] for w in ws])
    wY[str(x)] = float(ws[np.argmin(abs(Y - 0.24))])
    print(f'   x={x}: ayna helyumu bizimkine (0.24) w = {wY[str(x)]:.3f} de esit; altinda ayna helyumca fakir')
OUT['w_esit_helyum'] = wY
# 3) yeniden birlesme
print('\n3) ayna yeniden birlesme: 1+z\'_rek = 1091 w/x')
rek = []
for x in (0.2, 0.3, 0.4):
    rek.append(dict(x=x, **{str(w): 1091*w/x - 1 for w in W}))
    print(f'   x={x}: ' + '  '.join(f'w={w}: z\'={1091*w/x-1:.0f}' for w in W) + f'   (w > x ise bizden once)')
OUT['rek'] = rek
# 4) yapi olcekleri
print('\n4) yapi olcekleri (ayna yerel birimlerinde, bizimkine gore)')
yap = []
for w in W[1:]:
    for hafif in (True, False):
        Gp, Gm = GN(w, hafif); r = Gm/Gp
        yap.append(dict(w=w, hafif=hafif, N_carpan=r**-1.5, salpeter_carpan=1/r))
    print(f'   w={w}: Chandrasekhar/Jeans parcacik sayisi x{yap[-2]["N_carpan"]:.2f} (hafif) / x{yap[-1]["N_carpan"]:.3g} (kararli);'
          f'  Eddington buyume zamani x{yap[-2]["salpeter_carpan"]:.2f} / x{yap[-1]["salpeter_carpan"]:.3g}')
OUT['yapi'] = yap
# 5) H31 penceresi ve guncel x
print('\n5) H31 penceresi w_f = (q-1)/(q+1), q = 1.44-2.77  ->  w = 0.18-0.47;  guncel x < 0.40 (Makale 34)')
for q in (1.44, 2.0, 2.77):
    w = (q - 1)/(q + 1)
    print(f'   q={q}: w={w:.3f};  x=0.4 icin Y\'={Yp(0.4, w)[0]:.3f}, z\'_rek={1091*w/0.4-1:.0f};  x=0.2 icin Y\'={Yp(0.2, w)[0]:.3f}, z\'_rek={1091*w/0.2-1:.0f}')
json.dump(OUT, open('iki_g.json', 'w'), indent=1)
