# -*- coding: utf-8 -*-
"""Makale 45 / Paper 45 — Gerilim gevşemesi ve gizli sektör katsayısı /
tension relaxation within an aeon and the hidden-sector coefficient C_h.

(1) Kopma kuralı: bran yalnız pozitif gerilimli (gizli = ayna) brandan kopar. Her anazopyrosis
    gizli branın gerilimini beta kadar düşürür, bizimkini beta kadar artırır:
        bizim: -alpha + n beta,   ayna: alpha - n beta.
    Oyuncak varsayım: ln(1/w) kalan yükle orantılı, branlar arası boy sabit:
        w_n = w0 ** (1 - n beta/alpha).
    Soğuk ayna koşulu w_n < w_max ile çağın kaçıncı kesrine kadar sürdüğü.
(2) C_h: gizli sektörün CMB çağında rölativistik serbestlik derecesi g_h (bozon eşdeğeri,
    kendi sıcaklığında) ise Delta N_eff = (8/7)(11/4)^{4/3} (g_h/2) x^4.
    Standart Model kopyası (foton + 3 nötrino, kendi e+e- ısınmasıyla): C = 7.40.
Çıktı / output: gevseme_cikti.txt
"""
import numpy as np

LIM = 0.107
A = (8/7)*(11/4)**(4/3)
C_SM = A + 3
out = []
p = out.append

p("(2) C_h ornekleri / examples")
p(f"  SM kopyasi (foton + 3 notrino): C = {C_SM:.2f}, w_max = {(LIM/C_SM)**0.25:.3f}")
for gh, lab in [(2, "yalniz bir kutlesiz ayna foton"), (2*8, "8 kutlesiz ayar bozonu (hapsedilmemis)")]:
    C = A*gh/2
    p(f"  g_h = {gh:>4}: C = {C:.2f}, w_max = {(LIM/C)**0.25:.3f}   ({lab})")
p("  g_h = 0 (hapsedilmis saf ayar sektoru): C = 0, N_eff siniri yok")

wmax = (LIM/C_SM)**0.25
p(f"\n(1) Gerilim gevsemesi (oyuncak), w_max = {wmax:.3f} (SM kopyasi)")
p("  w0     soguk aynanin surdugu cag kesri  n/(alpha/beta)")
for w0 in (0.10, 0.15, 0.21, 0.25, 0.30, 0.34):
    frac = 1 - np.log(wmax)/np.log(w0)
    p(f"  {w0:.2f}   {100*frac:5.1f} %                         {frac:.2f}")

open("gevseme_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
