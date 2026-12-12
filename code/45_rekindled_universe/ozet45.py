# -*- coding: utf-8 -*-
"""Makale 45 / Paper 45 — Özet sınırlar / summary bounds.

Ekpirotik üç branlı yönelim (biz IR, gizli = ayna UV): çarpışma aynayı ısıtmaz (5B kesin);
radyon enerjisinin w^4/(1+w^4)'ü aynaya gider. En kötü durum (radyon bozunmadan önce baskın):
x^4 <= w^4/(1+w^4) ~ w^4  =>  Delta N_eff <= C w^4.
Simetrik kopya yönelimi (biz UV, ayna IR): salınım kesri ~ (1.1-2.3) w^2 (kararli_tekme.py),
çoğu aynaya gider => Delta N_eff >= C * kesir.
Çıktı / output: ozet45_cikti.txt
"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
C =(8/7)*(11/4)**(4/3) + 3
LIM = 0.107
out = [f"C = {C:.3f}; 2026: Delta N_eff < {LIM}"]
wmax = (LIM/C)**0.25
out.append(f"Ekpirotik yönelim üst sınırı: Delta N_eff <= C w^4 ; w_max = {wmax:.3f} (C=6.25 ile {(LIM/6.25)**0.25:.3f})")
for w in (0.212, 0.25, 0.30, 0.32, 0.35, 0.40, 0.445):
    x4 = w**4/(1+w**4)
    out.append(f"  w={w:.3f}: Delta N_eff <= {C*x4/(1-x4):.4f}")
from kararli_tekme import sim
out.append("Simetrik kopya yönelimi (biz UV, ayna IR): salınım kesri f, m/H_c = 0.1 ... 100 aralığının en küçüğü;")
out.append("radyon w^-4 oranıyla çoğunlukla aynaya bozunur => Delta N_eff >= C f/(1-f):")
for w in (0.212, 0.30, 0.445):
    f = min(sim(w, m) for m in (0.1, 1, 10, 100))
    out.append(f"  w={w:.3f}: f_min = {f:.4f} ({f/w**2:.2f} w^2)  Delta N_eff >= {C*f/(1-f):.3f}")
open("ozet45_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
