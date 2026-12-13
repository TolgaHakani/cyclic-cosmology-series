# -*- coding: utf-8 -*-
"""birebir56.py — (1) Makale 54'ün geçen 83 köşesinde alpha0 = pi/2'deki f_NL: yerel türev (5 noktalı sonlu fark, 48 evre; fnl56_N.csv)
ile Makale 53–55'in iki harmonikli değeri (hacim54t_tablo.csv).  (2) Makale 54'ün ölçütü değişmeden, yalnızca f_NL yerel alınarak
geçen köşe sayısı: pi/2'de beş sınama (genlik |N'(pi/2)|, yerel f_NL) + Planck'ın izin verdiği bütün evrelerde hacim değişimi < 2 (tum56_tablo.csv)."""
import csv, os, numpy as np
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
rd = lambda f: list(csv.DictReader(open(os.path.join(here, f), encoding="utf-8")))
key = lambda x: (x["theta"], x["rho"], x["Aw"], x["beta"], x["r"]); out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
old = {key(x): x for x in rd("hacim54t_tablo.csv")}; FLO, FHI = -11.1, 9.3
# (1)
R = rd("fnl56_N.csv"); M = 48; h = 2*np.pi/M; fl = []; f2 = []; be = []; share = []
for x in R:
    N = np.array([float(x[f"N{j}"]) for j in range(M)]); r = lambda k: np.roll(N, -k)
    N1 = (r(-2) - 8*r(-1) + 8*r(1) - r(2))/(12*h); N2 = (-r(-2) + 16*r(-1) - 30*N + 16*r(1) - r(2))/(12*h*h); f = 5/6*N2/N1**2
    fl.append(f[M//4]); f2.append(float(old[key(x)]["fnl"])); be.append(x["beta"]); share.append(np.mean((f > FLO) & (f < FHI)))
fl, f2, be = np.array(fl), np.array(f2), np.array(be)
p_(f"(1) {len(R)} köşe: f_NL(pi/2) yerel {fl.min():+.1f} … {fl.max():+.1f} (ortanca {np.median(fl):+.1f});  iki harmonik {f2.min():+.1f} … {f2.max():+.1f} (ortanca {np.median(f2):+.1f})")
p_(f"    işareti değişen {int(np.sum(fl*f2 < 0))};  |fark| ortanca {np.median(abs(fl - f2)):.1f}, en çok {abs(fl - f2).max():.1f};  Planck 2σ dışında {int(np.sum((fl <= FLO) | (fl >= FHI)))}")
for b in sorted(set(be)):
    m = be == b; p_(f"    beta = {b}: {m.sum()} köşe; yerel ortanca {np.median(fl[m]):+.1f}; iki harmonik ortanca {np.median(f2[m]):+.1f}")
p_(f"    Planck 2σ'da izinli evre payı: {min(share):.2f} … {max(share):.2f} (ortanca {np.median(share):.2f})")
# (2)
T = {}
for x in rd("tum56_tablo.csv"): T.setdefault(key(x), []).append(x)
n = n150 = n287 = 0
for k, rows in T.items():
    o = old[k]; rows.sort(key=lambda x: int(x["j"])); f = np.array([float(x["f"]) for x in rows]); rat = np.array([float(x["rat"]) for x in rows])
    q = rows[len(f)//4]; base = q["base"] == "True"
    al = (f > FLO) & (f < FHI) & np.isfinite(rat); ok = base and al.any() and np.all(abs(np.log(rat[al])) < np.log(2))
    n += ok; n150 += ok and k[0] == "28.9" and float(k[4]) <= 1; n287 += ok and k[0] == "28.7"
p_(f"(2) Makale 54 ölçütü, yerel f_NL ile: {n} / {len(T)} (Makale 54: {sum(o['ok_direct'] == 'True' for o in old.values())});  150'lik alt ızgara: {n150};  θ = 28,7°: {n287}")
open(os.path.join(here, "birebir56_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
