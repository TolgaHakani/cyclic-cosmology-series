# -*- coding: utf-8 -*-
"""olcek54.py — Yoğuşma ölçekleri: hacim54t_tablo.csv'nin doğrudan ölçütle geçen köşeleri için
A1 = C1 μ1³ (bizim bran), A2 = C2 μ2³ (ayna bran);  β ρ_duvar = 2 r A1² (1 + 2ρA_w) e^K,  e^K = x_+^{-4},  x_+ = A_w C1/(8π²),  ρ_duvar = 3 H_duvar²,
A2 = r A1 e^{ρ A_w}.  Eşit kesme ölçeği (μ1 = μ2) r = (C2/C1) e^{-ρA_w} verir.  (K'nin toplamsal sabiti bilinmiyor: ölçeklerde ~2 kat belirsizlik.)"""
import csv, numpy as np
MP = 2.435e18; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
GR = {0.167: (5, 30, "C1 = 5, C2 = 30"), 0.2: (6, 30, "C1 = 6, C2 = 30"), 0.28: (5, 18, "C1 = 5, C2 = 18")}
R = [x for x in csv.DictReader(open("hacim54t_tablo.csv", encoding="utf-8")) if x["ok_direct"] == "True"]
p_(f"Doğrudan ölçütle geçen {len(R)} köşe.")
allr = []
for rho, (C1, C2, lab) in GR.items():
    s = [x for x in R if abs(float(x["rho"]) - rho) < 1e-6]; m1, m2, req = [], [], []
    for x in s:
        Aw, beta, r, Hd = float(x["Aw"]), float(x["beta"]), float(x["r"]), float(x["Hd"]); xp = Aw*C1/(8*np.pi**2)
        A1 = np.sqrt(3*beta*Hd**2*xp**4/(2*r*(1 + 2*rho*Aw))); A2 = r*A1*np.exp(rho*Aw)
        m1.append((A1/C1)**(1/3)*MP); m2.append((A2/C2)**(1/3)*MP); req.append((C2/C1)*np.exp(-rho*Aw))
    m1, m2, req = map(np.array, (m1, m2, req)); allr += list(m1/m2)
    p_(f" ρ = {rho} ({lab}): {len(s)} köşe;  μ1 = {m1.min():.1e} – {m1.max():.1e} GeV;  μ2 = {m2.min():.1e} – {m2.max():.1e} GeV;  μ1/μ2 = {(m1/m2).min():.2f} – {(m1/m2).max():.2f};  eşit ölçekte r = {req.min():.2f} – {req.max():.2f}")
p_(f"Hepsi: μ1/μ2 = {min(allr):.2f} – {max(allr):.2f}  (ortanca {np.median(allr):.2f})")
open("olcek54_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
