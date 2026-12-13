# -*- coding: utf-8 -*-
"""esik55.py — Kesme ölçeği oranı μ1/μ2 (Makale 54) neye eşdeğer?  Süperpotansiyeldeki ölçek modüllere bağlı olamaz (holomorfluk);
A1 → q³ A1, branımızın ayar kinetik işlevine sabit bir eşik eklemekle özdeştir:  δ(Re f_-) = 3 ln q · C1/(8π²),  Δα⁻¹ = 4π δ = 3 C1 ln q/(2π)."""
import csv, numpy as np, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
R = [x for x in csv.DictReader(open(os.path.join(here, "hacim54t_tablo.csv"), encoding="utf-8")) if x["ok_direct"] == "True"]
GR = {0.167: (5, 30), 0.2: (6, 30), 0.28: (5, 18)}; rows = []; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
for x in R:
    rho = float(x["rho"]); C1, C2 = GR[rho]; Aw, beta, r, Hd = [float(x[k]) for k in ("Aw", "beta", "r", "Hd")]
    xp = Aw*C1/(8*np.pi**2); A1 = np.sqrt(3*beta*Hd**2*xp**4/(2*r*(1 + 2*rho*Aw))); A2 = r*A1*np.exp(rho*Aw); q = ((A1/C1)/(A2/C2))**(1/3)
    d = 3*np.log(q)*C1/(8*np.pi**2); rows.append((C1, C2, q, d, 4*np.pi*d, xp, d/xp, 4*np.pi*xp))
a = np.array(rows); p_(len(a), "köşe (Makale 54'ün doğrudan ölçütle geçen köşeleri)")
for name, i in (("q = μ1/μ2", 2), ("δ Re f_-", 3), ("Δα⁻¹", 4), ("x_+ (duvar)", 5), ("δ/x_+", 6), ("α_+⁻¹ (duvar)", 7)):
    p_(f" {name}: en az {a[:, i].min():.3f}, ortanca {np.median(a[:, i]):.3f}, en çok {a[:, i].max():.3f}")
for C1 in (5, 6):
    s = a[a[:, 0] == C1]; p_(f" C1 = {C1}: {len(s)} köşe, Δα⁻¹ = {s[:, 4].min():.2f} / {np.median(s[:, 4]):.2f} / {s[:, 4].max():.2f}")
open(os.path.join(here, "esik55_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
