# -*- coding: utf-8 -*-
"""faz57.py — Sınırsızlık ağırlığı aksiyon evresine bağlı mı?
(1) Yaratılış bölgesi: evreye bağlı çapraz terim δV = B e^{−2√2P} e^{−x_− − ρ(x_+ − A_w)} |G12| (karma53) ile arka plan potansiyeli V,
    duvardan dn (ölçek çarpanı) e-kat önce, ölçekleme çözümü boyunca.  Kutup katkısı: Δ(2 Re S_E) ≈ 2R δV/V² (Planck birimi), R = 157,7 (gercek57)."""
import numpy as np, os, runpy
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
K = runpy.run_path(os.path.join(here, "karma53.py"), run_name="lib"); S2 = np.sqrt(2.0); S6 = np.sqrt(6.0); R = 157.7; out = []; tab = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
for name, (thd, rho_, Aw, beta, r) in {"tipik": (28.9, 0.2, 2.5, 0.02, 1.0), "m52": (28.9, 1/6, 3.0, 0.03, 1.0), "kucuk": (28.9, 1/6, 2.0, 0.01, 0.5)}.items():
    Vbg, n, m, P0, Pw, rw = K["setup"](thd, Aw); g12w = K["fG"](Pw, 1e-14, rho_)[2]; B = beta*rw*np.exp(2*S2*Pw)/abs(g12w)
    th = 1.0; c = n*np.array([1/S2, 1.5*th*2/S6]) + m*np.array([1/S2, -0.5*th*2/S6]); eps = 0.5*(c @ c)
    for Hw in (2.6e-4, 7e-5, 4e-4):
        lam2 = 3*Hw**2/rw; rows = []
        for dn in (0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0):
            P = Pw + c[0]*dn; u = max(c[1]*dn, 1e-6); w = 2*u/S6; xp_ = np.exp(P/S2)*np.cosh(w)**1.5; xm_ = np.exp(P/S2)*np.sinh(w)**1.5
            lnd = np.log(B) - 2*S2*P - xm_ - rho_*(xp_ - Aw) + np.log(abs(K["fG"](P, u, rho_)[2])); V = Vbg(P, u)[0]; lnrho = np.log(rw) + 2*eps*dn
            lnQ = np.log(2*R) + lnd - 2*np.log(-V) - np.log(lam2)
            rows.append((dn, lnd - np.log(-V), lnd - lnrho, lnQ/np.log(10)))
        if Hw == 2.6e-4:
            p_(f"== {name} (θ={thd}, ρ={rho_:.3f}, A_w={Aw}, β={beta}, r={r}); ε = {eps:.4f}; duvarda V/ρ = {Vbg(Pw, 1e-6)[0]/rw:+.4f}")
            tab += [(name, dn, a/np.log(10), b/np.log(10), q) for dn, a, b, q in rows]
            for dn, a, b, q in rows: p_(f"   dn = {dn:3.1f} (≈ {2*dn:4.1f} k-e-kat): δV/|V| = {np.exp(a):.2e};  δV/ρ = {np.exp(b):.2e};  log10[2R δV/V²] = {q:+.1f}")
        zero = [dn for dn, a, b, q in rows if q < 0]
        p_(f"   H_duvar = {Hw:.1e}: 2R δV/V² < 1 olan ilk dn = {zero[0] if zero else '>8'}")
import csv
with open(os.path.join(here, "faz57_tablo.csv"), "w", newline="", encoding="utf-8") as fh:
    wr = csv.writer(fh); wr.writerow(["kose", "dn", "log10_dV_over_V", "log10_dV_over_rho", "log10_2R_dV_over_V2"]); wr.writerows(tab)
open(os.path.join(here, "faz57_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
