# -*- coding: utf-8 -*-
"""
kritik_yaricap48.py — Makale 48, sürüm 2: kritik yarıçap duvarının (Hipotez 1) doğal string kaynağı var mı?
Scherk–Schwarz çemberinde (Rohm 1984; Atick–Witten 1988) R → R_c'de bir sarım durumu hafifler: tip II, α' = 1, m² = R² − 2 (R_c = √2).
Bu kipin bir döngü (Coleman–Weinberg) katkısı D kompakt olmayan boyutta V_D(m) = −Γ(−D/2) m^D / (2 (4π)^{D/2}) (D çift: m^D ln m²).
(A) R → R_c⁺'da V ve ∂V/∂R'nin yerel üsleri; (B) Casimir ile aynı s^{-2} çarpanı ⇒ vadi s'den bağımsız mı?
"""
import numpy as np, mpmath as mp
out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
Rc = np.sqrt(2.0)
m2 = lambda R: R**2 - Rc**2
def Vd(m2v, D):
    m = np.sqrt(m2v)
    if D == 4: return m2v**2/(64*np.pi**2)*(np.log(m2v) - 1.5)
    if D == 6: return -m2v**3/(384*np.pi**3)*(np.log(m2v) - 11/6)
    return float(-mp.gamma(-D/2))*m**D/(2*(4*np.pi)**(D/2))
p("(A) R → R_c⁺ (d = R/R_c − 1): tekil katkının ve R'ye göre türevinin yerel üsleri (log d'ye göre eğim)")
p("    d          V üssü      dV/dR üssü    dV/dR işareti (kuvvet −dV/dR: −1 ise R'yi R_c'den uzaklaştırır, +1 ise R_c'ye çeker; ikisinde de R_c'de sıfıra iner)")
for D in (4, 5, 6):
    p(f"  kompakt olmayan boyut sayısı D = {D}")
    for dd in (1e-2, 1e-4, 1e-6):
        f = lambda r: Vd(m2(r), D)
        def dV(R): return (f(R*(1 + 1e-7)) - f(R*(1 - 1e-7)))/(2*R*1e-7)
        R1, R2 = Rc*(1 + dd), Rc*(1 + dd*1.01)
        eV = np.log(abs(f(R2)/f(R1)))/np.log(1.01); edV = np.log(abs(dV(R2)/dV(R1)))/np.log(1.01)
        p(f"    {dd:7.0e}    {eV:+.4f}      {edV:+.4f}        {np.sign(dV(R1)):+.0f}    (beklenen V ~ d^{D/2}{'·ln d' if D % 2 == 0 else ''})")
p("    Sonuç: üs her D'de pozitif (D/2): V ve kuvvet R_c'de sonlu, kuvvet orada sıfır. Hipotez 1'in (R − R_c)^{−k_w}, k_w > 0, biçimi çıkmaz;")
p("    bu mekanizma k_w = −D/2 verir (D = 4'te −2, logaritmalı). R_c'de itici duvar yok; R < R_c'de kip takiyon olur.")
p("\n(B) V = s^{-2}[−A R^{-4} + 2 V_4(m²(R))]: ∂_R V = 0 noktaları s'den bağımsız mı? (A = 10⁻³ keyfi)")
A = 1e-3
for s in (1.0, 10.0, 100.0):
    F = lambda R: s**-2*(-A/R**4 + 2*Vd(m2(R), 4))
    Rg = np.linspace(Rc*1.0001, Rc*6, 200001); dF = np.gradient(F(Rg), Rg)
    idx = np.where(np.diff(np.sign(dF)) != 0)[0]
    p(f"   s = {s:6.1f}: ∂_R V = 0 noktaları R/R_c = {[round(float(Rg[i]/Rc), 6) for i in idx]}")
p("   Noktalar s'den bağımsız ⇒ V_vadi ∝ s^{-2}, n = 2: kırmızı eğim yok (Makale 48'de eğim duvarın farklı s kuvvetinden, s^{-3}, gelir).")
p("\n(C) İki döngü (D = 4, yalnız güç sayımı; katsayı ve işaret hesaplanmadı): en tekil terim V ~ m²(ln m²)² ∝ d (ln d)²;")
p("    kuvvet (ln d)² gibi ıraksar. Bu terimin eğime etkisi logduvar48.py'de.")
open("/home/claude/m48/kod/kritik_yaricap48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
